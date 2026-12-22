/* 
    ChIMES Calculator
    Copyright (C) 2020 Rebecca K. Lindsey, Nir Goldman, and Laurence E. Fried
    Contributing Author:  Rebecca K. Lindsey (2020) 
*/

#include<array>
#include<vector>
#include<iostream>
#include<string>
#include<algorithm>
#include<cmath>

using namespace std;

#include "chimesFF.h"

#ifdef CHIMES_PATH

////////////////////////////////////////////////////////////////////////////////
// PathChIMES evaluation, file 2 of 3: CSF coefficient trees and the tree sweep
////////////////////////////////////////////////////////////////////////////////
//
// The PathChIMES code of class chimesFF is in three files:
//
//   chimesFF.cpp         overview and notation, set-up (path_init), cutoff variants, the per-pair
//                        basis cache, the 2-body SIMD batches
//   chimesFF_csf.cpp     this file: the coefficient trees (compressed sparse fiber, CSF) and the
//                        tree sweep, with and without the pair cache
//   chimesFF_k3k4.cpp    the reuse kernels for the 3-body term (k3) and the 4-body term (k4)
//
// Contents of this file:
//
//   PART 1   path_build_tree, path_sweep (one cluster), path_sweep_batch (path_lanes clusters)
//   PART 2   path_init_trees, path_tree_bytes
//   PART 3   path_compute_cluster         one cluster, polynomials read from the pair cache
//   PART 4   path_compute_batch           path_lanes clusters, polynomials read from the pair cache
//   PART 5   path_compute_3B_nocache, path_compute_4B_nocache
//                                         one cluster, polynomials computed for this cluster as in
//                                         compute_3B/compute_4B (keyword nocache); the only change
//                                         from the stock functions is the tree sweep
//
// The overview comment, the notation and the vocabulary (slot, column, key, variant) are at the
// start of the PathChIMES section of chimesFF.cpp.

namespace
{
    // ---------------------------------------------------------------------------------------------
    // PART 1: the coefficient tree and its sweeps
    // ---------------------------------------------------------------------------------------------
    //
    // Example of a tree. Take a 3-body cluster type with four terms, written as (power of pair 0,
    // power of pair 1, power of pair 2) : coefficient, already in sorted order:
    //
    //     (1,1,0) : c1      (1,1,2) : c2      (1,2,0) : c3      (2,0,1) : c4
    //
    // The first three terms share the power 1 for pair 0, and the first two also share the power 1
    // for pair 1. The tree stores each shared prefix once:
    //
    //     level 0 (pair 0):   1 ------------------   2
    //                         |                  |   |
    //     level 1 (pair 1):   1 ------   2       |   0
    //                         |      |   |           |
    //     level 2 (pair 2):   0      2   0           1
    //     coefficient:        c1     c2  c3          c4
    //
    // As arrays (see chimesCSFTree in chimesFF.h):
    //
    //     power[0] = {1, 2}          child[0] = {0, 2, 3}       nroots = 2
    //     power[1] = {1, 2, 0}       child[1] = {0, 2, 3, 4}
    //     power[2] = {0, 2, 0, 1}    coeff    = {c1, c2, c3, c4}
    //
    // The energy is then evaluated from the leaves upward as
    //
    //     E = X0[1] * ( X1[1] * (c1*X2[0] + c2*X2[2]) + X1[2] * (c3*X2[0]) ) + X0[2] * ( X1[0] * (c4*X2[1]) )
    //
    // where Xm[n] is the basis value of degree n of pair m. The default code forms the four products
    // c*X0*X1*X2 separately (12 multiplications); the tree needs 9. The saving grows with the number
    // of terms: the published Carbon-2.0 Large 4-body tensor has 3,426 terms (leaves), 989 nodes one
    // level above the leaves, and 4 nodes at level 0.
    //
    // The order of the levels is the order of the pair columns in the parameter file.
    // Build the coefficient tree of one cluster type from its powers (file column order) and
    // coefficients. Terms are sorted by their power tuples, so terms with equal leading powers
    // become one path that forks where the powers first differ.

    template <int M>
    chimesCSFTree<M> path_build_tree(const vector<vector<int> > & powers, const vector<double> & params, int ncoeffs)
    {
        // One term: its M powers and its coefficient. std::array compares lexicographically, which is
        // the order the sort below needs.
        typedef pair<array<unsigned char, M>, double> path_term;

        // Layout of the tree (see chimesCSFTree in chimesFF.h): level k holds one node for every
        // distinct prefix (power[0..k]) that occurs among the terms. tree.power[k][n] is the power
        // of node n at level k. The children of node n at level k are the nodes
        // tree.child[k][n] .. tree.child[k][n+1]-1 of level k+1 (a CSR-style index). Level M-1
        // nodes are the leaves, one per term, and tree.coeff[n] is the coefficient of leaf n.

        chimesCSFTree<M>  tree;
        vector<path_term>  terms(ncoeffs);

        // Copy each term as (power tuple, coefficient). unsigned char is enough: powers are
        // bounded by path_max_order.

        for (int c = 0; c < ncoeffs; c++)
        {
            for (int m = 0; m < M; m++)
                terms[c].first[m] = powers[c][m];

            terms[c].second = params[c];
        }

        // Lexicographic sort by power tuple. After the sort, terms that share a prefix are
        // adjacent, so the tree can be written in one pass.

        sort(terms.begin(), terms.end(), [](const path_term & a, const path_term & b) { return a.first < b.first; });

        for (int t = 0; t < terms.size(); t++)
        {
            // First level at which this term leaves the previous term's path

            // k0 = number of leading powers this term has in common with the previous term. Because the
            // terms are sorted, the nodes for those k0 levels are the most recently added ones and are
            // reused as they are.
            int k0 = 0;

            if (t > 0)
            {
                while ((k0 < M) && (terms[t].first[k0] == terms[t-1].first[k0]))
                    k0++;

                if (k0 == M)    // Repeated power tuple: a sibling leaf with its own coefficient
                    k0 = M - 1;
            }

            // Levels 0..k0-1 reuse the nodes of the previous term. From level k0 down, append one
            // new node per level. The first child of a new node at level k is the next node that
            // will be appended at level k+1, which is the current size of that level.

            for (int k = k0; k < M; k++)
            {
                if (k < M-1)
                    tree.child[k].push_back(tree.power[k+1].size());

                tree.power[k].push_back(terms[t].first[k]);
            }

            tree.coeff.push_back(terms[t].second);
        }

        // Close the child ranges: one extra entry per level so that child[k][n+1] is valid for
        // the last node.

        for (int k = 0; k < M-1; k++)
            tree.child[k].push_back(tree.power[k+1].size());

        // The level-0 nodes have no parent; the sweeps loop over them explicitly.
        tree.nroots = tree.power[0].size();

        return tree;
    }

    // ---------------------------------------------------------------------------------------------
    // Scalar sweep (one cluster at a time; used with the keyword "nosimd")
    // ---------------------------------------------------------------------------------------------
    // Sweep of the tree below one node at level K. X[m] and D[m] are the cached polynomials and
    // derivatives of the pair in column m. A term is c * X_0 * X_1 * ... * X_{M-1}; its derivative
    // with respect to the distance of level j is the same product with X_j replaced by D_j. A node
    // receives from each child a short vector and returns a vector of the same kind:
    //
    //     entry 0      value of the subtree: sum over the terms below the node of
    //                  coeff * (basis values of this level and all deeper levels)
    //     entry 1      the same sum with this level's basis value X replaced by its derivative D,
    //                  i.e. the derivative with respect to this level's pair distance
    //     entry 1+j    the derivative with respect to the pair distance of level K+j (j >= 1)
    //
    // A parent multiplies all entries by its own X and forms its own derivative by multiplying the
    // summed child values by its own D. Derivatives with respect to levels above the node (closer
    // to the root) are not carried: they are formed later, by the ancestor at that level, from
    // entry 0. This is why a node at level K needs only M-K+1 multiplications instead of the M+1 a
    // full product-rule evaluation would take.
    //
    // The recursion over levels is written with templates (K = level, M = number of pairs) so
    // that the compiler unrolls it into nested loops with fixed-size local arrays. path_flag
    // selects the leaf or the inner-node overload at compile time (C++11 has no "if constexpr").

    template <bool B> struct path_flag {};

    template <int K, int M>
    struct path_node
    {
        static inline void eval(const chimesCSFTree<M> & tree, int n, const double *const *X, const double *const *D, double *out)
        {
            eval(tree, n, X, D, out, path_flag<K == M-1>());
        }

        // A leaf: coefficient times the last slot's polynomial, and its derivative

        static inline void eval(const chimesCSFTree<M> & tree, int n, const double *const *X, const double *const *D, double *out, path_flag<true>)
        {
            // p = degree of the last pair's polynomial in this term. The leaf index n is also the index of
            // the term's coefficient.
            const int p = tree.power[M-1][n];

            out[0] = tree.coeff[n] * X[M-1][p];
            out[1] = tree.coeff[n] * D[M-1][p];
        }

        // An inner node: sum the children, then multiply by this level's polynomial (value and all
        // deeper derivatives) or its derivative (this level's derivative)

        static inline void eval(const chimesCSFTree<M> & tree, int n, const double *const *X, const double *const *D, double *out, path_flag<false>)
        {
            // acc[0] = sum of the child values; acc[j] (j >= 1) = sum of the child derivatives with
            // respect to level K+j

            double acc[M-K] = {0};

            for (int c = tree.child[K][n]; c < tree.child[K][n+1]; c++)
            {
                double o[M-K];

                // The conditional in the template argument only stops the compiler from
                // instantiating level M; at run time the child level is always K+1.

                path_node<(K < M-1 ? K+1 : K), M>::eval(tree, c, X, D, o);

                for (int j = 0; j < M-K; j++)
                    acc[j] += o[j];
            }

            const int    p = tree.power[K][n];
            const double x = X[K][p];

            out[0] = x * acc[0];          // Value: this level's polynomial times the children
            out[1] = D[K][p] * acc[0];    // Derivative with respect to this level's distance

            for (int j = 1; j < M-K; j++)    // Derivatives with respect to deeper levels
                out[1+j] = x * acc[j];
        }
    };

    // Energy and derivatives of one cluster: sum the root subtrees. After the sum over the
    // level-0 nodes, acc[0] is the cluster energy and acc[1+m] is dE/dr of the pair in
    // parameter-file column m.

    template <int M>
    inline void path_sweep(const chimesCSFTree<M> & tree, const double *const *X, const double *const *D, double & energy, double *deriv_by_column)
    {
        double acc[M+1] = {0};

        for (int n = 0; n < tree.nroots; n++)
        {
            double o[M+1];

            path_node<0, M>::eval(tree, n, X, D, o);

            for (int j = 0; j <= M; j++)
                acc[j] += o[j];
        }

        energy = acc[0];

        for (int m = 0; m < M; m++)
            deriv_by_column[m] = acc[1+m];
    }

    // ---------------------------------------------------------------------------------------------
    // Lane-batched sweep (path_lanes clusters at a time; the default tree sweep)
    // ---------------------------------------------------------------------------------------------
    // "Lane" = one element of a SIMD register. With AVX-512 a register holds 8 doubles, so 8
    // clusters of the same type are evaluated by the same sequence of instructions, each in its own
    // lane. The clusters share the tree (same powers, same coefficients) and differ only in their
    // basis values, so the traversal has no lane-dependent branches.
    //
    // The arithmetic is the same as in path_node; every scalar there is an array of path_W
    // doubles here and every operation is a loop over the lanes marked "omp simd". Xs and Ds hold
    // the cached polynomials lane-minor, Xs[(column*norder + power)*W + lane], which makes x[w],
    // w = 0..W-1, contiguous, as the vector loads need. out holds, for each lane, the subtree value
    // and its derivatives with respect to levels K..M-1, as out[(1+j)*W + lane]. Leaves are folded
    // into their parent at level M-2.

    const int path_W = chimesFF::path_lanes;

    template <int K, int M>
    struct path_lane_node
    {
        static inline void eval(const chimesCSFTree<M> & tree, int n, const double *Xs, const double *Ds, int norder, double *out)
        {
            // acc[j*W + w]: sum over the children, entry j (0 = value, j >= 1 = derivative with respect to
            // level K+j), lane w. 64-byte alignment lets the compiler use aligned 512-bit loads and stores.
            alignas(64) double acc[(M-K)*path_W];

            for (int i = 0; i < (M-K)*path_W; i++)
                acc[i] = 0.0;

            // Sum the children into acc (leaf children at level M-2, inner children otherwise)

            children(tree, n, Xs, Ds, norder, acc, path_flag<K == M-2>());

            // This node's polynomial and derivative for all lanes

            const int     p = tree.power[K][n];
            const double *x = &Xs[(K*norder + p)*path_W];
            const double *d = &Ds[(K*norder + p)*path_W];

            // Value and derivative with respect to this level, then the deeper derivatives

            #pragma omp simd
            for (int w = 0; w < path_W; w++)
            {
                out[w]          = x[w] * acc[w];
                out[path_W+w] = d[w] * acc[w];
            }

            for (int j = 1; j < M-K; j++)
            {
                #pragma omp simd
                for (int w = 0; w < path_W; w++)
                    out[(1+j)*path_W + w] = x[w] * acc[j*path_W + w];
            }
        }

        // The children are leaves: two multiply-adds per leaf and lane

        static inline void children(const chimesCSFTree<M> & tree, int n, const double *Xs, const double *Ds, int norder, double *acc, path_flag<true>)
        {
            for (int c = tree.child[K][n]; c < tree.child[K][n+1]; c++)
            {
                // Leaf c contributes coeff * X (value) and coeff * D (derivative with respect to the last
                // pair). Folding the leaves into their parent avoids one function level and one temporary
                // vector per leaf; most nodes of a tree are leaves.
                const double  coeff = tree.coeff[c];
                const int     p     = tree.power[M-1][c];
                const double *x     = &Xs[((M-1)*norder + p)*path_W];
                const double *d     = &Ds[((M-1)*norder + p)*path_W];

                #pragma omp simd
                for (int w = 0; w < path_W; w++)
                {
                    acc[w]          += coeff * x[w];
                    acc[path_W+w] += coeff * d[w];
                }
            }
        }

        // The children are inner nodes

        static inline void children(const chimesCSFTree<M> & tree, int n, const double *Xs, const double *Ds, int norder, double *acc, path_flag<false>)
        {
            for (int c = tree.child[K][n]; c < tree.child[K][n+1]; c++)
            {
                alignas(64) double o[(M-K)*path_W];

                path_lane_node<(K < M-2 ? K+1 : K), M>::eval(tree, c, Xs, Ds, norder, o);

                #pragma omp simd
                for (int i = 0; i < (M-K)*path_W; i++)
                    acc[i] += o[i];
            }
        }
    };

    // Energies and derivatives (by column) of the clusters in the lanes

    template <int M>
    inline void path_sweep_batch(const chimesCSFTree<M> & tree, const double *Xs, const double *Ds, int norder, double *energy, double *deriv_by_column)
    {
        // root[j*W + w]: entry j of the sum over the level-0 nodes for lane w (j = 0: energy,
        // j = 1+m: derivative with respect to the pair in column m)
        alignas(64) double root[(M+1)*path_W];

        for (int i = 0; i < (M+1)*path_W; i++)
            root[i] = 0.0;

        for (int n = 0; n < tree.nroots; n++)
        {
            alignas(64) double o[(M+1)*path_W];

            path_lane_node<0, M>::eval(tree, n, Xs, Ds, norder, o);

            #pragma omp simd
            for (int i = 0; i < (M+1)*path_W; i++)
                root[i] += o[i];
        }

        // Transpose from lane-minor (root) to one block of M derivatives per cluster

        for (int w = 0; w < path_W; w++)
        {
            energy[w] = root[w];

            for (int m = 0; m < M; m++)
                deriv_by_column[w*M + m] = root[(1+m)*path_W + w];
        }
    }
}

// ---------------------------------------------------------------------------------------------
// PART 2: the trees of one parameter file
// ---------------------------------------------------------------------------------------------

void chimesFF::path_init_trees()
{
    // Called by path_init (chimesFF.cpp) after the parameter file has been read: one tree per
    // triplet type (index t, the "tripidx" of compute_3B) and one per quadruplet type.
    // chimes_3b_powers[t][c][m] is the power of coefficient c for pair column m.

    path_trees_3b.clear();
    path_trees_4b.clear();

    if (path_variants_3b.order > 0)
        for (int t = 0; t < chimes_3b_params.size(); t++)
            path_trees_3b.push_back(path_build_tree<3>(chimes_3b_powers[t], chimes_3b_params[t], ncoeffs_3b[t]));

    if (path_variants_4b.order > 0)    // Six levels, one per pair of a quadruplet
        for (int q = 0; q < chimes_4b_params.size(); q++)
            path_trees_4b.push_back(path_build_tree<6>(chimes_4b_powers[q], chimes_4b_params[q], ncoeffs_4b[q]));
}

size_t chimesFF::path_tree_bytes()
{
    // Bytes held by the coefficient trees (reported with CHIMES_MEMORY=1)

    size_t tree_bytes = 0;

    for (int t = 0; t < path_trees_3b.size(); t++)
    {
        for (int k = 0; k < 3; k++) tree_bytes += path_trees_3b[t].power[k].capacity();
        for (int k = 0; k < 2; k++) tree_bytes += path_trees_3b[t].child[k].capacity() * sizeof(int);
        tree_bytes += path_trees_3b[t].coeff.capacity() * sizeof(double);
    }

    for (int q = 0; q < path_trees_4b.size(); q++)
    {
        for (int k = 0; k < 6; k++) tree_bytes += path_trees_4b[q].power[k].capacity();
        for (int k = 0; k < 5; k++) tree_bytes += path_trees_4b[q].child[k].capacity() * sizeof(int);
        tree_bytes += path_trees_4b[q].coeff.capacity() * sizeof(double);
    }

    return tree_bytes;
}

// ---------------------------------------------------------------------------------------------
// PART 3: tree sweep of one cluster from the pair cache
// ---------------------------------------------------------------------------------------------
bool chimesFF::path_compute_cluster(int nbody, int key, const int *pair_idxs, double & energy, double *deriv)
{
    // Energy and distance derivatives of one cluster by one sweep of its coefficient tree, with the
    // polynomials read from the pair cache. The caller forms forces and stresses from deriv.

    const chimesPathClusterView view = path_cluster_view(nbody, key);

    if (view.clu_idx < 0)    // Skipping an excluded interaction
        return false;

    const int               npairs          = view.npairs;
    const int               clu_idx         = view.clu_idx;
    const int               norder          = view.norder;
    const chimesPathCache & cache           = *view.cache;
    const vector<int>     & slot_variant    = *view.slot_variant;
    const vector<int>     & mapped_pair_idx = *view.mapped_pair_idx;

    // The tree levels follow the parameter-file column order; column m of this cluster type is slot
    // mapped_pair_idx[s] for the s with mapped_pair_idx[s] == m
    //
    // X[m] and D[m] point into the pair cache; nothing is copied.

    const double *X[6];
    const double *D[6];

    for (int s = 0; s < npairs; s++)
    {
        int off = cache.offset[(size_t)pair_idxs[s]*cache.nvariants + slot_variant[s]];

        if (off < 0)    // A pair at or beyond its outer cutoff: no interaction
            return false;

        X[mapped_pair_idx[s]] = &cache.data[off];
        D[mapped_pair_idx[s]] = &cache.data[off + norder];
    }

    double deriv_by_column[6];

    if (nbody == 3)
        path_sweep<3>(path_trees_3b[clu_idx], X, D, energy, deriv_by_column);
    else
        path_sweep<6>(path_trees_4b[clu_idx], X, D, energy, deriv_by_column);

    // Back from parameter-file column order to the caller's slot order

    for (int s = 0; s < npairs; s++)
        deriv[s] = deriv_by_column[mapped_pair_idx[s]];

    return true;
}

// ---------------------------------------------------------------------------------------------
// PART 4: SIMD batch entry point of the tree sweep
// ---------------------------------------------------------------------------------------------
void chimesFF::path_compute_batch(int nbody, int key, const int *pair_idxs, int nclusters, double *energy, double *deriv)
{
    // Energies and distance derivatives of up to path_lanes clusters of one type, which share one
    // sweep of the coefficient tree. All clusters must be active (see path_cluster_active). Lanes
    // beyond nclusters repeat the last cluster and their results are discarded.

    const chimesPathClusterView view = path_cluster_view(nbody, key);

    const int               npairs          = view.npairs;
    const int               clu_idx         = view.clu_idx;
    const int               norder          = view.norder;
    const chimesPathCache & cache           = *view.cache;
    const vector<int>     & slot_variant    = *view.slot_variant;
    const vector<int>     & mapped_pair_idx = *view.mapped_pair_idx;

    // Gather the cached polynomials into the lanes: Xs[(column*norder + power)*lanes + lane]

    // Stack buffers sized for the largest case (6 pairs, path_max_order+1 powers, path_lanes lanes);
    // only the first npairs*norder*path_lanes entries are used
    alignas(64) double Xs[6*(path_max_order+1)*path_lanes];
    alignas(64) double Ds[6*(path_max_order+1)*path_lanes];
    //
    // The cache stores one pair's polynomials contiguously (power-major). The lane sweep needs
    // the same polynomial of all lanes contiguously, so the values are copied (transposed) here.
    // Slot s is written to its parameter-file column, which is the tree level it belongs to.

    for (int w = 0; w < path_lanes; w++)
    {
        const int *cluster_pair_idxs = &pair_idxs[npairs * ((w < nclusters) ? w : nclusters-1)];

        for (int s = 0; s < npairs; s++)
        {
            const double *entry  = &cache.data[cache.offset[(size_t)cluster_pair_idxs[s]*cache.nvariants + slot_variant[s]]];
            const int     column = mapped_pair_idx[s];

            for (int p = 0; p < norder; p++)
            {
                Xs[(column*norder + p)*path_lanes + w] = entry[p];
                Ds[(column*norder + p)*path_lanes + w] = entry[norder + p];
            }
        }
    }

    double lane_energy[path_lanes];
    double deriv_by_column[6*path_lanes];

    if (nbody == 3)
        path_sweep_batch<3>(path_trees_3b[clu_idx], Xs, Ds, norder, lane_energy, deriv_by_column);
    else
        path_sweep_batch<6>(path_trees_4b[clu_idx], Xs, Ds, norder, lane_energy, deriv_by_column);

    // Keep the first nclusters lanes; derivatives go back from column order to slot order

    for (int w = 0; w < nclusters; w++)
    {
        energy[w] = lane_energy[w];

        for (int s = 0; s < npairs; s++)
            deriv[w*npairs + s] = deriv_by_column[w*npairs + mapped_pair_idx[s]];
    }
}

// ---------------------------------------------------------------------------------------------
// PART 5: tree sweep of one cluster without the pair cache (keyword nocache)
// ---------------------------------------------------------------------------------------------
// These two functions take the place of compute_3B and compute_4B in the stock loops of the pair
// style. Everything outside the sum over the coefficients is done as in the stock functions:
// the caller computes the distances of the cluster, and set_cheby_polys and get_fcut are called
// for every pair of every cluster. The sum over the coefficients is one scalar path_sweep of the
// coefficient tree. No pair cache, no SIMD batch and no reuse between clusters is involved, so the
// difference in run time to the stock functions is the effect of the tree sweep alone.

void chimesFF::path_compute_3B_nocache(const vector<double> & dx, const vector<double> & dr, const vector<int> & typ_idxs, vector<double> & force, vector<double> & stress, double & energy)
{
    path_compute_nocache(3, dx.data(), dr.data(), typ_idxs.data(), force.data(), stress.data(), energy);
}

void chimesFF::path_compute_4B_nocache(const vector<double> & dx, const vector<double> & dr, const vector<int> & typ_idxs, vector<double> & force, vector<double> & stress, double & energy)
{
    path_compute_nocache(4, dx.data(), dr.data(), typ_idxs.data(), force.data(), stress.data(), energy);
}

void chimesFF::path_compute_nocache(int nbody, const double *dx, const double *dr, const int *typ_idxs, double *force, double *stress, double & energy)
{
    // dx[slot], dr[slot*CHDIM + dim] (second atom minus first atom), typ_idxs[atom]; adds to
    // force[atom*CHDIM + dim], stress[xx xy xz yy yz zz] and energy, as compute_3B/compute_4B do.

    const int   npairs         = (nbody == 3) ? 3 : 6;
    const int (*slot_atoms)[2] = (nbody == 3) ? chimes_path_slot_atoms_3b : chimes_path_slot_atoms_4b;
    const int   key            = path_cluster_key(nbody, typ_idxs);
    const int   clu_idx        = (nbody == 3) ? atom_int_trip_map[key] : atom_int_quad_map[key];

    if (clu_idx < 0)    // Skipping an excluded interaction
        return;

    const vector<int>             & mapped_pair_idx = (nbody == 3) ? pair_int_trip_map[key]    : pair_int_quad_map[key];
    const vector<vector<double> > & cutoff          = (nbody == 3) ? chimes_3b_cutoff[clu_idx] : chimes_4b_cutoff[clu_idx];   // [inner, outer][column]

    for (int s = 0; s < npairs; s++)
        if (dx[s] >= cutoff[1][mapped_pair_idx[s]])    // A pair at or beyond its outer cutoff: no interaction
            return;

    // Basis values X_n = fcut*T_n and D_n = dX_n/dr of the pairs of this cluster, stored by
    // parameter-file column (the tree level of the pair)

    const int order  = poly_orders[nbody-2];
    const int norder = order + 1;

    double        Xbuf[6*(path_max_order+1)];
    double        Dbuf[6*(path_max_order+1)];
    const double *X[6];
    const double *D[6];

    for (int s = 0; s < npairs; s++)
    {
        const int col      = mapped_pair_idx[s];
        const int pair_typ = atom_int_pair_map[typ_idxs[slot_atoms[s][0]]*natmtyps + typ_idxs[slot_atoms[s][1]]];

        set_cheby_polys(path_Tn, path_Tnd, dx[s], morse_var[pair_typ], cutoff[0][col], cutoff[1][col], order);

        double fcut, fcutderiv;
        get_fcut(dx[s], cutoff[1][col], fcut, fcutderiv);

        double *x = &Xbuf[col*norder];
        double *d = &Dbuf[col*norder];

        for (int n = 0; n < norder; n++)
        {
            x[n] = fcut * path_Tn[n];
            d[n] = fcut * path_Tnd[n] + fcutderiv * path_Tn[n];
        }

        X[col] = x;
        D[col] = d;
    }

    double cluster_energy;
    double deriv_by_column[6];

    if (nbody == 3)
        path_sweep<3>(path_trees_3b[clu_idx], X, D, cluster_energy, deriv_by_column);
    else
        path_sweep<6>(path_trees_4b[clu_idx], X, D, cluster_energy, deriv_by_column);

    energy += cluster_energy;

    // Forces and stress from dE/dr of each pair, as in the stock functions:
    // fscalar = (dE/dr)/r, force on the first atom += fscalar * dr, on the second -= fscalar * dr

    for (int s = 0; s < npairs; s++)
    {
        const double  fscalar = deriv_by_column[mapped_pair_idx[s]] / dx[s];
        const double *d       = &dr[s*CHDIM];
        double       *f0      = &force[slot_atoms[s][0]*CHDIM];
        double       *f1      = &force[slot_atoms[s][1]*CHDIM];

        for (int dim = 0; dim < CHDIM; dim++)
        {
            f0[dim] += fscalar * d[dim];
            f1[dim] -= fscalar * d[dim];
        }

        stress[0] -= fscalar * d[0] * d[0];    // xx tensor component
        stress[1] -= fscalar * d[0] * d[1];    // xy tensor component
        stress[2] -= fscalar * d[0] * d[2];    // xz tensor component
        stress[3] -= fscalar * d[1] * d[1];    // yy tensor component
        stress[4] -= fscalar * d[1] * d[2];    // yz tensor component
        stress[5] -= fscalar * d[2] * d[2];    // zz tensor component
    }
}

#endif
