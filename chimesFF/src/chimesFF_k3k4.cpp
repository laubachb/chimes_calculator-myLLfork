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
// PathChIMES evaluation, file 3 of 3: reuse kernels k3 (3-body) and k4 (4-body)
////////////////////////////////////////////////////////////////////////////////
//
// The PathChIMES code of class chimesFF is in three files:
//
//   chimesFF.cpp         overview and notation, set-up (path_init), cutoff variants, the per-pair
//                        basis cache, the 2-body SIMD batches
//   chimesFF_csf.cpp     the coefficient trees (compressed sparse fiber, CSF) and the tree sweep
//   chimesFF_k3k4.cpp    this file: the reuse kernels
//
// Contents of this file:
//
//   PART 1 (k3)   3-body term by pair-level reuse: path_init_3B_reuse, path_compute_3B_reuse,
//                 path_3B_reuse_run<NP>. Switched off by the keyword nok3 (or nok).
//   PART 2 (k4)   4-body term by hierarchical reuse with pair-level symmetry: path_init_4B_reuse,
//                 path_compute_4B_reuse, path_4B_reuse_run<NA>. Switched off by nok4 (or nok);
//                 the symmetry alone by nok4sym.
//
// Both kernels read the basis values X and D of every pair from the pair cache
// (chimesFF::path_fill_cache in chimesFF.cpp) and do not use the coefficient trees. They return
// dE/dr summed per pair; the caller (pair_chimes.cpp) converts the sums to forces.
// The overview comment, the notation and the vocabulary (slot, column, key, variant) are at the
// start of the PathChIMES section of chimesFF.cpp.

// ---------------------------------------------------------------------------------------------
// PART 1 (k3): 3-body term by pair-level reuse
// ---------------------------------------------------------------------------------------------
// The tree sweep shares work between the terms of ONE cluster. This kernel also shares work
// between DIFFERENT clusters: all triangles (i,j,k) that contain the same pair (i,j) need the
// same contraction of the coefficient tensor with the basis values of (i,j). In a dense liquid a
// pair belongs to about 7 to 11 triangles, so that contraction is done once instead of 7 to 11
// times.
//
// Cost in multiply-adds, with n = powers per pair and NP = n rounded up to 8:
//     once per (i,j) pair with at least one active triangle:   2 * n * n * NP   (M and Md)
//     per triangle:                                            3 * n * NP + 4 * NP
// All loops have a fixed length that is a multiple of 8, so they run as full vector operations.
string chimesFF::path_init_3B_reuse()
{
    // Hold the 3-body coefficient tensor of every cluster type densely, each jk row padded with zeros
    // to a multiple of 8 doubles, in the order the pair matrices are built in (see below), and
    // allocate the two pair matrices.
    // Returns an empty string on success, otherwise why the 3-body term keeps the tree sweep.

    path_3b_nbasis = 0;
    path_3b_dense.clear();
    //
    // Idea of the kernel: the 3-body energy of a triangle is
    //     E = sum_{a,b,c} C[a][b][c] X_ij[a] X_ik[b] X_jk[c],
    // where C is the coefficient tensor of the triangle's type (zero where the parameter file has
    // no term). The contraction over a depends only on the pair (i,j):
    //     M[b][c] = sum_a X_ij[a] C[a][b][c].
    // M is built once for a pair (i,j) and used by every triangle (i,j,k) on that pair.

    if (path_variants_3b.order <= 0)
        return "no 3-body term";

    // nbasis = number of index values per slot = largest power in the file + 1

    int nbasis = 0;

    for (int t = 0; t < chimes_3b_params.size(); t++)
        for (int c = 0; c < ncoeffs_3b[t]; c++)
            for (int m = 0; m < 3; m++)
                nbasis = max(nbasis, chimes_3b_powers[t][c][m] + 1);

    // The kernel is instantiated for row lengths 8, 16, 24 and 32 (path_compute_3B_reuse)

    if ((nbasis < 2) || (nbasis > 32))
        return "3-body powers outside 1..31";

    // stride = row length of M: nbasis rounded up to a multiple of 8, so that a row is one to four
    // full 512-bit vectors. The padding entries of the dense tensor stay zero.

    const int nkeys  = path_ncluster_keys(3);
    const int stride = (nbasis + 7) / 8 * 8;

    // One dense tensor per ordered triplet of atom types (key), not per parameter-file triplet
    // type: the slot-to-column permutation depends on the order of the atom types, and applying
    // it here removes it from the inner loops.

    path_3b_dense.resize(nkeys);

    for (int key = 0; key < nkeys; key++)
    {
        int trip_idx = atom_int_trip_map[key];

        if (trip_idx < 0)    // Excluded triplet type: no tensor, the kernel skips it (null pointer)
            continue;

        const vector<int> & mapped_pair_idx = pair_int_trip_map[key];
        chimesPathAlignedBuffer & dense = path_3b_dense[key];

        // Zero-initialized; entries without a term in the parameter file stay zero and add nothing
        dense.alloc((size_t)nbasis*nbasis*stride);

        for (int c = 0; c < ncoeffs_3b[trip_idx]; c++)
        {
            const vector<int> & powers = chimes_3b_powers[trip_idx][c];

            // Entry [a][b][c] is stored at [chunk][a][lane], where b*stride + c = 8*chunk + lane, so
            // that one 8-wide piece of the pair matrices is contracted from consecutive memory
            //
            // powers[mapped_pair_idx[s]] is the power that this term gives to slot s (0 ij, 1 ik,
            // 2 jk). row_pos is the position of (b,c) in the padded matrix M. "+=" and not "=":
            // a file may list the same power tuple more than once.

            size_t row_pos = (size_t)powers[mapped_pair_idx[1]]*stride + powers[mapped_pair_idx[2]];
            size_t linear  = ((row_pos/8)*nbasis + powers[mapped_pair_idx[0]])*8 + row_pos%8;

            dense.p[linear] += chimes_3b_params[trip_idx][c];
        }
    }

    // M (contracted with X_ij) and Md (contracted with D_ij), 64-byte aligned

    path_3b_M .alloc((size_t)nbasis*stride);
    path_3b_Md.alloc((size_t)nbasis*stride);

    path_3b_nbasis = nbasis;
    path_3b_stride = stride;

    return "";
}

size_t chimesFF::path_3B_reuse_bytes()
{
    size_t bytes = path_3b_M.bytes() + path_3b_Md.bytes();

    for (int key = 0; key < path_3b_dense.size(); key++)
        bytes += path_3b_dense[key].bytes();

    return bytes;
}

void chimesFF::path_3B_reuse_counts(long long counts[2])
{
    counts[0] = path_3b_counts[0];
    counts[1] = path_3b_counts[1];
}

void chimesFF::path_compute_3B_reuse(int ntriangles, const int *keys, const int *pair_idxs, double *pair_deriv, double & energy)
{
    // The row length is a template argument so that the inner loops have a constant trip count
    // and compile to whole-vector operations without remainder loops.

    switch (path_3b_stride)
    {
        case 8:  path_3B_reuse_run<8> (ntriangles, keys, pair_idxs, pair_deriv, energy); break;
        case 16: path_3B_reuse_run<16>(ntriangles, keys, pair_idxs, pair_deriv, energy); break;
        case 24: path_3B_reuse_run<24>(ntriangles, keys, pair_idxs, pair_deriv, energy); break;
        default: path_3B_reuse_run<32>(ntriangles, keys, pair_idxs, pair_deriv, energy); break;
    }
}

// The kernel itself. Structure:
//
//     for each run of consecutive triangles with the same (i,j) pair and the same type:
//         for each triangle (i,j,k) in the run that is inside all cutoffs:
//             the first time: contract the tensor with X_ij and D_ij  ->  M, Md   (once per run)
//             contract M and Md with X_ik and D_ik                    ->  u, t, ud
//             dot products with X_jk and D_jk                         ->  E and three derivatives
//         store the summed dE/dr_ij of the run
template <int NP>
void chimesFF::path_3B_reuse_run(int ntriangles, const int *keys, const int *pair_idxs, double *pair_deriv, double & energy)
{
    // NP = row length (basis functions per slot rounded up to a multiple of 8). Slots of pair_idxs:
    // 0 ij, 1 ik, 2 jk.
    //
    // Input: ntriangles triangles, sorted by the caller so that triangles on the same (i,j) pair
    // and of the same type are consecutive. keys[q] is the type key of triangle q and
    // pair_idxs[3q..3q+2] are the registry indices of its three pairs.
    // Output: the summed energy is added to "energy", and dE/dr of every pair is added to
    // pair_deriv[pair index]. Forces are formed from pair_deriv by the caller.

    const int nbasis = path_3b_nbasis;
    const int norder = path_variants_3b.order + 1;
    const int nvar   = path_cache_3b.nvariants;

    // Pair cache: offset[pair*nvar + variant] is the position in data of X_0..X_order followed by
    // D_0..D_order, or -1 if the pair is at or beyond the outer cutoff of that variant.

    const int    *offset = path_cache_3b.offset.data();
    const double *data   = path_cache_3b.data.data();

    double *M  = path_3b_M.p;
    double *Md = path_3b_Md.p;

    double    energy_sum = 0.0;
    long long nmatrices  = 0;
    long long nevaluated = 0;
    int       run_begin  = 0;

    while (run_begin < ntriangles)
    {
        // A run of triangles of one type on one pair (i,j)

        // The run is identified by the pair index of slot 0 (ij) and by the type key. The key must be
        // part of the test because, with several elements, triangles on one pair can have third atoms
        // of different elements and then use different coefficient tensors.
        const int key  = keys[run_begin];
        const int p_ij = pair_idxs[3*run_begin];

        int run_end = run_begin + 1;

        while ((run_end < ntriangles) && (pair_idxs[3*run_end] == p_ij) && (keys[run_end] == key))
            run_end++;

        const double *dense = path_3b_dense[key].p;

        if (dense != nullptr)    // Null for an excluded triplet type
        {
            // slot_variant[s] = which cached polynomial set slot s of this triangle type uses

            const int *slot_variant = path_variants_3b.slot_variant[key].data();
            const int  off_ij       = offset[(size_t)p_ij*nvar + slot_variant[0]];

            // M is built only when the first triangle of the run that is inside all three cutoffs
            // is found, so a run without such a triangle costs no contraction. G_ij collects
            // dE/dr_ij over the run and is stored once at the end.

            bool   built = false;
            double G_ij  = 0.0;

            for (int q = run_begin; (q < run_end) && (off_ij >= 0); q++)
            {
                const int p_ik   = pair_idxs[3*q+1];
                const int p_jk   = pair_idxs[3*q+2];
                const int off_ik = offset[(size_t)p_ik*nvar + slot_variant[1]];
                const int off_jk = offset[(size_t)p_jk*nvar + slot_variant[2]];

                // A pair beyond its outer cutoff: the cutoff function is zero, the triangle
                // contributes nothing (compute_3B returns early in the same case)

                if ((off_ik < 0) || (off_jk < 0))
                    continue;

                if (!built)
                {
                    // Contract the ij mode: M[b][c] = sum_a X_ij[a] C[a][b][c], Md with D_ij. Each
                    // 8-wide piece of M and Md is accumulated over a and stored once.
                    //
                    // The dense tensor was stored so that the nbasis values of index a for the
                    // 8-wide piece starting at position r of M are the 8*nbasis consecutive
                    // doubles at dense + r*nbasis. m and md stay in registers during the a loop.

                    const double *x_ij = data + off_ij;
                    const double *d_ij = x_ij + norder;
                    const int     nrow = nbasis*NP;

                    for (int r = 0; r < nrow; r += 8)
                    {
                        const double *dense_r = dense + (size_t)r*nbasis;

                        alignas(64) double m[8], md[8];

                        for (int l = 0; l < 8; l++)
                        {
                            m[l]  = 0.0;
                            md[l] = 0.0;
                        }

                        for (int a = 0; a < nbasis; a++)
                        {
                            const double xa = x_ij[a];
                            const double da = d_ij[a];

                            #pragma omp simd
                            for (int l = 0; l < 8; l++)
                            {
                                m[l]  += xa * dense_r[8*a + l];
                                md[l] += da * dense_r[8*a + l];
                            }
                        }

                        for (int l = 0; l < 8; l++)
                        {
                            M[r + l]  = m[l];
                            Md[r + l] = md[l];
                        }
                    }

                    built = true;
                    nmatrices++;
                }

                // From here on: one triangle, using the matrices of its run
                nevaluated++;

                const double *x_ik = data + off_ik;
                const double *d_ik = x_ik + norder;
                const double *x_jk = data + off_jk;
                const double *d_jk = x_jk + norder;

                // u = M^T x_ik, t = M^T d_ik, ud = Md^T x_ik; then E = u.x_jk, dE/dr_jk = u.d_jk,
                // dE/dr_ik = t.x_jk, dE/dr_ij = ud.x_jk
                //
                // xc and dc are x_jk and d_jk padded with zeros to the row length, so the padded
                // columns of M add nothing.

                alignas(64) double u[NP], t[NP], ud[NP], xc[NP], dc[NP];

                for (int c = 0; c < NP; c++)
                {
                    u[c]  = 0.0;
                    t[c]  = 0.0;
                    ud[c] = 0.0;
                    xc[c] = (c < nbasis) ? x_jk[c] : 0.0;
                    dc[c] = (c < nbasis) ? d_jk[c] : 0.0;
                }

                for (int b = 0; b < nbasis; b++)
                {
                    // Not restrict-qualified: the rows were written through M and Md in this run, and
                    // block-scope restrict pointers into them let the compiler read them stale
                    // Row b of the two matrices (index b belongs to the ik pair, the position in the row to jk)
                    const double *M_b  = M  + b*NP;
                    const double *Md_b = Md + b*NP;
                    const double  xb   = x_ik[b];
                    const double  db   = d_ik[b];

                    #pragma omp simd
                    for (int c = 0; c < NP; c++)
                    {
                        u[c]  += xb * M_b[c];
                        t[c]  += db * M_b[c];
                        ud[c] += xb * Md_b[c];
                    }
                }

                // Four dot products over the jk index give the energy and the three derivatives

                double e = 0.0, g_ik = 0.0, g_jk = 0.0, g_ij = 0.0;

                #pragma omp simd reduction(+:e,g_ik,g_jk,g_ij)
                for (int c = 0; c < NP; c++)
                {
                    e    += u[c]  * xc[c];
                    g_jk += u[c]  * dc[c];
                    g_ik += t[c]  * xc[c];
                    g_ij += ud[c] * xc[c];
                }

                // dE/dr_ik and dE/dr_jk are stored now: these pairs differ from triangle to triangle. The ij
                // pair is the same for the whole run, so its derivative is summed locally.
                energy_sum += e;
                G_ij       += g_ij;

                pair_deriv[p_ik] += g_ik;
                pair_deriv[p_jk] += g_jk;
            }

            if (built)
                pair_deriv[p_ij] += G_ij;
        }

        run_begin = run_end;
    }

    // Diagnostics: matrices built and triangles evaluated (reported with CHIMES_TIMING=1)

    path_3b_counts[0] += nmatrices;
    path_3b_counts[1] += nevaluated;

    energy += energy_sum;
}

// ---------------------------------------------------------------------------------------------
// PART 2 (k4): 4-body term by hierarchical reuse
// ---------------------------------------------------------------------------------------------
// The list of quadruplets of one owner atom i has a nested structure:
//
//     pair (i,j)
//         triangle (i,j,k)            several per pair
//             tetrahedron (i,j,k,l)   several per triangle
//
// All tetrahedra under one pair share the basis values of (i,j); all tetrahedra under one
// triangle also share those of (i,k) and (j,k). The kernel contracts the 6-index coefficient
// tensor with one pair at a time, in that order, and keeps each partial result for as long as
// the pair or the triangle stays the same.
//
// Cost in multiply-adds, with n = powers per pair:
//     once per (i,j) run:      n^6 (T1)            + n^6 (ij derivative)     [about half with symmetry]
//     once per triangle:       n^5 (T2) + n^4 (R)  + 2 n^5 (V and W2)
//     per tetrahedron:         about 3 n^3
// The default code spends (number of terms) * 42 multiplications per tetrahedron. The kernel
// pays off when a pair has many triangles and a triangle many tetrahedra, which is the case for
// the cutoffs of the published 4-body models.
string chimesFF::path_init_4B_reuse(bool use_symmetry)
{
    // Hold the 4-body coefficient tensor of every cluster type densely, in the face-first slot
    // order [ij ik jk | il jl kl], and allocate the scratch of the hierarchical kernel. Returns an
    // empty string on success, otherwise why the 4-body term keeps the tree sweep.
    //
    // Idea of the kernel: the 4-body energy of a tetrahedron (i,j,k,l) is
    //     E = sum_{a..f} C[a][b][c][d][e][f] X_ij[a] X_ik[b] X_jk[c] X_il[d] X_jl[e] X_kl[f].
    // Contracting the indices in the order ij, then ik and jk, then il, jl, kl gives partial
    // results that depend only on the pair (i,j) and only on the triangle (i,j,k). With the
    // tetrahedra sorted by (i,j,k), each partial result is formed once and used by every
    // tetrahedron that shares the pair or the triangle. This is why the slots are reordered
    // "face first": the three pairs of the face (i,j,k) come before the three pairs to atom l.

    path_4b_nbasis = 0;
    path_4b_dense.clear();
    path_4b_symmetric.clear();

    if (path_variants_4b.order <= 0)
        return "no 4-body term";

    // nbasis = number of index values per slot = largest power in the file + 1

    for (int q = 0; q < chimes_4b_params.size(); q++)
        for (int c = 0; c < ncoeffs_4b[q]; c++)
            for (int m = 0; m < 6; m++)
                path_4b_nbasis = max(path_4b_nbasis, chimes_4b_powers[q][c][m] + 1);


    // The kernel is instantiated for 2..8 index values per slot (path_compute_4B_reuse). The
    // dense tensor has nbasis^6 entries (8^6 doubles = 2 MB at the upper limit).

    if ((path_4b_nbasis < 2) || (path_4b_nbasis > 8))
        return "4-body powers outside 1..7";

    static const int face_first[6] = {0, 1, 3, 2, 4, 5};    // Slot order ij ik jk il jl kl in terms of ij ik il jk jl kl

    const int    nkeys = path_ncluster_keys(4);
    const int    nbasis = path_4b_nbasis;
    // n6 = entries of one dense tensor. One tensor is stored per key (ordered atom types).
    const size_t n6 = (size_t)nbasis*nbasis*nbasis*nbasis*nbasis*nbasis;

    path_4b_dense.resize(nkeys);
    path_4b_symmetric.assign(nkeys, 0);

    for (int key = 0; key < nkeys; key++)
    {
        int quad_idx = atom_int_quad_map[key];

        if (quad_idx < 0)    // Excluded quadruplet type
            continue;

        const vector<int> & mapped_pair_idx = pair_int_quad_map[key];
        chimesPathAlignedBuffer & dense = path_4b_dense[key];

        dense.alloc(n6);    // Zero-initialized

        // Scatter the coefficients. The linear index is built from the six powers taken in
        // face-first slot order, each mapped to its parameter-file column for this ordering of
        // the atom types. "+=": a file may list the same power tuple more than once.

        for (int c = 0; c < ncoeffs_4b[quad_idx]; c++)
        {
            size_t linear = 0;

            for (int k = 0; k < 6; k++)
                // face_first[k] = calculator slot stored at tensor position k; mapped_pair_idx turns the slot
                // into the parameter-file column whose power is read. The first position (ij) is the most
                // significant digit, so dense + a*n^5 is the slab for ij power a.
                linear = linear*nbasis + chimes_4b_powers[quad_idx][c][mapped_pair_idx[face_first[k]]];

            dense.p[linear] += chimes_4b_params[quad_idx][c];
        }

        // Exchange of atoms k and l: entry [ij][ik jk][il jl][kl] against [ij][il jl][ik jk][kl].
        // Only exact equality allows the mirrored table.
        //
        // If atoms k and l have the same element, exchanging them leaves the energy unchanged,
        // and the coefficient tensor is then symmetric under the exchange of the index pair
        // (b,c) = (ik,jk) with the index pair (d,e) = (il,jl). The kernel then contracts only
        // the half de >= bc of the ij mode and copies the other half. The symmetry is not assumed
        // from the atom types: it is tested entry by entry on the tensor itself, so a parameter
        // file without it is evaluated with the full contraction.

        // Measured: a gain for 4 or more basis functions per slot, a loss for 3 (rows too short)

        const size_t n2 = (size_t)nbasis*nbasis;
        bool symmetric = use_symmetry && (nbasis >= 4);

        // Compare entry (a, bc, de, f) with entry (a, de, bc, f) for all de > bc. The loops stop at the
        // first difference.
        for (size_t a = 0; (a < nbasis) && symmetric; a++)
            for (size_t bc = 0; (bc < n2) && symmetric; bc++)
                for (size_t de = bc+1; (de < n2) && symmetric; de++)
                    for (size_t f = 0; f < nbasis; f++)
                        if (dense.p[((a*n2 + bc)*n2 + de)*nbasis + f] != dense.p[((a*n2 + de)*n2 + bc)*nbasis + f])
                            symmetric = false;

        path_4b_symmetric[key] = symmetric;
    }

    // Scratch of the kernel (index letters: a ij, b ik, c jk, d il, e jl, f kl):
    //   T1[b c d e f]  tensor contracted with X_ij                    (one per (i,j) run)
    //   T2[c d e f]    T1 contracted with X_ik                        (one per triangle)
    //   R [d e f]      T2 contracted with X_jk                        (one per triangle)
    //   W [d e f]      sum over the tetrahedra of a triangle of X_il[d] X_jl[e] X_kl[f]
    //   V [b c]        T1 contracted with W, for the ik and jk derivatives
    //   W2[b c d e f]  sum over the triangles of a run of X_ik[b] X_jk[c] W[d e f], for the ij
    //                  derivative

    path_4b_T1.alloc(n6/nbasis);
    path_4b_W2.alloc(n6/nbasis);
    path_4b_T2.alloc(n6/nbasis/nbasis);
    path_4b_R .alloc((size_t)nbasis*nbasis*nbasis);
    path_4b_W .alloc((size_t)nbasis*nbasis*nbasis);
    path_4b_V .alloc((size_t)nbasis*nbasis);

    return "";
}

size_t chimesFF::path_4B_reuse_bytes()
{
    size_t bytes = 0;

    for (int key = 0; key < path_4b_dense.size(); key++)
        bytes += path_4b_dense[key].bytes();

    bytes += path_4b_T1.bytes() + path_4b_W2.bytes() + path_4b_T2.bytes()
           + path_4b_R.bytes()  + path_4b_W.bytes()  + path_4b_V.bytes();

    return bytes;
}

void chimesFF::path_4B_reuse_counts(long long counts[3])
{
    for (int k = 0; k < 3; k++)
        counts[k] = path_4b_counts[k];
}

void chimesFF::path_compute_4B_reuse(int key, int nclusters, const int *atoms, const int *pair_idxs, double *pair_deriv, double & energy)
{
    // nbasis is a template argument so that every loop bound in the kernel is a compile-time
    // constant

    switch (path_4b_nbasis)
    {
        case 2:  path_4B_reuse_run<2>(key, nclusters, atoms, pair_idxs, pair_deriv, energy); break;
        case 3:  path_4B_reuse_run<3>(key, nclusters, atoms, pair_idxs, pair_deriv, energy); break;
        case 4:  path_4B_reuse_run<4>(key, nclusters, atoms, pair_idxs, pair_deriv, energy); break;
        case 5:  path_4B_reuse_run<5>(key, nclusters, atoms, pair_idxs, pair_deriv, energy); break;
        case 6:  path_4B_reuse_run<6>(key, nclusters, atoms, pair_idxs, pair_deriv, energy); break;
        case 7:  path_4B_reuse_run<7>(key, nclusters, atoms, pair_idxs, pair_deriv, energy); break;
        default: path_4B_reuse_run<8>(key, nclusters, atoms, pair_idxs, pair_deriv, energy); break;
    }
}

// The kernel itself. Structure (forward contractions on the left, derivatives on the right):
//
//     for each run of tetrahedra with the same (i,j):
//         T1 = tensor . X_ij                                   W2 = 0
//         for each triangle (i,j,k) in the run:
//             T2 = T1 . X_ik ;  R = T2 . X_jk                  W = 0
//             for each tetrahedron (i,j,k,l) on the triangle:
//                 E += R . X_il . X_jl . X_kl                  dE/dr_il, dE/dr_jl, dE/dr_kl
//                                                              W += X_il (x) X_jl (x) X_kl
//             V = T1 . W                                       dE/dr_ik, dE/dr_jk from V
//                                                              W2 += X_ik (x) X_jk (x) W
//         dE/dr_ij = D_ij . (tensor . W2)
//
// "." is a contraction (sum over the shared indices) and "(x)" an outer product. The right-hand
// column is reverse-mode differentiation of the left-hand column: W and W2 collect, for each
// entry of R and T1, how much the energy of the run depends on it.
template <int NA>
void chimesFF::path_4B_reuse_run(int key, int nclusters, const int *atoms, const int *pair_idxs, double *pair_deriv, double & energy)
{
    // NA = basis functions per slot. Slots of pair_idxs: 0 ij, 1 ik, 2 il, 3 jk, 4 jl, 5 kl; the
    // dense tensor is indexed [ij][ik][jk][il][jl][kl].
    //
    // Input: nclusters tetrahedra of one type (key), sorted by the caller by (i,j), then k.
    // atoms[4q..4q+3] are the atoms of tetrahedron q and pair_idxs[6q..6q+5] the registry indices
    // of its pairs. Every tetrahedron passed in is active (all six pairs inside their cutoffs).
    // Output: the energy is added to "energy" and dE/dr of every pair to pair_deriv[pair index].
    //
    // The derivatives use the reverse (adjoint) form of the same contractions. With
    //     E_run = sum_{triangles} sum_{tetrahedra} C . X_ij X_ik X_jk X_il X_jl X_kl,
    //   - il, jl, kl: computed per tetrahedron from R, which already holds the other three modes;
    //   - ik, jk: per triangle, from T1 contracted with W = sum_tetrahedra X_il X_jl X_kl;
    //   - ij: per run, from the tensor contracted with W2 = sum_triangles X_ik X_jk W.
    // Each derivative is thus formed once per pair occurrence in the run, not once per tetrahedron.

    // Powers of NA, the sizes of the partially contracted tensors
    constexpr int N2 = NA*NA, N3 = N2*NA, N4 = N3*NA, N5 = N4*NA;

    const chimesPathCache & cache  = path_cache_4b;
    const int                 norder = path_variants_4b.order + 1;
    const vector<int>       & slot_variant = path_variants_4b.slot_variant[key];

    const bool symmetric = path_4b_symmetric[key];

    // __restrict tells the compiler that these arrays do not overlap, which it needs in order to
    // vectorize the loops that read one and write another
    const double *__restrict dense = path_4b_dense[key].p;
    double *__restrict T1 = path_4b_T1.p;
    double *__restrict W2 = path_4b_W2.p;
    double *__restrict T2 = path_4b_T2.p;
    double *__restrict R  = path_4b_R.p;
    double *__restrict W  = path_4b_W.p;
    double *__restrict V  = path_4b_V.p;

    // Cached polynomials of the pair in slot s: X_0..X_order followed by D_0..D_order

    auto X = [&](int pair_idx, int s) -> const double *
    {
        return &cache.data[cache.offset[(size_t)pair_idx*cache.nvariants + slot_variant[s]]];
    };

    double energy_sum = 0.0;
    int    run_begin  = 0;

    while (run_begin < nclusters)
    {
        // A run of clusters with the same (i,j): contract the ij mode once.
        // T1[b c d e f] = sum_a X_ij[a] dense[a][b c d e f]

        int run_end = run_begin + 1;

        while ((run_end < nclusters) && (atoms[4*run_end] == atoms[4*run_begin]) && (atoms[4*run_end+1] == atoms[4*run_begin+1]))
            run_end++;

        path_4b_counts[0]++;    // Diagnostics: number of (i,j) runs

        const int    *run_pairs = pair_idxs + 6*run_begin;
        const double *x_ij      = X(run_pairs[0], 0);

        // The ij adjoint is accumulated over the triangles of this run

        for (int i = 0; i < N5; i++)
            W2[i] = 0.0;

        if (symmetric)
        {
            // T1[bc][de][f] = T1[de][bc][f]: contract the rows de >= bc, then copy them to de < bc
            //
            // T1 is addressed as [bc][de][f] with bc and de in 0..N2-1. For a given bc the
            // elements with de >= bc are the contiguous range [bc*N3 + bc*NA, (bc+1)*N3), so the
            // contraction over a is one SIMD loop over that range. This is about half the work
            // of the full contraction.

            for (int bc = 0; bc < N2; bc++)
            {
                const int begin = bc*N3 + bc*NA;
                const int end   = (bc+1)*N3;

                #pragma omp simd
                for (int i = begin; i < end; i++)
                    T1[i] = 0.0;

                for (int a = 0; a < NA; a++)
                {
                    const double            xa     = x_ij[a];
                    const double *__restrict dense_a = dense + (size_t)a*N5;

                    #pragma omp simd
                    for (int i = begin; i < end; i++)
                        T1[i] += xa * dense_a[i];
                }
            }

            // Mirror: row (bc, de) with de < bc is a copy of row (de, bc), NA values of f each

            for (int bc = 1; bc < N2; bc++)
                for (int de = 0; de < bc; de++)
                    memcpy(&T1[bc*N3 + de*NA], &T1[de*N3 + bc*NA], NA*sizeof(double));
        }
        else
        {
            // Full contraction over a: NA scaled additions of N5 doubles

            for (int i = 0; i < N5; i++)
                T1[i] = 0.0;

            for (int a = 0; a < NA; a++)
            {
                const double            xa     = x_ij[a];
                const double *__restrict dense_a = dense + (size_t)a*N5;

                #pragma omp simd
                for (int i = 0; i < N5; i++)
                    T1[i] += xa * dense_a[i];
            }
        }

        // Loop over the triangles (faces) of this run
        int face_begin = run_begin;

        while (face_begin < run_end)
        {
            // A triangle (i,j,k) shared by consecutive tetrahedra: contract the ik and jk modes once

            int face_end = face_begin + 1;

            while ((face_end < run_end) && (atoms[4*face_end+2] == atoms[4*face_begin+2]))
                face_end++;

            path_4b_counts[1]++;                           // Diagnostics: triangles
            path_4b_counts[2] += face_end - face_begin;    // Diagnostics: tetrahedra

            const int    *face_pairs = pair_idxs + 6*face_begin;
            const double *x_ik       = X(face_pairs[1], 1);
            const double *x_jk       = X(face_pairs[3], 3);

            // T2[c d e f] = sum_b X_ik[b] T1[b][c d e f]

            for (int i = 0; i < N4; i++)
                T2[i] = 0.0;

            for (int b = 0; b < NA; b++)
            {
                const double            xb   = x_ik[b];
                const double *__restrict T1_b = T1 + b*N4;

                #pragma omp simd
                for (int i = 0; i < N4; i++)
                    T2[i] += xb * T1_b[i];
            }

            // R[d e f] = sum_c X_jk[c] T2[c][d e f]. R is the effective 3-index coefficient
            // tensor for the three pairs to atom l, for this triangle. W (the adjoint of R) is
            // accumulated over the tetrahedra of the triangle.

            for (int i = 0; i < N3; i++)
            {
                R[i] = 0.0;
                W[i] = 0.0;
            }

            for (int c = 0; c < NA; c++)
            {
                const double            xc   = x_jk[c];
                const double *__restrict T2_c = T2 + c*N3;

                #pragma omp simd
                for (int i = 0; i < N3; i++)
                    R[i] += xc * T2_c[i];
            }

            // Each tetrahedron on the face: the three l-side modes

            for (int q = face_begin; q < face_end; q++)
            {
                const int    *pairs = pair_idxs + 6*q;
                const double *x_il  = X(pairs[2], 2), *d_il = x_il + norder;
                const double *x_jl  = X(pairs[4], 4), *d_jl = x_jl + norder;
                const double *x_kl  = X(pairs[5], 5), *d_kl = x_kl + norder;

                // S[e f] = sum_d X_il[d] R[d][e f] and Sd[e f] the same with D_il

                alignas(64) double S[N2], Sd[N2], W_ef[N2];

                for (int ef = 0; ef < N2; ef++)
                {
                    S[ef]  = 0.0;
                    Sd[ef] = 0.0;
                }

                for (int d = 0; d < NA; d++)
                {
                    const double *__restrict R_d = R + d*N2;
                    const double x = x_il[d], dx = d_il[d];

                    #pragma omp simd
                    for (int ef = 0; ef < N2; ef++)
                    {
                        S[ef]  += x  * R_d[ef];
                        Sd[ef] += dx * R_d[ef];
                    }
                }

                // Contract e (jl) and f (kl). Replacing one X by the matching D gives the
                // derivative with respect to that pair's distance:
                //   e    = sum_ef X_jl[e] S [e f] X_kl[f]
                //   G_jl = sum_ef D_jl[e] S [e f] X_kl[f]
                //   G_kl = sum_ef X_jl[e] S [e f] D_kl[f]
                //   G_il = sum_ef X_jl[e] Sd[e f] X_kl[f]
                // W_ef[e f] = X_jl[e] X_kl[f] is kept for the adjoint W below.

                double e = 0.0, G_il = 0.0, G_jl = 0.0, G_kl = 0.0;

                for (int ee = 0; ee < NA; ee++)
                {
                    double sf = 0.0, sdf = 0.0, sfd = 0.0;

                    for (int f = 0; f < NA; f++)
                    {
                        sf  += S[ee*NA+f]  * x_kl[f];
                        sdf += S[ee*NA+f]  * d_kl[f];
                        sfd += Sd[ee*NA+f] * x_kl[f];

                        W_ef[ee*NA+f] = x_jl[ee] * x_kl[f];
                    }

                    e    += x_jl[ee] * sf;
                    G_jl += d_jl[ee] * sf;
                    G_kl += x_jl[ee] * sdf;
                    G_il += x_jl[ee] * sfd;
                }

                // W[d e f] += X_il[d] X_jl[e] X_kl[f]

                for (int d = 0; d < NA; d++)
                {
                    const double x = x_il[d];
                    double *__restrict W_d = W + d*N2;

                    #pragma omp simd
                    for (int ef = 0; ef < N2; ef++)
                        W_d[ef] += x * W_ef[ef];
                }

                energy_sum += e;

                pair_deriv[pairs[2]] += G_il;
                pair_deriv[pairs[4]] += G_jl;
                pair_deriv[pairs[5]] += G_kl;
            }

            // Triangle derivatives (ik, jk): V[bc] = sum_def T1[bc def] W[def].
            // The energy of all tetrahedra on this triangle is sum_bc X_ik[b] X_jk[c] V[b c], so
            // dE/dr_ik = sum_bc D_ik[b] X_jk[c] V[b c] and dE/dr_jk = sum_bc X_ik[b] D_jk[c] V[b c].
            // (x_ik[norder+b] is D_ik[b]: the derivatives follow the values in the cache entry.)

            for (int bc = 0; bc < N2; bc++)
            {
                const double *__restrict T1_bc = T1 + bc*N3;
                double acc = 0.0;

                #pragma omp simd reduction(+:acc)
                for (int i = 0; i < N3; i++)
                    acc += T1_bc[i] * W[i];

                V[bc] = acc;
            }

            double G_ik = 0.0, G_jk = 0.0;

            for (int b = 0; b < NA; b++)
            {
                for (int c = 0; c < NA; c++)
                {
                    G_ik += V[b*NA+c] * x_ik[norder+b] * x_jk[c];
                    G_jk += V[b*NA+c] * x_ik[b]        * x_jk[norder+c];
                }
            }

            pair_deriv[face_pairs[1]] += G_ik;
            pair_deriv[face_pairs[3]] += G_jk;

            // Pair adjoint: W2[bc def] += x_ik[b] x_jk[c] W[def].
            // After the last triangle of the run, the run energy is sum_a X_ij[a] (dense[a] . W2).

            for (int b = 0; b < NA; b++)
            {
                for (int c = 0; c < NA; c++)
                {
                    const double x_bc = x_ik[b] * x_jk[c];
                    double *__restrict W2_bc = W2 + (b*NA+c)*N3;

                    #pragma omp simd
                    for (int i = 0; i < N3; i++)
                        W2_bc[i] += x_bc * W[i];
                }
            }

            face_begin = face_end;
        }

        // Pair derivative (ij) from the full adjoint of the run:
        // dE/dr_ij = sum_a D_ij[a] * sum_{bcdef} dense[a][b c d e f] W2[b c d e f]

        double G_ij = 0.0;

        if (symmetric)
        {
            // dense[a][bc][de][f] = dense[a][de][bc][f]: fold the adjoint onto the rows de >= bc
            //
            // Because dense is the same at (bc,de) and (de,bc), the sum over all (bc,de) equals
            // the sum over de >= bc of dense times (W2[bc,de] + W2[de,bc]) for de > bc, and
            // dense times W2[bc,bc] on the diagonal. First add the lower rows of W2 onto the
            // upper rows, then take the dot product over the upper half only (the same contiguous
            // ranges as in the T1 contraction).

            for (int bc = 0; bc < N2; bc++)
            {
                for (int de = bc+1; de < N2; de++)
                {
                    double lower[NA];

                    memcpy(lower, &W2[de*N3 + bc*NA], NA*sizeof(double));

                    for (int f = 0; f < NA; f++)
                        W2[bc*N3 + de*NA + f] += lower[f];
                }
            }

            double acc[NA];

            for (int a = 0; a < NA; a++)
                acc[a] = 0.0;

            for (int bc = 0; bc < N2; bc++)
            {
                const int begin = bc*N3 + bc*NA;
                const int end   = (bc+1)*N3;

                for (int a = 0; a < NA; a++)
                {
                    const double *__restrict dense_a = dense + (size_t)a*N5;
                    double acc_a = 0.0;

                    #pragma omp simd reduction(+:acc_a)
                    for (int i = begin; i < end; i++)
                        acc_a += dense_a[i] * W2[i];

                    acc[a] += acc_a;
                }
            }

            for (int a = 0; a < NA; a++)
                G_ij += x_ij[norder+a] * acc[a];
        }
        else
        {
            // Full dot product of each slab dense[a] with W2

            for (int a = 0; a < NA; a++)
            {
                const double *__restrict dense_a = dense + (size_t)a*N5;
                double acc = 0.0;

                #pragma omp simd reduction(+:acc)
                for (int i = 0; i < N5; i++)
                    acc += dense_a[i] * W2[i];

                G_ij += x_ij[norder+a] * acc;
            }
        }

        pair_deriv[run_pairs[0]] += G_ij;

        // Next (i,j) run
        run_begin = run_end;
    }

    energy += energy_sum;
}

#endif
