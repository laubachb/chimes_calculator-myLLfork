/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   http://lammps.sandia.gov, Sandia National Laboratories
   Steve Plimpton, sjplimp@sandia.gov

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   Contributing author: Rebecca K. Lindsey (LLNL)
------------------------------------------------------------------------- */

#ifdef PAIR_CLASS

PairStyle(chimesFF,PairCHIMES); // PairStyle(key, class)

#else

#ifndef LMP_PAIR_CHIMES_H
#define LMP_PAIR_CHIMES_H


#include "pair.h"

#include "chimesFF.h"
#include <vector>	


/*	Functions required by LAMMPS:


settings 	(done)		reads the input script line with arguments defined here
coeff		(done)		set coefficients for one i,j pair type
compute		(done)		workhorse routine that computes pairwise interactions
init_one	(done)		perform initalization for one i,j type pair
init_style 	(done)		initialization specific to this pair style

write_restart			write i,j pair coeffs to restart file
read_restart			read i,j pair coeffs from restart file
write_restart_settings	write global settings to restart file
read_restart_settings	read global settings from restart file
single				    force and energy fo a single pairwise interaction between two atoms
*/

	
namespace LAMMPS_NS
{
	class PairCHIMES : public Pair 
	{
	 	public:
			
			// Variable definitions
			
			chimesFF chimes_calculator;   // chimesFF instance
			
			char * chimesFF_paramfile;	  // ChIMES parameter file
			
			std::vector<int> chimes_type; // For i = LMP atom type indx, chimes_type[i-1] gives the ChIMES parameter file type idx
			
			double maxcut_3b;
			double maxcut_4b;
				
			int n_3mers;				   // number of neighborlist_Xmers entries
			int n_4mers;
			
			std::vector<std::vector<int> > neighborlist_3mers;	// custom neighbor list; neighborlist_Xmers[cluster idx][atom in cluster idx]
			std::vector<std::vector<int> > neighborlist_4mers;
#ifdef CHIMES_SUBGRAPH_REUSE
			std::vector<std::pair<int,int> > neighborlist_4mer_groups;	// [begin, end) of the neighborlist_4mers entries sharing a triplet
			std::vector<chimesFF::chimes4BTripletReuseTmp> reuse_pool;	// subgraph reuse: B_ijk per type of the fourth atom
			std::vector<int> reuse_state;								// per type of the fourth atom: -1 not prepared, 0 direct, 1 reuse
#endif
            
            // Prepare files necessary for ChIMES fitting 
            
            bool     for_fitting;

#ifdef CHIMES_PATH
			// PathChIMES evaluation (pair_style chimesFF pathchimes)

			// Switches. use_path is set by the keyword "pathchimes"; the others default to true and are turned
			// off by the keyword given in brackets, for testing one component at a time.
			bool                use_path;             // Evaluate the 3- and 4-body terms through the chimesFF pair cache
			bool                path_cache;           // Basis values of a pair computed once per step and stored (keyword nocache: computed per cluster as in compute_3B/compute_4B, stock cluster loops, scalar tree sweep)
			bool                path_simd;            // Sweep clusters of one type in SIMD batches (keyword nosimd: one at a time)
			bool                path_rips;            // Build cluster lists by bitset intersection (keyword norips: the nested loops of build_mb_neighlists)
			bool                path_hash_ownership;  // A cluster is owned by its atom with the smallest hashed tag (keyword orient tag: smallest tag)
			bool                path_4b_reuse;        // 4-body term by hierarchical reuse across clusters (keyword nok4: the SIMD tree sweep)
			bool                path_4b_symmetry;     // Hierarchical reuse uses the k <-> l symmetry of the (i,j)-level table (keyword nok4sym: full table)
			bool                path_3b_reuse;        // 3-body term by pair-level reuse across triangles (keyword nok3: the SIMD tree sweep)
			bool                path_2b_simd;         // 2-body term in SIMD batches per pair type (keyword no2bsimd: one compute_2B call per pair)
			bool                path_warned_self_image; // The fall-back to build_mb_neighlists has been reported once

			// Pair registry (rebuilt with the neighbor lists) and per-step pair geometry
			std::vector<int>    path_pair_i;          // [pair idx] local index of the first atom of a registered pair (i < j)
			std::vector<int>    path_pair_j;          // [pair idx] local index of the second atom
			std::vector<double> path_pair_r;          // [pair idx] pair distance
			std::vector<double> path_pair_dr;         // [pair idx*CHDIM + dim] distance components, atom j minus atom i
			std::vector<int>    path_3mer_pair_idx;   // [3mer idx*3 + slot] 2*pair idx, plus 1 if the slot runs from j to i
			std::vector<int>    path_4mer_pair_idx;   // [4mer idx*6 + slot]
			std::vector<long long> path_registry_keys; // Open-addressing hash table of the registered pairs: pair key, -1 if empty
			std::vector<int>       path_registry_vals; // Pair index of the pair stored in the same table slot
			// Work arrays of the 3- and 4-body kernels
			std::vector<std::vector<int> > path_batches; // [cluster key] clusters waiting for a full SIMD batch
			std::vector<double> path_pair_deriv;      // [pair idx] dE/dr accumulated by the hierarchical 4-body kernel
			std::vector<int>    path_4b_atoms;        // [cluster*4 + a] atoms of the active clusters of one key, list order
			std::vector<int>    path_4b_pair_idxs;    // [cluster*6 + slot] their slot pair indices
			std::vector<int>    path_3b_keys;         // [triangle, evaluation order] cluster key
			std::vector<int>    path_3b_pairs;        // [triangle*3 + slot] pair indices of the slots ij, ik, jk
			// Tables and batch buffers of the 2-body SIMD kernel (one buffer per ChIMES pair type)
			std::vector<int>    path_2b_pair_type;    // [type idx i*natmtyps + type idx j] ChIMES pair type
			std::vector<double> path_2b_batch_min;    // [pair type] smallest distance evaluated in a batch (below: compute_2B, which handles the penalty)
			std::vector<double> path_2b_outer;        // [pair type] outer cutoff
			std::vector<int>    path_2b_batch_count;  // [pair type] pairs waiting for a full SIMD batch
			std::vector<int>    path_2b_batch_atoms;  // [(pair type*lanes + lane)*2 + a] their atoms
			std::vector<double> path_2b_batch_r;      // [pair type*lanes + lane] their distances
			std::vector<double> path_2b_batch_dr;     // [(pair type*lanes + lane)*CHDIM + dim] their distance components, atom j minus atom i

			// Benchmark instrumentation, printed at exit: phase timers (env CHIMES_TIMING=1) and the
			// memory held by the many-body data structures (env CHIMES_MEMORY=1)

			bool   path_timing;
			double path_time_neighlist;               // Seconds in the many-body neighbor list builds, this rank
			double path_time_registry;                // ... in the pair registry builds
			double path_time_cache;                   // ... filling the pair cache
			double path_time_2b;                      // ... in the 1- and 2-body loop
			double path_time_3b;                      // ... in the 3-body term
			double path_time_4b;                      // ... in the 4-body term
			void   report_path_instrumentation();     // The two reports, rank 0

			bool   build_path_neighlists();           // Cluster lists by bitset intersection; false if the box is too small (caller then uses build_mb_neighlists on every rank)
			void   build_path_pair_registry();        // Assigns pair indices to the pairs of the many-body neighbor lists
			void   build_path_3B_order();             // Cluster keys and slot pair indices of the triangles, grouped for the pair-level reuse
			void   compute_path_3B_reuse();           // 3-body forces, energy and virial by pair-level reuse
			void   compute_path_2B();                 // 1- and 2-body forces, energy and virial, 2-body pairs in SIMD batches
			void   compute_path(int nbody);           // 3- or 4-body forces, energy and virial from the pair cache
			void   path_apply_pair_deriv(double *stress); // Forces from path_pair_deriv, once per registered pair; adds the virial to stress[0..5]
			void   compute_path_4B_reuse();           // 4-body forces, energy and virial by hierarchical reuse
#endif
            bool     fingerprint;
			int IO_freq;
            ofstream badness_stream;			

			// 2-body vars for chimesFF access

			std::vector        <double>   dr;
		    std::vector        <double>   dr_3b;
		    std::vector        <double >  dr_4b;

			double                        dist;
			std::vector        <double>   dist_3b;				
			std::vector        <double>   dist_4b;	

			std::vector<double> force_2b;
		    std::vector<double> force_3b;
		    std::vector<double> force_4b;

			std::vector<int> typ_idxs_2b;
			std::vector<int> typ_idxs_3b;
			std::vector<int> typ_idxs_4b;	

			// Vars for neighlist construction

			std::vector <int> tmp_3mer;
			std::vector <int> tmp_4mer;	
			
			// Constructor/Deconstructor
			
			PairCHIMES(class LAMMPS *);
			
			virtual ~PairCHIMES();
			
			// Functions that have been written

			void   settings(int narg, char **arg);
			void   init_style();	
			void   coeff(int narg, char **arg);
			void   allocate();
			double init_one(int i, int j);	
			void   compute(int eflag, int vflag);
			void   build_mb_neighlists();
#ifdef TABULATION
			bool   eval_4B_tab(std::vector<double> & stensor, chimes4BTmp & tmp, double & energy);
#endif
#ifdef CHIMES_SUBGRAPH_REUSE
			void   compute_4B_sgr(std::vector<double> & stensor, chimes4BTmp & tmp);
#endif
		    inline double get_dist(int i, int j, double* dr);
		    inline double get_dist(int i, int j);
			void   set_chimes_type();

			// Functions I haven't worked on 
						
			void write_restart();		
			void read_restart();				
			void write_restart_settings();	
			void read_restart_settings();
			void single();	

		};
}	


	
#endif
#endif
