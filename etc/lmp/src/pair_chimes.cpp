/* ----------------------------------------------------------------------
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


#include "math.h"
#include "stdio.h"
#include "stdlib.h"
#include "string.h"
#include "mpi.h"
#include "atom.h"
#include "force.h"
#include "comm.h"
#include "neighbor.h"
#include "neigh_list.h"
#include "neigh_request.h"
#include "my_page.h"
#include "math_const.h"
#include "math_special.h"
#include "memory.h"
#include "error.h"
#include "pair_chimes.h"
#include "group.h"
#include "update.h" // Needed for mb neighlist updates and info printing for fitting
#include "output.h" // Needed for infor printing for fitting -- dump 1 must be the "main" dump file used for fitting
#include  "utils.h" // Needed for infor printing for fitting
#include <vector>
#include <iostream>
#include <sstream>
#include <string>
#include <fstream>
#ifdef CHIMES_PATH
#include <algorithm>
#include <utility>
#endif

using namespace LAMMPS_NS;

// ==== CHIMES_PROFILE BLOCK BEGIN ====
/* ----------------------------------------------------------------------
   Optional profiling

     -DCHIMES_PROFILE            coarse: one timer read per stage.
                                 Gives clean 2B / 3B / 4B totals, cluster
                                 counts and cost per cluster.
     -DCHIMES_PROFILE_FINE       fine (implies CHIMES_PROFILE): additionally
                                 splits each body order into its stages
                                 (distances, reuse prepare, eval variant,
                                 force+tally) with per-cluster timer reads.
                                 Cheap clusters get inflated; the tmr%
                                 column shows by how much.
     -DCHIMES_PROFILE_EVERY=N    report interval in timesteps (default 100).

   Exclusive "lap" timing: one stopwatch runs from the first line of
   compute() to its last line. Each lap charges the time since the previous
   lap to one section and restarts the watch, so sections never overlap,
   never leave gaps, and add up to 100% of compute(). Loop control, skipped
   neighbors and scratch zeroing are charged to the stage whose loop they
   belong to.

   In coarse mode each body order is one lap per loop (the 1-body energy is
   computed in the 2-body loop and is charged to it).

   The report is organized by body order. Each block shows:
     items/rank  clusters per rank: atoms, pairs, triplets in the list,
                 triplets evaluated for 3B, quadruplets evaluated for 4B.
     us/item     block time per cluster (all ranks summed / all clusters).
     nzE%        share of evaluated clusters that returned nonzero energy.
     ms/call     block time per compute() call (per rank).
     tmr%        estimated share of the block that is timer reads.
   With -DCHIMES_SUBGRAPH_REUSE a "4-body detail" line adds triplet-group
   (shared triplet) and reuse statistics.  Rows and blocks a build never
   visits are not printed.
------------------------------------------------------------------------- */

#ifdef CHIMES_PROFILE_FINE
#ifndef CHIMES_PROFILE
#define CHIMES_PROFILE
#endif
#endif

#ifdef CHIMES_PROFILE

#ifndef CHIMES_PROFILE_EVERY
#define CHIMES_PROFILE_EVERY 100
#endif

enum ChimesProfGroup
{
    PG_1B = 0,
    PG_2B,
    PG_3B,
    PG_4B,
    PG_NEIGH,      // many-body cluster list build
    PG_OVERHEAD,   // setup, io, virial, exit
    PG_N
};

static const char *chimes_prof_group_name[PG_N] =
{
    "1-body",
    "2-body",
    "3-body",
    "4-body",
    "many-body list build",
    "overhead"
};

static const char *chimes_prof_group_item[PG_N] =
{
    "atoms",
    "pairs",
    "triplets",
    "quads",
    "rebuilds",
    ""
};

enum ChimesProfID
{
    PROF_SETUP = 0,          // ev_setup, locals, scratch allocation
    PROF_MB_BUILD,           // many-body cluster list build (+ its log output)

    PROF_1B,

    PROF_2B_DIST,            // neighbor loop control + distance
    PROF_2B_EVAL,
    PROF_2B_FORCE_TALLY,     // also receives loop exit (and the whole loop in coarse mode)

    PROF_IO,                 // fingerprint / badness file output

    PROF_3B_DIST,            // 3B loop control + distances
    PROF_3B_EVAL,
    PROF_3B_FORCE_TALLY,

    PROF_4B_DIST,            // 4B loop control + distances (subgraph reuse: triplet distances once per group)
    PROF_4B_PREPARE,         // subgraph reuse: B_ijk preparation, once per triplet and type of l
    PROF_4B_EVAL,
    PROF_4B_FORCE_TALLY,

    PROF_FDOTR,
    PROF_OTHER,              // function exit: scratch destructors, etc.

    PROF_N
};

static const char *chimes_prof_name[PROF_N] =
{
    "setup",
    "build",

    "energy",

    "distance+loop",
    "eval",
    "force+tally",

    "io (fingerprint/badness)",

    "distance+loop",
    "eval",
    "force+tally",

    "distance+loop",
    "prepare_reuse",
    "eval",
    "force+tally",

    "virial_fdotr",
    "exit/destructors"
};

static const int chimes_prof_group[PROF_N] =
{
    PG_OVERHEAD, PG_NEIGH,
    PG_1B,
    PG_2B, PG_2B, PG_2B,
    PG_OVERHEAD,
    PG_3B, PG_3B, PG_3B,
    PG_4B, PG_4B, PG_4B, PG_4B,
    PG_OVERHEAD, PG_OVERHEAD
};

// 1 = evaluation kernel (the actual ChIMES energy/force math), 0 = bookkeeping
static const int chimes_prof_kernel[PROF_N] =
{
    0, 0,
    1,
    0, 1, 0,
    0,
    0, 1, 0,
    0, 0, 1, 0,
    0, 0
};

// Extra event counters (always on in either mode; one add each)
enum ChimesProfExtra
{
    EX_4B_SEEDS = 0,         // subgraph reuse: triplet groups (quadruplets sharing a triplet)
    EX_4B_PREP,              // prepare_4B_triplet_reuse calls
    EX_4B_REUSE,             // quads evaluated through the reuse path
    EX_N
};

static_assert(sizeof(chimes_prof_name)   / sizeof(chimes_prof_name[0])   == PROF_N, "chimes_prof_name size");
static_assert(sizeof(chimes_prof_group)  / sizeof(chimes_prof_group[0])  == PROF_N, "chimes_prof_group size");
static_assert(sizeof(chimes_prof_kernel) / sizeof(chimes_prof_kernel[0]) == PROF_N, "chimes_prof_kernel size");

struct ChimesProfData
{
    double t[PROF_N];       // seconds charged to each section
    double n[PROF_N];       // counted (per-item / per-event) laps
    double laps[PROF_N];    // all timer reads charged to the section (for overhead estimate)
    double items[PG_N];     // clusters handed to the evaluator, per body order
    double active[PG_N];    // ... of which returned a nonzero energy
    double extra[EX_N];

    double wall;            // independently measured compute() wall time
    double ncalls;          // compute() calls since the last report
    double last;            // stopwatch
    double start;

    ChimesProfData()
    {
        reset();
        last = start = 0.0;
    }

    void reset()
    {
        for (int i = 0; i < PROF_N; i++)
        {
            t[i]    = 0.0;
            n[i]    = 0.0;
            laps[i] = 0.0;
        }
        for (int g = 0; g < PG_N; g++)
        {
            items[g]  = 0.0;
            active[g] = 0.0;
        }
        for (int e = 0; e < EX_N; e++)
            extra[e] = 0.0;
        wall   = 0.0;
        ncalls = 0.0;
    }

    inline void begin()
    {
        start = last = MPI_Wtime();
    }

    inline void lap(int id, bool counted)
    {
        const double now = MPI_Wtime();
        t[id]    += now - last;
        laps[id] += 1.0;
        if (counted)
            n[id] += 1.0;
        last = now;
    }

    inline void end(int id)
    {
        lap(id, false);
        wall   += last - start;
        ncalls += 1.0;
    }
};

static ChimesProfData chimes_prof;

#define CHIMES_PROF_BEGIN()          chimes_prof.begin()
#define CHIMES_PROF_LAP(id)          chimes_prof.lap((id), true)    // one event of section id ended
#define CHIMES_PROF_BLOCK_END(id)    chimes_prof.lap((id), false)   // close a loop: charge remainder to id
#define CHIMES_PROF_END(id)          chimes_prof.end(id)
#define CHIMES_PROF_COUNT(g)         (chimes_prof.items[(g)] += 1.0)
#define CHIMES_PROF_ACTIVE(g, e)     do { if ((e) != 0.0) chimes_prof.active[(g)] += 1.0; } while (0)
#define CHIMES_PROF_EXTRA(x)         (chimes_prof.extra[(x)] += 1.0)

#ifdef CHIMES_PROFILE_FINE
#define CHIMES_PROF_FINE_LAP(id)     chimes_prof.lap((id), true)
#else
#define CHIMES_PROF_FINE_LAP(id)     do { } while (0)
#endif

static void chimes_profile_report(MPI_Comm world, int me, long long timestep)
{
    int nprocs = 1;
    MPI_Comm_size(world, &nprocs);
    const double P = (double) nprocs;

    // Cost of one timer read on this rank (used for the overhead estimate)
    double tick_cost;
    {
        const int NT = 20000;
        double t0 = MPI_Wtime(), dummy = 0.0;
        for (int it = 0; it < NT; it++)
            dummy += MPI_Wtime();
        tick_cost = (MPI_Wtime() - t0) / NT;
        if (dummy < 0.0) tick_cost = 0.0;   // keep the loop from being optimized away
    }

    // Pack everything into one buffer so a single SUM and a single MAX reduce do the job.
    // Group times are summed per rank BEFORE reducing, so the group max_rank is the
    // slowest rank for that whole body order, not a sum of per-section maxima.
    enum
    {
        O_T     = 0,
        O_N     = O_T    + PROF_N,
        O_LAPS  = O_N    + PROF_N,
        O_GT    = O_LAPS + PROF_N,
        O_ITEM  = O_GT   + PG_N,
        O_ACT   = O_ITEM + PG_N,
        O_EX    = O_ACT  + PG_N,
        O_WALL  = O_EX   + EX_N,
        O_CALLS = O_WALL + 1,
        NBUF    = O_CALLS + 1
    };

    std::vector<double> loc(NBUF, 0.0), sum(NBUF, 0.0), mx(NBUF, 0.0);

    for (int i = 0; i < PROF_N; i++)
    {
        loc[O_T    + i] = chimes_prof.t[i];
        loc[O_N    + i] = chimes_prof.n[i];
        loc[O_LAPS + i] = chimes_prof.laps[i];
        loc[O_GT   + chimes_prof_group[i]] += chimes_prof.t[i];
    }
    for (int g = 0; g < PG_N; g++)
    {
        loc[O_ITEM + g] = chimes_prof.items[g];
        loc[O_ACT  + g] = chimes_prof.active[g];
    }
    for (int e = 0; e < EX_N; e++)
        loc[O_EX + e] = chimes_prof.extra[e];
    loc[O_WALL]  = chimes_prof.wall;
    loc[O_CALLS] = chimes_prof.ncalls;

    MPI_Reduce(loc.data(), sum.data(), NBUF, MPI_DOUBLE, MPI_SUM, 0, world);
    MPI_Reduce(loc.data(), mx.data(),  NBUF, MPI_DOUBLE, MPI_MAX, 0, world);

    if (me == 0)
    {
        double avg_sum = 0.0;
        for (int i = 0; i < PROF_N; i++)
            avg_sum += sum[O_T + i] / P;

        const double denom  = (avg_sum > 0.0) ? avg_sum : 1.0;
        const double ncalls = (sum[O_CALLS] > 0.0) ? sum[O_CALLS] / P : 1.0;

        double g_avg[PG_N], g_ker[PG_N], g_ovh[PG_N], g_laps[PG_N];
        int    g_rows[PG_N];
        for (int g = 0; g < PG_N; g++)
        {
            g_avg[g]  = sum[O_GT + g] / P;
            g_ker[g]  = 0.0;
            g_ovh[g]  = 0.0;
            g_laps[g] = 0.0;
            g_rows[g] = 0;
        }
        double ovh_total = 0.0;
        for (int i = 0; i < PROF_N; i++)
        {
            const int g = chimes_prof_group[i];
            const double ovh = (sum[O_LAPS + i] / P) * tick_cost;
            if (chimes_prof_kernel[i])
                g_ker[g] += sum[O_T + i] / P;
            g_ovh[g]  += ovh;
            g_laps[g] += sum[O_LAPS + i];
            ovh_total += ovh;
            if (sum[O_LAPS + i] > 0.0)
                g_rows[g]++;
        }

        const std::string rule(118, '-');
        const std::string dbl (118, '=');

#ifdef CHIMES_PROFILE_FINE
        const char *mode = "fine (per-cluster split)";
#else
        const char *mode = "coarse (per-block)";
#endif

        printf("\n%s\n", dbl.c_str());
        printf("CHIMES_PROFILE step %lld | PairCHIMES::compute() | %.0f call(s) since last report | %d rank(s) | %s\n", timestep, ncalls, nprocs, mode);
        printf("Exclusive timing: rows never overlap and sum to 100%% of compute(). %%comp uses rank-averaged time;" " imbal = max_rank/avg_rank.\n");
        printf("Indented rows split a block (items = timed calls); rows marked * are evaluation kernels, the rest bookkeeping.\n");
        printf("%s\n", rule.c_str());
        printf("%-34s%12s%12s%9s%7s%13s%11s%8s%10s%7s\n", "block", "avg_rank(s)", "max_rank(s)", "%comp", "imbal", "items/rank", "us/item", "nzE%", "ms/call", "tmr%");
        printf("%s\n", rule.c_str());

        const int order[PG_N] = { PG_1B, PG_2B, PG_3B, PG_4B, PG_NEIGH, PG_OVERHEAD };

        for (int oi = 0; oi < PG_N; oi++)
        {
            const int g = order[oi];

            if (g == PG_NEIGH)
                printf("%s\n", rule.c_str());

            const double avg   = g_avg[g];
            const double mxg   = mx[O_GT + g];
            const double items = sum[O_ITEM + g];
            const double act   = sum[O_ACT + g];

            // Blocks this build never visits are not printed
            if (g_laps[g] <= 0.0 && items <= 0.0)
                continue;

            char label[64];
            if (chimes_prof_group_item[g][0] != '\0')
                snprintf(label, sizeof(label), "%s [%s]", chimes_prof_group_name[g], chimes_prof_group_item[g]);
            else
                snprintf(label, sizeof(label), "%s", chimes_prof_group_name[g]);

            printf("%-34s%12.4e%12.4e%8.2f%%%7.2f", label, avg, mxg, 100.0 * avg / denom, (avg > 0.0) ? mxg / avg : 0.0);

            if (items > 0.0)
                printf("%13.5g%11.4g", items / P, 1.0e6 * sum[O_GT + g] / items);
            else
                printf("%13s%11s", "-", "-");

            if ((g == PG_2B || g == PG_3B || g == PG_4B) && items > 0.0)
                printf("%7.1f%%", 100.0 * act / items);
            else
                printf("%8s", "-");

            printf("%10.4f%6.1f%%\n", 1.0e3 * avg / ncalls, (avg > 0.0) ? 100.0 * g_ovh[g] / avg : 0.0);

            // Sub-rows only when the block was actually split (fine mode, or several stages)
            if (g_rows[g] < 2)
                continue;

            for (int i = 0; i < PROF_N; i++)
            {
                if (chimes_prof_group[i] != g || sum[O_LAPS + i] <= 0.0)
                    continue;

                const double a    = sum[O_T + i] / P;
                const double ovh  = (sum[O_LAPS + i] / P) * tick_cost;
                const double nsum = sum[O_N + i];

                char sublabel[64];
                snprintf(sublabel, sizeof(sublabel), "  %c %s", chimes_prof_kernel[i] ? '*' : ' ', chimes_prof_name[i]);

                printf("%-34s%12.4e%12.4e%8.2f%%%7.2f", sublabel, a, mx[O_T + i], 100.0 * a / denom, (a > 0.0) ? mx[O_T + i] / a : 0.0);

                if (nsum > 0.0)
                    printf("%13.5g%11.4g", nsum / P, 1.0e6 * sum[O_T + i] / nsum);
                else
                    printf("%13s%11s", "-", "-");

                printf("%8s%10.4f%6.1f%%\n", "", 1.0e3 * a / ncalls, (a > 0.0) ? 100.0 * ovh / a : 0.0);
            }
        }

        printf("%s\n", rule.c_str());
        printf("%-34s%12.4e%12s%8.2f%%\n", "SUM of rows", avg_sum, "", 100.0 * avg_sum / denom);
        printf("%-34s%12.4e%12.4e%8s%7.2f\n", "compute() wall", sum[O_WALL] / P, mx[O_WALL], "", (sum[O_WALL] > 0.0) ? mx[O_WALL] / (sum[O_WALL] / P) : 0.0);
        printf("%-34s%12.4e\n", "unaccounted", sum[O_WALL] / P - avg_sum);
        printf("%s\n", rule.c_str());

        // Headline: how the n-body cost splits
        const double b  = g_avg[PG_2B] + g_avg[PG_3B] + g_avg[PG_4B];
        const double bd = (b > 0.0) ? b : 1.0;
        printf("Body-order split of n-body time (%.4e s/rank, %.2f%% of compute):  2B %5.1f%% | 3B %5.1f%% | 4B %5.1f%%", b, 100.0 * b / denom, 100.0 * g_avg[PG_2B] / bd, 100.0 * g_avg[PG_3B] / bd, 100.0 * g_avg[PG_4B] / bd);
        printf("\n");
#ifdef CHIMES_PROFILE_FINE
        const double bk  = g_ker[PG_2B] + g_ker[PG_3B] + g_ker[PG_4B];
        const double bkd = (bk > 0.0) ? bk : 1.0;
        printf("  eval kernels only        (%.4e s/rank, %.2f%% of compute):  2B %5.1f%% | 3B %5.1f%% | 4B %5.1f%%\n", bk, 100.0 * bk / denom, 100.0 * g_ker[PG_2B] / bkd, 100.0 * g_ker[PG_3B] / bkd, 100.0 * g_ker[PG_4B] / bkd);
#else
        printf("  (build with -DCHIMES_PROFILE_FINE to split each body order into its stages)\n");
#endif

        const double seeds = sum[O_EX + EX_4B_SEEDS];
        if (seeds > 0.0)
        {
            const double quads = sum[O_ITEM + PG_4B];
            printf("4-body detail: %.5g triplet groups/rank | %.2f quads/group | %.3f prepares/group | %.1f%% of quads via reuse\n", seeds / P, quads / seeds, sum[O_EX + EX_4B_PREP] / seeds, (quads > 0.0) ? 100.0 * sum[O_EX + EX_4B_REUSE] / quads : 0.0);
        }

        if (g_laps[PG_NEIGH] > 0.0)
            printf("Many-body list build: %.2f%% of compute over %.0f rebuild(s)/rank.\n", 100.0 * g_avg[PG_NEIGH] / denom, sum[O_ITEM + PG_NEIGH] / P);
        printf("Est. timer overhead: %.4e s/rank (%.2f%% of compute), %.1f ns per timer read; included in the rows above.\n", ovh_total, 100.0 * ovh_total / denom, 1.0e9 * tick_cost);
        printf("%s\n\n", dbl.c_str());
        fflush(stdout);
    }

    chimes_prof.reset();
}

#else

#define CHIMES_PROF_BEGIN()          do { } while (0)
#define CHIMES_PROF_LAP(id)          do { } while (0)
#define CHIMES_PROF_BLOCK_END(id)    do { } while (0)
#define CHIMES_PROF_END(id)          do { } while (0)
#define CHIMES_PROF_COUNT(g)         do { } while (0)
#define CHIMES_PROF_ACTIVE(g, e)     do { } while (0)
#define CHIMES_PROF_EXTRA(x)         do { } while (0)
#define CHIMES_PROF_FINE_LAP(id)     do { } while (0)

#endif
// ==== CHIMES_PROFILE BLOCK END ====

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


PairCHIMES::PairCHIMES(LAMMPS *lmp) : Pair(lmp)
{
	restartinfo = 0;

	int me = comm->me;
	MPI_Comm_rank(world,&me);
	
	chimes_calculator.init(me);  
    for_fitting = false;
#ifdef CHIMES_PATH
    // Defaults of the pathchimes evaluation. use_path is set by the keyword "pathchimes" in settings();
    // every kernel is on by default and can be switched off by its keyword (see settings()).
    // The timers accumulate wall time per phase and are printed by the destructor if the
    // environment variable CHIMES_TIMING is set to a positive number.
    use_path  = false;
    path_cache = true;
    path_simd = true;
    path_rips = true;
    path_hash_ownership = true;
    path_4b_reuse = true;
    path_2b_simd = true;
    path_3b_reuse = true;
    path_4b_symmetry = true;
    path_warned_self_image = false;
    path_timing = getenv("CHIMES_TIMING") && (atoi(getenv("CHIMES_TIMING")) > 0);
    path_time_neighlist = path_time_registry = path_time_cache = 0.0;
    path_time_2b = path_time_3b = path_time_4b = 0.0;
#endif
#ifdef FINGERPRINT
    fingerprint = false;
#endif
	
	// 2, 3, and 4-body vars for chimesFF access

	dr     .resize(CHDIM);
	dr_3b  .resize(3*CHDIM); 
	dr_4b  .resize(6*CHDIM);
	
	dist_3b.resize(3);			       
	dist_4b.resize(6);			       

	// CHDIM is the number of spatial dimensions (usually 3).
	force_2b.resize(2*CHDIM);
	force_3b.resize(3*CHDIM) ;
	force_4b.resize(4*CHDIM) ;
	
	typ_idxs_2b.resize(2);
	typ_idxs_3b.resize(3);
	typ_idxs_4b.resize(4);
	
	// Vars for neighlist construction
	
	tmp_3mer.resize(3);
	tmp_4mer.resize(4);   
	
	if (chimes_calculator.rank == 0)
	{ 
		std::cout << std::endl;
		std::cout << "************************* WARNING (pair_style chimesFF) ************************" << std::endl;
		std::cout << "Assuming n-body interactions have longer cutoffs than all (n+1)-body interactions" << std::endl;
		std::cout << "************************* WARNING (pair_style chimesFF) ************************" << std::endl;
		std::cout << std::endl;
	}
		
}

PairCHIMES::~PairCHIMES()
{
#ifdef CHIMES_PATH
	// Prints only if CHIMES_TIMING or CHIMES_MEMORY is set; done here so that it covers the whole run
	report_path_instrumentation();
#endif
	if (allocated) 
	{   	    
	    memory->destroy(setflag);
	    memory->destroy(cutsq);
	}
    
    if (badness_stream.is_open())
        badness_stream.close();
}	

void PairCHIMES::settings(int narg, char **arg)
{
#ifdef CHIMES_PATH
	// The keyword pathchimes, anywhere in the argument list, selects the PathChIMES evaluation.
	// For testing, nosimd evaluates clusters one at a time instead of in SIMD batches, norips
	// builds the cluster lists with the nested loops of build_mb_neighlists, orient tag assigns
	// each cluster to its lowest-tag atom (the default rule) instead of to its atom with the lowest
	// hashed tag, nok4 evaluates the 4-body term by the SIMD tree sweep instead of by
	// hierarchical reuse across clusters, and no2bsimd evaluates the 2-body term one pair at a
	// time with compute_2B instead of in SIMD batches, and nok4sym makes the hierarchical 4-body
	// kernel contract the full (i,j)-level table instead of half of it, and nok3 evaluates the
	// 3-body term by the SIMD tree sweep instead of by pair-level reuse across triangles. nok is
	// short for "nok3 nok4": it switches the reuse between clusters off for both many-body terms
	// and leaves everything else (SIMD batches including the 2-body term, bitset cluster lists,
	// pair registry, hashed ownership) on. nocache switches the pair cache off: the stock loops
	// over the cluster lists run, with the distances and the polynomials computed per cluster as
	// in compute_3B/compute_4B, and only the sum over the coefficients is done by a scalar tree
	// sweep. The SIMD batches of the tree sweep and the reuse kernels read the pair cache, so
	// nocache implies "nosimd nok". The bitset cluster lists, the ownership rule and the 2-body
	// SIMD batches do not use the cache and stay as selected. csfonly is short for
	// "nocache norips no2bsimd orient tag": the stock code with the tree sweep as the only change,
	// for timing the tree sweep alone against the stock evaluation.
	// The remaining arguments are handled as before.
	//
	// The pathchimes keywords are removed from the argument list here and the remaining arguments
	// are passed to the unchanged parsing code below through narg and arg.

	std::vector<char *> other_args;

	for (int a = 0; a < narg; a++)
	{
		if (utils::strmatch(arg[a], "^pathchimes$"))
			use_path = true;
		else if (utils::strmatch(arg[a], "^nosimd$"))
			path_simd = false;
		else if (utils::strmatch(arg[a], "^norips$"))
			path_rips = false;
		else if (utils::strmatch(arg[a], "^nocache$"))
			path_cache = false;
		else if (utils::strmatch(arg[a], "^csfonly$"))	// csfonly = nocache norips no2bsimd orient tag
		{
			path_cache = false;
			path_rips = false;
			path_2b_simd = false;
			path_hash_ownership = false;
		}
		else if (utils::strmatch(arg[a], "^nok$"))	// nok = nok3 nok4: both many-body terms by the tree sweep
		{
			path_3b_reuse = false;
			path_4b_reuse = false;
		}
		else if (utils::strmatch(arg[a], "^nok4$"))
			path_4b_reuse = false;
		else if (utils::strmatch(arg[a], "^no2bsimd$"))
			path_2b_simd = false;
		else if (utils::strmatch(arg[a], "^nok3$"))
			path_3b_reuse = false;
		else if (utils::strmatch(arg[a], "^nok4sym$"))
			path_4b_symmetry = false;
		else if (utils::strmatch(arg[a], "^orient$"))
		{
			if (a + 1 >= narg)
				error -> all(FLERR,"Illegal pair_style chimesFF command: orient expects tag or hash");

			std::string rule = arg[++a];

			if (rule == "tag")
				path_hash_ownership = false;
			else if (rule == "hash")
				path_hash_ownership = true;
			else
				error -> all(FLERR,"Illegal pair_style chimesFF command: orient expects tag or hash");
		}
		else
			other_args.push_back(arg[a]);
	}

	narg = other_args.size();
	arg  = other_args.data();
#else
	// Built without -DCHIMES_PATH: stop with a clear message instead of an unknown-argument error
	for (int a = 0; a < narg; a++)
		if (utils::strmatch(arg[a], "^pathchimes$"))
			error -> all(FLERR,"pair_style chimesFF pathchimes requires LAMMPS to be installed with ./install.sh PATHCHIMES");
#endif

	if (narg > 3) 
		error -> all(FLERR,"Illegal pair_style command. Expects no more than three arguments (string: fitting or fingerprint and iofreq)");
        
    if (narg == 1) 
    {  
        if (utils::strmatch(arg[0],"fitting"))
        {
            for_fitting   = true;
            stringstream ss;
            ss << chimes_calculator.rank;
            badness_stream.open("rank-" + ss.str() + ".badness.log");    
        }
    }
	#ifdef FINGERPRINT
    if (narg == 2) 
    {  
        if (utils::strmatch(arg[0],"fingerprint"))
        {
			
            fingerprint   = true;
			IO_freq = std::stoi(arg[1]);;  
        }
    }
	
    if (narg == 3) 
    {  
        if (utils::strmatch(arg[0],"fingerprint"))
        {
			
            fingerprint   = true;
			IO_freq = std::stoi(arg[1]);;  
        }
        if (utils::strmatch(arg[1],"fingerprint"))
        {
			
            fingerprint   = true;
			IO_freq = std::stoi(arg[2]);;  
        }
        if (utils::strmatch(arg[0],"fitting") || utils::strmatch(arg[1],"fitting") || utils::strmatch(arg[2],"fitting"))
        {
            for_fitting   = true;
            stringstream ss;
            ss << chimes_calculator.rank;
            badness_stream.open("rank-" + ss.str() + ".badness.log");  
        }
    }
	#endif

	return;	
}

void PairCHIMES::coeff(int narg, char **arg)
{
	// Expect: pair_coeff * * <parameter file name>

	if (narg != 3) 
		error -> all(FLERR,"Illegal pair_style command. Expects \"pair_coeff * * <parameter file name>\" ");
	
	chimesFF_paramfile = arg[2]; 
	
	chimes_calculator.read_parameters(chimesFF_paramfile);

	set_chimes_type();
    
    //chimes_calculator.set_atomtypes(chimes_type);
    chimes_calculator.build_pair_int_trip_map() ; 
    chimes_calculator.build_pair_int_quad_map() ;

	// Set special LAMMPS flags/cutoffs
	
	if (!allocated)
		allocate();
		
	vector<vector<double> > cutoff_2b;
	chimes_calculator.get_cutoff_2B(cutoff_2b);

	for(int i=1; i<=atom->ntypes; i++)
	{
		for(int j=i; j<=atom->ntypes; j++)
		{
			setflag[i][j] = 1;
			setflag[j][i] = 1;

			if (chimes_type[i-1] < 0 || chimes_type[j-1] < 0)
			{
				cutsq[i][j] = 0.0;
				if (i!=j)
					cutsq[j][i] = 0.0;
				continue;
			}
			
			cutsq[i][j]  = cutoff_2b[ chimes_calculator.get_atom_pair_index( chimes_type[i-1]*chimes_calculator.natmtyps + chimes_type[j-1] ) ][1];
			cutsq[i][j] *= cutsq[i][j];
			
			if (i!=j)
			{
				cutsq[j][i]  = cutoff_2b[ chimes_calculator.get_atom_pair_index( chimes_type[j-1]*chimes_calculator.natmtyps + chimes_type[i-1]) ][1];
				cutsq[j][i] *= cutsq[j][i];
			}			
		}
	}

	maxcut_3b = chimes_calculator.max_cutoff_3B();
	// if (maxcut_3b==0.0 && fingerprint){
	// 	double max_val = 20;
	// 	for (const auto& row : cutoff_2b) {
	// 		for (double val : row) {
	// 			if (val > max_val) {
	// 				max_val = val;
	// 			}
	// 		}
	// 	}
	// 	maxcut_3b=max_val;
	// }
	maxcut_4b = chimes_calculator.max_cutoff_4B();
	// if (maxcut_4b==0.0 && fingerprint){maxcut_4b=maxcut_3b;}

#ifdef CHIMES_PATH
	// pathchimes evaluates the analytic 3- and 4-body polynomials. It therefore does not apply when the
	// parameter file replaces one of those terms by a table or a tensor decomposition (3-body tables;
	// 4-body CPD, direct or tabulated; 4-body SVD 4|2 or 3|3): those evaluators are approximations of
	// the polynomial with their own data, and running pathchimes instead would silently change the model
	// the user asked for. It also does not apply to fingerprint runs, which need the per-cluster
	// distances. In each case the keyword is ignored with a message and the default path is used.
#ifdef TABULATION
	if (use_path && chimes_calculator.tabulate_3B)
	{
		if (comm->me == 0)
			std::cout << "chimesFF: pathchimes ignored for tabulated 3-body parameters" << std::endl;
		use_path = false;
	}
	if (use_path && (chimes_calculator.tabulate_4B_cp_direct || chimes_calculator.tabulate_4B_cp
	                || chimes_calculator.tabulate_4B_svd4x2    || chimes_calculator.tabulate_4B_svd3x3))
	{
		if (comm->me == 0)
			std::cout << "chimesFF: pathchimes ignored for a tabulated or decomposed (CPD/SVD) 4-body term" << std::endl;
		use_path = false;
	}
#endif
#ifdef FINGERPRINT
	if (use_path && fingerprint)
	{
		if (comm->me == 0)
			std::cout << "chimesFF: pathchimes ignored when fingerprinting" << std::endl;
		use_path = false;
	}
#endif
	if (use_path)
	{
		// Coefficient trees, cutoff variants and 2-body tables. A non-empty return value means
		// the parameter file cannot be evaluated by pathchimes at all, which is an error.

		std::string why = chimes_calculator.path_init();

		if (!why.empty())
			error -> all(FLERR, "pair_style chimesFF pathchimes: " + why);

		// Without the pair cache (keyword nocache) the clusters are evaluated one at a time by the
		// scalar tree sweep; the SIMD batches and the reuse kernels need the cache

		if (!path_cache)
		{
			path_simd     = false;
			path_3b_reuse = false;
			path_4b_reuse = false;
		}

		// The reuse kernels are optional refinements. If one cannot be set up for this parameter
		// file (reason returned as text), that term is evaluated by the tree sweep instead and
		// the run continues.

		if (path_4b_reuse && (chimes_calculator.poly_orders[2] > 0))
		{
			std::string why_4b = chimes_calculator.path_init_4B_reuse(path_4b_symmetry);

			if (!why_4b.empty())
			{
				if (comm->me == 0)
					std::cout << "chimesFF: pathchimes 4-body term by the tree sweep (" << why_4b << ")" << std::endl;
				path_4b_reuse = false;
			}
		}
		else
			path_4b_reuse = false;

		if (path_3b_reuse && (chimes_calculator.poly_orders[1] > 0))
		{
			std::string why_3b = chimes_calculator.path_init_3B_reuse();

			if (!why_3b.empty())
			{
				if (comm->me == 0)
					std::cout << "chimesFF: pathchimes 3-body term by the tree sweep (" << why_3b << ")" << std::endl;
				path_3b_reuse = false;
			}
		}
		else
			path_3b_reuse = false;

#ifdef TABULATION
		// A tabulated 2-body term is evaluated by compute_2B from its table, not from the polynomial
		if (chimes_calculator.tabulate_2B)
			path_2b_simd = false;
#endif
		if (path_2b_simd)
		{
			// Pair type of every pair of atom types and the distance range of each pair type that is batched

			const int natmtyps = chimes_calculator.natmtyps;
			const int lanes    = chimesFF::path_lanes;
			int       npairtyps = 0;

			path_2b_pair_type.resize(natmtyps*natmtyps);

			for (int a = 0; a < natmtyps*natmtyps; a++)
			{
				path_2b_pair_type[a] = chimes_calculator.path_pair_type(a/natmtyps, a%natmtyps);
				npairtyps = std::max(npairtyps, path_2b_pair_type[a] + 1);
			}

			path_2b_batch_min.resize(npairtyps);
			path_2b_outer    .resize(npairtyps);

			for (int p = 0; p < npairtyps; p++)
				chimes_calculator.path_2B_range(p, path_2b_batch_min[p], path_2b_outer[p]);

			// One batch buffer per pair type, each with room for "lanes" pairs: atom indices,
			// distance and distance vector of each waiting pair

			path_2b_batch_count.assign(npairtyps, 0);
			path_2b_batch_atoms.resize(npairtyps*lanes*2);
			path_2b_batch_r    .resize(npairtyps*lanes);
			path_2b_batch_dr   .resize(npairtyps*lanes*CHDIM);
		}

		// One line that states which kernels are active; the test scripts read it

		if (comm->me == 0)
			std::cout << "chimesFF: pathchimes evaluation enabled; pair cache " << (path_cache ? "on" : "off")
			          << ", SIMD batches " << (path_simd ? "on" : "off")
			          << ", bitset cluster lists " << (path_rips ? "on" : "off")
			          << ", cluster ownership by " << (path_hash_ownership ? "hashed tag" : "tag")
			          << ", 4-body by " << (path_4b_reuse ? (path_4b_symmetry ? "hierarchical reuse with pair-level symmetry" : "hierarchical reuse") : "tree sweep")
			          << ", 3-body by " << (path_3b_reuse ? "pair-level reuse" : "tree sweep")
			          << ", 2-body " << (path_2b_simd ? "in SIMD batches" : "pair by pair") << std::endl;
	}
#endif
}
void writeClusterDataComp(const string& filename, const vector<vector<double>>& data) 
{
    ofstream ofs(filename);
    if (!ofs) {
        cerr << "Error: Could not open file " << filename << endl;
        return;
    }
    
    ostringstream buffer;
    
    for (const auto& row : data) {
        for (size_t j = 0; j < row.size(); j++) {
            buffer << row[j];
            if (j < row.size() - 1) buffer << " ";  // Add space between elements
        }
        buffer << "\n";
    }

    ofs << buffer.str(); // Single large write operation
    ofs.close();
}

void PairCHIMES::allocate()
{
	allocated = 1;
	
	memory->create(setflag,atom->ntypes+1,atom->ntypes+1,"pair:setflag");
	
	for(int i=1; i<=atom->ntypes; i++)
		for(int j=i; j<=atom->ntypes; j++)
			setflag[i][j] = 0;

	memory->create(cutsq,atom->ntypes+1,atom->ntypes+1,"pair:cutsq");
}	

void PairCHIMES::init_style()
{
	if (atom -> tag_enable == 0)
		error -> all(FLERR,"Pair style ChIMES requires atom IDs");
	
	if (force->newton_pair == 0)
		error->all(FLERR,"Pair style ChIMES requires newton pair on");	
	
	// Set up neighbor lists... borrowing this from pair_airebo:
	// need a full neighbor list, including neighbors of ghosts

	// int irequest = neighbor->request(this,instance_me);
	// neighbor->requests[irequest]->half = 0;
	// neighbor->requests[irequest]->full = 1;
	// neighbor->requests[irequest]->ghost = 1;

    neighbor->add_request(this, NeighConst::REQ_FULL | NeighConst::REQ_GHOST);
}

double PairCHIMES::init_one(int i, int j)
{
	// Sets the cutoff for each pair interaction.
	// The maximum of the returned values are used to set outer cutoff for neighbor lists
	// WARNING: This means linking won't work properly if 2-b interactions do not have larger cutoffs than all other
	// higher bodied interactions!!
	
	if (setflag[i][j] == 0) 
		error->all(FLERR,"All pair coeffs are not set");
	
	return sqrt(cutsq[i][j]);
}

inline double PairCHIMES::get_dist(int i, int j, double *dr)
{
	double 	**x    = atom -> x;	// Access to system coordinates

	dr[0] = x[j][0] - x[i][0];  
	dr[1] = x[j][1] - x[i][1];
	dr[2] = x[j][2] - x[i][2];

	return sqrt(dr[0]*dr[0] + dr[1]*dr[1] + dr[2]*dr[2]);
}

inline double PairCHIMES::get_dist(int i, int j)
{
	double dummy_dr[3] ;

	return get_dist(i,j, dummy_dr);
}

void PairCHIMES::build_mb_neighlists()
{


	if ( (chimes_calculator.poly_orders[1] == 0) &&  (chimes_calculator.poly_orders[2] == 0) 
		#ifdef FINGERPRINT
			&& (!fingerprint)
		#endif
		)
		return;

	// List gets built based on atoms owned by calling proc. 
	
	neighborlist_3mers.clear();
	neighborlist_4mers.clear();
#ifdef CHIMES_SUBGRAPH_REUSE
	neighborlist_4mer_groups.clear();
#endif
	
	int i,j,k,l,inum,jnum,knum,lnum, ii, jj, kk, ll;		 // Local iterator vars
	int *ilist,*jlist,*klist,*llist, *numneigh,**firstneigh; // Local neighborlist vars
	tagint 	*tag   = atom -> tag;					         // Access to global atom indices
	int     itag, jtag, ktag, ltag;					         // holds tags	
	int     *type  = atom -> type;					         // Access to system atom types
	double 	**x    = atom -> x;					             // Access to system coordinates
	
	double maxcut_3b_padded = maxcut_3b + neighbor-> skin;
	double maxcut_4b_padded = maxcut_4b + neighbor-> skin;
	
	double dist_ij, dist_ik, dist_il, dist_jk, dist_jl, dist_kl;
	
	////////////////////////////////////////
	// Access to neighbor list vars
	////////////////////////////////////////

	inum       = list -> inum; 		 // length of the list
	ilist      = list -> ilist; 	 // list of i atoms for which neighbor list exists
	numneigh   = list -> numneigh;	 // length of each of the ilist neighbor lists
	firstneigh = list -> firstneigh; // point to the list of neighbors of i	
	
	for (ii = 0; ii < inum; ii++) // Loop over real atoms (ai)	
	{
		i     = ilist[ii];		
		itag  = tag[i];			
		jlist = firstneigh[i];		
		jnum  = numneigh[i];	

		if (chimes_type[type[i]-1] < 0)
			continue;

		for (jj = 0; jj < jnum; jj++)	
		{
			j     = jlist[jj];	
			jtag  = tag[j];		
			j    &= NEIGHMASK;

			if (chimes_type[type[j]-1] < 0)
				continue;

			if (j == i)
				continue;
			if (jtag < itag) 
				continue;				
				
			// Check ij distance

			dist_ij = get_dist(i,j);
			
			if ( (dist_ij >= maxcut_3b_padded) && (dist_ij >= maxcut_4b_padded) )
				continue;

			klist = firstneigh[i];	// ChIMES assumes all atoms must be within cutoff of eachother for a valid interaction	
			knum  = numneigh[i];	
			
			for (kk = 0; kk < knum; kk++)	
			{
				k     = klist[kk];	
				ktag  = tag[k];		
				k    &= NEIGHMASK;

				if (chimes_type[type[k]-1] < 0)
					continue;

				if ( (k==i) || (k==j) )
					continue;
				if ( (ktag < itag) || (ktag < jtag) )
					continue;						
							
 	 			// Check ik distance			

				dist_ik = get_dist(i,k);

				if ( (dist_ik >= maxcut_3b_padded) && (dist_ik >= maxcut_4b_padded) )
					continue;
					
				// Check jk distance			

				dist_jk = get_dist(j,k);
				
				if( (dist_ij < maxcut_3b_padded) &&  (dist_ik < maxcut_3b_padded) && (dist_jk < maxcut_3b_padded) )
				{
					// If we're here and valid_3mer == true, then add the triplet to the chimes neigh list        

					tmp_3mer[0] = i;
					tmp_3mer[1] = j;
					tmp_3mer[2] = k;
				
					neighborlist_3mers.push_back(tmp_3mer);
				}
									
				if ((dist_ij >= maxcut_4b_padded) || (dist_ik >= maxcut_4b_padded) || (dist_jk >= maxcut_4b_padded) )	
					continue;					
				
				// Now decide if we should continue on to 4-body neighbor list construction

				if (chimes_calculator.poly_orders[2] == 0 
					#ifdef FINGERPRINT
						&& !fingerprint
					#endif
					)
					continue;

#ifdef CHIMES_SUBGRAPH_REUSE
				const int group_begin = (int) neighborlist_4mers.size();
#endif

				llist = firstneigh[i];	
				lnum  = numneigh[i];	
					
				for (ll = 0; ll < lnum; ll++)	
				{
					l     = llist[ll];	
					ltag  = tag[l];		
					l    &= NEIGHMASK;

					if (chimes_type[type[l]-1] < 0)
						continue;
					
					if ( (l==i) || (l==j) || (l==k))
						continue;
					if ((ltag < itag) ||(ltag < jtag)||(ltag < ktag)) 
						continue;
											
					// Check il distance			

					dist_il = get_dist(i,l); 

					if (dist_il >= maxcut_4b_padded)
						continue;	

					// Check jl distance			
	
					dist_jl = get_dist(j,l);
	
					if (dist_jl >= maxcut_4b_padded)
						continue;
								
					// Check kl distance			

					dist_kl = get_dist(k,l);
	
					if (dist_kl >= maxcut_4b_padded)
						continue;
		
					// If we're here and valid_4mer == true, then add the quadruplet to the chimes neigh list
					
					tmp_4mer[0] = i;
					tmp_4mer[1] = j;
					tmp_4mer[2] = k;
					tmp_4mer[3] = l;
					
					neighborlist_4mers.push_back(tmp_4mer);
					
				}				

#ifdef CHIMES_SUBGRAPH_REUSE
				// The l loop is innermost, so the quadruplets of this triplet are contiguous
				if ((int) neighborlist_4mers.size() > group_begin)
					neighborlist_4mer_groups.push_back(std::make_pair(group_begin, (int) neighborlist_4mers.size()));
#endif
			}
		}
	}

}

#ifdef TABULATION
/* ----------------------------------------------------------------------
   4-body tensor decompositions / tables for the current dist_4b, dr_4b and
   typ_idxs_4b (precedence: CP direct > CP tables > SVD 4|2 > SVD 3|3).
   Returns false when none is in use, so that the caller evaluates the
   polynomial.  Each evaluator falls back to the polynomial for cluster types
   without a decomposition.
------------------------------------------------------------------------- */

bool PairCHIMES::eval_4B_tab(std::vector<double> & stensor, chimes4BTmp & tmp, double & energy)
{
	if (chimes_calculator.tabulate_4B_cp_direct)
		chimes_calculator.compute_4B_cp_direct(dist_4b, dr_4b, typ_idxs_4b, force_4b, stensor, energy, tmp);
	else if (chimes_calculator.tabulate_4B_cp)
		chimes_calculator.compute_4B_cp_tab(dist_4b, dr_4b, typ_idxs_4b, force_4b, stensor, energy, tmp);
	else if (chimes_calculator.tabulate_4B_svd4x2)
		chimes_calculator.compute_4B_svd4x2_tab(dist_4b, dr_4b, typ_idxs_4b, force_4b, stensor, energy, tmp);
	else if (chimes_calculator.tabulate_4B_svd3x3)
		chimes_calculator.compute_4B_svd3x3_tab(dist_4b, dr_4b, typ_idxs_4b, force_4b, stensor, energy, tmp);
	else
		return false;

	return true;
}
#endif

#ifdef CHIMES_SUBGRAPH_REUSE
/* ----------------------------------------------------------------------
   4-body subgraph reuse (SGR).  The quadruplets i,j,k,l of one triplet i,j,k
   are contiguous in neighborlist_4mers (neighborlist_4mer_groups holds their
   [begin,end) ranges).  For each group the contraction over the shared
   distances rij, rik and rjk (B_ijk; for SVD 3|3 and CP its triplet-side
   factors) is prepared once per type of the fourth atom and reused for every
   l, which then only adds its ril, rjl and rkl terms.  Cluster types without
   reuse support (e.g. SVD 4|2) are evaluated directly.
------------------------------------------------------------------------- */

void PairCHIMES::compute_4B_sgr(std::vector<double> & stensor, chimes4BTmp & tmp)
{
	double 	**f    = atom -> f;
	int 	*type  = atom -> type;
	int     atmidxlst[6][2];
	double  energy;
	int     i, j, k, l, idx;

	std::vector<double> trip_dx(3);   // rij, rik, rjk

	const int ntypes = chimes_calculator.natmtyps;

	if ((int) reuse_pool.size() != ntypes)
		reuse_pool.resize(ntypes);

	for (size_t g = 0; g < neighborlist_4mer_groups.size(); g++)
	{
		const int q_begin = neighborlist_4mer_groups[g].first;
		const int q_end   = neighborlist_4mer_groups[g].second;

		i = neighborlist_4mers[q_begin][0];
		j = neighborlist_4mers[q_begin][1];
		k = neighborlist_4mers[q_begin][2];

		// Shared triplet, runtime pair slots 0 = ij, 1 = ik, 3 = jk

		dist_4b[0] = get_dist(i,j,&dr_4b[0*CHDIM]);
		dist_4b[1] = get_dist(i,k,&dr_4b[1*CHDIM]);
		dist_4b[3] = get_dist(j,k,&dr_4b[3*CHDIM]);

		// Shared triplet outside the 4B cutoff (the list is built with the neighbor skin): no
		// quadruplet of the group contributes
		if (dist_4b[0] >= maxcut_4b || dist_4b[1] >= maxcut_4b || dist_4b[3] >= maxcut_4b)
			continue;

		trip_dx[0] = dist_4b[0];
		trip_dx[1] = dist_4b[1];
		trip_dx[2] = dist_4b[3];

		typ_idxs_4b[0] = chimes_type[type[i]-1];
		typ_idxs_4b[1] = chimes_type[type[j]-1];
		typ_idxs_4b[2] = chimes_type[type[k]-1];

		reuse_state.assign(ntypes, -1);   // -1: not prepared for this type of l, 0: evaluate directly, 1: reuse

		CHIMES_PROF_EXTRA(EX_4B_SEEDS);

		for (int q = q_begin; q < q_end; q++)
		{
			l = neighborlist_4mers[q][3];

			dist_4b[2] = get_dist(i,l,&dr_4b[2*CHDIM]);
			dist_4b[4] = get_dist(j,l,&dr_4b[4*CHDIM]);
			dist_4b[5] = get_dist(k,l,&dr_4b[5*CHDIM]);

			if (dist_4b[2] >= maxcut_4b || dist_4b[4] >= maxcut_4b || dist_4b[5] >= maxcut_4b)
				continue;

			const int type_l = chimes_type[type[l]-1];

			typ_idxs_4b[3] = type_l;

			CHIMES_PROF_FINE_LAP(PROF_4B_DIST);

			if (reuse_state[type_l] < 0)
			{
				const bool ok = chimes_calculator.prepare_4B_triplet_reuse(trip_dx, typ_idxs_4b, tmp, reuse_pool[type_l]);

				reuse_state[type_l] = (ok && reuse_pool[type_l].valid) ? 1 : 0;

				CHIMES_PROF_EXTRA(EX_4B_PREP);
				CHIMES_PROF_FINE_LAP(PROF_4B_PREPARE);
			}

			std::fill(force_4b.begin(), force_4b.end(), 0.0) ;
			std::fill(stensor.begin(), stensor.end(), 0.0) ;

			energy = 0.0 ;

			if (reuse_state[type_l] == 1)
			{
				chimes_calculator.compute_4B_from_triplet_reuse(dist_4b, dr_4b, typ_idxs_4b, reuse_pool[type_l], force_4b, stensor, energy, tmp);

				CHIMES_PROF_EXTRA(EX_4B_REUSE);
			}
			else
			{
#ifdef TABULATION
				if (!eval_4B_tab(stensor, tmp, energy))
#endif
					chimes_calculator.compute_4B(dist_4b, dr_4b, typ_idxs_4b, force_4b, stensor, energy, tmp);
			}

			CHIMES_PROF_COUNT(PG_4B);
			CHIMES_PROF_ACTIVE(PG_4B, energy);
			CHIMES_PROF_FINE_LAP(PROF_4B_EVAL);

			for (idx=0; idx<3; idx++)
			{
				f[i][idx] += force_4b[0*CHDIM+idx] ;
				f[j][idx] += force_4b[1*CHDIM+idx] ;
				f[k][idx] += force_4b[2*CHDIM+idx] ;
				f[l][idx] += force_4b[3*CHDIM+idx] ;
			}

			if (vflag_atom)
			{
				atmidxlst[0][0] = i;
				atmidxlst[0][1] = j;
				atmidxlst[1][0] = i;
				atmidxlst[1][1] = k;
				atmidxlst[2][0] = i;
				atmidxlst[2][1] = l;
				atmidxlst[3][0] = j;
				atmidxlst[3][1] = k;
				atmidxlst[4][0] = j;
				atmidxlst[4][1] = l;
				atmidxlst[5][0] = k;
				atmidxlst[5][1] = l;
			}

			if (evflag)
				ev_tally_mb(4, 6, atmidxlst, energy, stensor);

			CHIMES_PROF_FINE_LAP(PROF_4B_FORCE_TALLY);
		}
	}
}
#endif

void PairCHIMES::compute(int eflag, int vflag)
{
	CHIMES_PROF_BEGIN();

	// Vars for access to chimesFF compute_XB functions
	
	std::vector  <double>  stensor(6);	// pointers to system stress tensor
    
	// Temp vars to hold chimes output for passing to ev_tally function
	
    std::vector<double>  fscalar(6);
    std::vector<double>  tmp_dist(1);
    std::vector<double>  tmp_dr(6);
    int                  atmidxlst[6][2];
	
	// General LAMMPS compute vars
	
	int 	i,j,k,l,inum,jnum, ii, jj;	// Local iterator vars
	int 	*ilist,*jlist, *numneigh,**firstneigh;	// Local neighborlist vars
	int     idx;

	double 	**x    = atom -> x;		    // Access to system coordinates
	double 	**f    = atom -> f;		    // Access to system forces
	
	int 	*type  = atom -> type;		// Acces to system atom types (countng starts from 1, chimesFF class expects counting from 0!)
	tagint 	*tag   = atom -> tag;		// Access to global atom indices (sort of like "parent" indices)
	int     itag, jtag, ktag, ltag;		// holds tags
	int 	nlocal = atom -> nlocal;	// Number of real atoms owned by current process .. used used to assure force assignments aren't duplicated
	int 	newton_pair = force -> newton_pair;	// Should f_j be automatically set to -f_i (true) or manually calculated (false)
	double  energy;				        // pair energy 

	int me = comm->me;
	MPI_Comm_rank(world,&me);	
	
	// Set up vars controlling if energy/pressure (virial) contributions are computed

	if (eflag || vflag) 
	{
  		ev_setup(eflag,vflag);
	}
	else 
	{
		evflag      = 0;
		vflag_fdotr = 0;
  		vflag_atom  = 0;
	}

	// Compile if fingerprinting desired
#ifdef FINGERPRINT
	std::vector<std::vector<double>> tmp_dist_2b;
    std::vector<std::vector<double>> tmp_dist_3b;
    std::vector<std::vector<double>> tmp_dist_4b;
	bool 				 tmp_FP;
	bool 				 valid_order;
	if (fingerprint){
		if(update->ntimestep % IO_freq == 0){tmp_FP = true;}
	}else{tmp_FP = false;}
#endif

	////////////////////////////////////////
	// Access to (2-body) neighbor list vars
	////////////////////////////////////////

	inum       = list -> inum; 		 // length of the list
	ilist      = list -> ilist; 	 // list of i atoms for which neighbor list exists
	numneigh   = list -> numneigh;	 // length of each of the ilist neighbor lists
	firstneigh = list -> firstneigh; // point to the list of neighbors of i


    chimes2BTmp chimes_2btmp(chimes_calculator.poly_orders[0]) ;
    chimes3BTmp chimes_3btmp(chimes_calculator.poly_orders[1]) ;
    chimes4BTmp chimes_4btmp(chimes_calculator.poly_orders[2]) ;      

	CHIMES_PROF_LAP(PROF_SETUP);
	
	// Build the ChIMES many-body neighbor lists.. only do so when LAMMPS neighborlist has been updated
	
	if ( neighbor->ago == 0)
	{
		if (chimes_calculator.rank == 0)
			std::cout << "Updating chimesFF neighbor lists..." << std::endl;
			
#ifdef CHIMES_PATH
		double time_0 = MPI_Wtime();

		// With pathchimes (and without "norips") the cluster lists are built by the bitset
		// enumeration. It returns false if it cannot be used for this box, and the default
		// build_mb_neighlists then runs instead. Without pathchimes the condition is false and the
		// default function runs as before.

		if (!(use_path && path_rips && build_path_neighlists()))
#endif
		build_mb_neighlists();		
#ifdef CHIMES_PATH
		double time_1 = MPI_Wtime();

		// The lists are new: index their pairs again (the pair cache is addressed by these
		// indices) and, for the 3-body reuse kernel, put the triangles in the order it needs

		if (use_path && path_cache)    // The registry addresses the pair cache; without the cache it is not needed
		{
			build_path_pair_registry();

			if (path_3b_reuse)
				build_path_3B_order();
		}

		path_time_neighlist += time_1 - time_0;
		path_time_registry  += MPI_Wtime() - time_1;
#endif
		if (chimes_calculator.rank == 0)
		{
			std::cout << "	Rank " << me << " 3-body list size: " << neighborlist_3mers.size() << std::endl;
			std::cout << "	Rank " << me << " 4-body list size: " << neighborlist_4mers.size() << std::endl;
			std::cout << "	...update complete" << std::endl;
		}

		CHIMES_PROF_COUNT(PG_NEIGH);
		CHIMES_PROF_LAP(PROF_MB_BUILD);
	}
    
    // Prepare the badness variable
    
    chimes_calculator.reset_badness();

	////////////////////////////////////////
	// Compute 1- and 2-body interactions
	////////////////////////////////////////
#ifdef CHIMES_PATH
	double time_2b = MPI_Wtime();

	// The batched function replaces the whole 1- and 2-body loop below. The "else" makes the
	// loop that follows the alternative, so the default code is not duplicated.

	if (use_path && path_2b_simd)
		compute_path_2B();
	else
#endif
	for (ii = 0; ii < inum; ii++)		// Loop over the atoms owned by the current process
	{
		i     = ilist[ii];				// Index of the current atom
		itag  = tag[i];					// Get i's global atom index (sort of like its "parent")

		if (chimes_type[type[i]-1] < 0)
			continue;

		jlist = firstneigh[i];			// Neighborlist for atom i
		jnum  = numneigh[i];			// Number of neighbors of atom i
		
		// First, get the single-atom energy contribution
		
		energy = 0.0;
		
		chimes_calculator.compute_1B(chimes_type[type[i]-1], energy);

		CHIMES_PROF_COUNT(PG_1B);
		CHIMES_PROF_FINE_LAP(PROF_1B);
        
        atmidxlst[0][0] = i;
		
		if(evflag)
			ev_tally_mb(1, 0, atmidxlst, energy, stensor);

		// Now move on to two-body force, stress, and energy
		
		for (jj = 0; jj < jnum; jj++) // Loop over neighbors of i
		{
			j     = jlist[jj];			// Index of the jj atom
			jtag  = tag[j];				// Get j's global atom index (sort of like its "parent")
			j    &= NEIGHMASK;			// Strip possible extra bits of j

			if (chimes_type[type[j]-1] < 0)
				continue;
				
			
			if (jtag <= itag) // only allow calculation for j<i, since we've requested a full neighbor list
				continue;
				
			// Get distance using ghost atoms... don't need MIC since we're using ghost atoms

			dist = get_dist(i,j,&dr[0]);

			CHIMES_PROF_FINE_LAP(PROF_2B_DIST);
			
			typ_idxs_2b[0] = chimes_type[type[i]-1]; // Type (index) of the current atom... subtract 1 to account for chimesFF vs LAMMPS numbering convention
			typ_idxs_2b[1] = chimes_type[type[j]-1];

			// Using std::fill for maximum efficiency.
			std::fill(force_2b.begin(), force_2b.end(), 0.0) ;

			// Do the same for stress tensors
			std::fill(stensor.begin(), stensor.end(), 0.0) ;

			energy = 0.0;	
#ifdef TABULATION
			if (chimes_calculator.tabulate_2B)
                chimes_calculator.compute_2B_tab( dist, dr, typ_idxs_2b, force_2b, stensor, energy, chimes_2btmp);
            else
#endif
			#ifdef FINGERPRINT
			valid_order = (i < j);
			if (tmp_FP && valid_order){
				double tmp_force_scalar;
				chimes_calculator.compute_2B( dist, dr, typ_idxs_2b, force_2b, stensor, energy, chimes_2btmp, tmp_force_scalar, tmp_dist_2b, tmp_FP && valid_order);	// Auto-updates badness
			} else {
			#endif
				chimes_calculator.compute_2B( dist, dr, typ_idxs_2b, force_2b, stensor, energy, chimes_2btmp);	// Auto-updates badness		
			#ifdef FINGERPRINT
			}
			#endif

			CHIMES_PROF_COUNT(PG_2B);
			CHIMES_PROF_ACTIVE(PG_2B, energy);
			CHIMES_PROF_FINE_LAP(PROF_2B_EVAL);

			for (idx=0; idx<3; idx++)
			{
				f[i][idx] += force_2b[0*CHDIM+idx] ;
				f[j][idx] += force_2b[1*CHDIM+idx] ;
			}

			// "Save"/tally up the energy and stresses to the global virial/energy data objects (see pair.cpp ~ line 1000)
			// Compute pressure, (in contrast to chimes_md) AFTER penalty has been added		
			
			if(vflag_atom)
            {
			    atmidxlst[0][0] = i;
			    atmidxlst[0][1] = j;
            }
			tmp_dist    [0] = dist;
			
			if (evflag)
				ev_tally_mb(2, 1, atmidxlst, energy, stensor);         

			CHIMES_PROF_FINE_LAP(PROF_2B_FORCE_TALLY);
		}
	}

	CHIMES_PROF_BLOCK_END(PROF_2B_FORCE_TALLY);

	#ifdef FINGERPRINT
	std::string ts = std::to_string(update->ntimestep);
	if (tmp_FP)
	{
		std::stringstream filename;
		filename << ts << "." << std::to_string(chimes_calculator.rank) <<".2b_clusters.txt";
		writeClusterDataComp(filename.str(), tmp_dist_2b);
	}
	#endif

#ifdef CHIMES_PATH
	path_time_2b += MPI_Wtime() - time_2b;
#endif

    // Document badness for configuration: current timestep, current rank, worst badness seen by rank
    if (for_fitting)
        if(update->ntimestep % output->every_dump[0] == 0)
            badness_stream << update->ntimestep << " " <<  chimes_calculator.get_badness() << endl;
	CHIMES_PROF_LAP(PROF_IO);


	// if (chimes_calculator.poly_orders[1] > 0 || tmp_FP)
#ifdef CHIMES_PATH
	if (use_path && path_cache && chimes_calculator.poly_orders[1] > 0)
	{
		////////////////////////////////////////
		// Compute 3- and 4-body interactions through the pair cache
		////////////////////////////////////////

		// Distance and cutoff-weighted polynomials of every registered pair, once per step
		//
		// get_dist returns the minimum-image distance and stores the pair vector, which is kept
		// for the conversion of dE/dr to forces. path_fill_cache stores fcut*T_n and its
		// derivative for every cutoff variant of the pair's type. After this loop no 3- or 4-body
		// kernel computes a distance or a polynomial.

		double time_cache = MPI_Wtime();

		for (int p = 0; p < path_pair_i.size(); p++)
		{
			i = path_pair_i[p];
			j = path_pair_j[p];

			path_pair_r[p] = get_dist(i, j, &path_pair_dr[CHDIM*p]);

			chimes_calculator.path_fill_cache(p, chimes_calculator.path_pair_type(chimes_type[type[i]-1], chimes_type[type[j]-1]), path_pair_r[p]);
		}

		double time_3b = MPI_Wtime();

		// Per-atom energy or virial tallies need per-cluster values, which the reuse kernels do not
		// produce; those steps use the tree sweep

		if (path_3b_reuse && !(evflag && (eflag_atom || vflag_atom)))
			compute_path_3B_reuse();
		else
			compute_path(3);

		double time_4b = MPI_Wtime();

		if (chimes_calculator.poly_orders[2] > 0)
		{
			// Per-atom energy or virial tallies need per-cluster values, which the hierarchical
			// kernel does not produce; those steps use the tree sweep

			if (path_4b_reuse && !(evflag && (eflag_atom || vflag_atom)))
				compute_path_4B_reuse();
			else
				compute_path(4);
		}

		path_time_cache += time_3b - time_cache;
		path_time_3b    += time_4b - time_3b;
		path_time_4b    += MPI_Wtime() - time_4b;
	}
	else
#endif
	if (chimes_calculator.poly_orders[1] > 0)
	{
#ifdef CHIMES_PATH
		double time_3b = MPI_Wtime();
#endif
		////////////////////////////////////////
		// Compute 3-body interactions
		////////////////////////////////////////

		for (ii = 0; ii < neighborlist_3mers.size(); ii++)		
		{
			i     = neighborlist_3mers[ii][0];
			j     = neighborlist_3mers[ii][1];
			k     = neighborlist_3mers[ii][2];

			dist_3b[0] = get_dist(i,j,&dr_3b[0*CHDIM]);
			dist_3b[1] = get_dist(i,k,&dr_3b[1*CHDIM]);
			dist_3b[2] = get_dist(j,k,&dr_3b[2*CHDIM]);

			CHIMES_PROF_FINE_LAP(PROF_3B_DIST);

			typ_idxs_3b[0] = chimes_type[type[i]-1];
			typ_idxs_3b[1] = chimes_type[type[j]-1];
			typ_idxs_3b[2] = chimes_type[type[k]-1];

			std::fill(force_3b.begin(), force_3b.end(), 0.0) ;
			std::fill(stensor.begin(), stensor.end(), 0.0) ;
				
			energy = 0.0 ;
      
#ifdef TABULATION
			if (chimes_calculator.tabulate_3B){
                chimes_calculator.compute_3B_tab( dist_3b, dr_3b, typ_idxs_3b, force_3b, stensor, energy, chimes_3btmp);}
            else
#endif

			#ifdef FINGERPRINT
			valid_order = (tag[i] < tag[j] && tag[i] < tag[k] && tag[j] < tag[k]);
			if (tmp_FP && valid_order){
				vector<double> tmp_force_scalar_3b(3);
				chimes_calculator.compute_3B( dist_3b, dr_3b, typ_idxs_3b, force_3b, stensor, energy, chimes_3btmp, tmp_force_scalar_3b, tmp_dist_3b, tmp_FP && valid_order);
			} else {
			#endif
#ifdef CHIMES_PATH
				// pathchimes nocache: the same loop, with the sum over the coefficients by the tree sweep
				if (use_path && !path_cache)
					chimes_calculator.path_compute_3B_nocache( dist_3b, dr_3b, typ_idxs_3b, force_3b, stensor, energy);
				else
#endif
				chimes_calculator.compute_3B( dist_3b, dr_3b, typ_idxs_3b, force_3b, stensor, energy, chimes_3btmp);
			#ifdef FINGERPRINT
			}
			#endif

			CHIMES_PROF_COUNT(PG_3B);
			CHIMES_PROF_ACTIVE(PG_3B, energy);
			CHIMES_PROF_FINE_LAP(PROF_3B_EVAL);

			for (idx=0; idx<3; idx++)
			{
				f[i][idx] += force_3b[0*CHDIM+idx] ;
				f[j][idx] += force_3b[1*CHDIM+idx] ;
				f[k][idx] += force_3b[2*CHDIM+idx] ;
			}

            if (vflag_atom)
            {
			    atmidxlst[0][0] = i;
			    atmidxlst[0][1] = j;
			    atmidxlst[1][0] = i;
			    atmidxlst[1][1] = k;
			    atmidxlst[2][0] = j;
			    atmidxlst[2][1] = k;
            }
			
			if (evflag)
				ev_tally_mb(3, 3, atmidxlst, energy, stensor);		            

			CHIMES_PROF_FINE_LAP(PROF_3B_FORCE_TALLY);
		}		
#ifdef CHIMES_PATH
		path_time_3b += MPI_Wtime() - time_3b;
#endif
	}

	CHIMES_PROF_BLOCK_END(PROF_3B_FORCE_TALLY);

	#ifdef FINGERPRINT
	if (tmp_FP)
	{
		std::stringstream filename_3b;
		filename_3b << ts << "." << std::to_string(chimes_calculator.rank) <<".3b_clusters.txt";
		writeClusterDataComp(filename_3b.str(), tmp_dist_3b);
	}
	#endif

    // if (chimes_calculator.poly_orders[2] > 0 || tmp_FP)
#ifdef CHIMES_PATH
	double time_4b = MPI_Wtime();

	// The next line guards the default 4-body block that follows it
	if (!(use_path && path_cache))    // Otherwise already done with the 3-body term above
#endif
	if (chimes_calculator.poly_orders[2] > 0)

	{
		////////////////////////////////////////
		// Compute 4-body interactions
		////////////////////////////////////////

#ifdef TABULATION
		// With a 4B decomposition/table, quadruplets outside the 4B cutoff (the list is built with
		// the neighbor skin) are skipped before they are evaluated
		const bool skip_4b_out = chimes_calculator.tabulate_4B_cp_direct || chimes_calculator.tabulate_4B_cp
		                      || chimes_calculator.tabulate_4B_svd4x2 || chimes_calculator.tabulate_4B_svd3x3;
#endif

#ifdef CHIMES_SUBGRAPH_REUSE
		bool use_sgr = true;
#ifdef CHIMES_PATH
		if (use_path)	// pathchimes nocache: this loop with the tree sweep, without the subgraph reuse
			use_sgr = false;
#endif

#ifdef FINGERPRINT
		use_sgr = !tmp_FP;	// fingerprint steps evaluate every quadruplet directly (its distances are recorded)
#endif
		if (use_sgr)
			compute_4B_sgr(stensor, chimes_4btmp);
		else
#endif
		for (ii = 0; ii < neighborlist_4mers.size(); ii++)		
		{
			i     = neighborlist_4mers[ii][0];
			j     = neighborlist_4mers[ii][1];
			k     = neighborlist_4mers[ii][2];
			l     = neighborlist_4mers[ii][3];			
			
			dist_4b[0] = get_dist(i,j,&dr_4b[0*CHDIM]);				      
			dist_4b[1] = get_dist(i,k,&dr_4b[1*CHDIM]);
			dist_4b[2] = get_dist(i,l,&dr_4b[2*CHDIM]);
			dist_4b[3] = get_dist(j,k,&dr_4b[3*CHDIM]);
			dist_4b[4] = get_dist(j,l,&dr_4b[4*CHDIM]);
			dist_4b[5] = get_dist(k,l,&dr_4b[5*CHDIM]);

#ifdef TABULATION
			// Skip quadruplets with any of their six distances at or beyond the largest 4B cutoff:
			// Implemented for consistency with the modified subgraph reuse neighborlist modifications
			if (skip_4b_out && (dist_4b[0] >= maxcut_4b || dist_4b[1] >= maxcut_4b || dist_4b[2] >= maxcut_4b ||
			                    dist_4b[3] >= maxcut_4b || dist_4b[4] >= maxcut_4b || dist_4b[5] >= maxcut_4b))
				continue;
#endif

			typ_idxs_4b[0] = chimes_type[type[i]-1];
			typ_idxs_4b[1] = chimes_type[type[j]-1];
			typ_idxs_4b[2] = chimes_type[type[k]-1];
			typ_idxs_4b[3] = chimes_type[type[l]-1];

			CHIMES_PROF_FINE_LAP(PROF_4B_DIST);

			std::fill(force_4b.begin(), force_4b.end(), 0.0) ;
			std::fill(stensor.begin(), stensor.end(), 0.0) ;

			energy = 0.0 ;	
			
#ifdef TABULATION
			if (!eval_4B_tab(stensor, chimes_4btmp, energy))	// 4B decompositions/tables, else the polynomial
#endif
			{
			#ifdef FINGERPRINT
			valid_order = (tag[i] < tag[j] && tag[j] < tag[k] && tag[k] < tag[l]);
			if (tmp_FP && valid_order){
				vector<double> tmp_force_scalar_4b(6);
				chimes_calculator.compute_4B( dist_4b, dr_4b, typ_idxs_4b, force_4b, stensor, energy, chimes_4btmp, tmp_force_scalar_4b, tmp_dist_4b, tmp_FP && valid_order);
			} else {
			#endif
#ifdef CHIMES_PATH
				// pathchimes nocache: the same loop, with the sum over the coefficients by the tree sweep
				if (use_path && !path_cache)
					chimes_calculator.path_compute_4B_nocache( dist_4b, dr_4b, typ_idxs_4b, force_4b, stensor, energy);
				else
#endif
				chimes_calculator.compute_4B( dist_4b, dr_4b, typ_idxs_4b, force_4b, stensor, energy, chimes_4btmp);
			#ifdef FINGERPRINT
			}
			#endif
			}

			CHIMES_PROF_COUNT(PG_4B);
			CHIMES_PROF_ACTIVE(PG_4B, energy);
			CHIMES_PROF_FINE_LAP(PROF_4B_EVAL);

			for (idx=0; idx<3; idx++)
			{
				f[i][idx] += force_4b[0*CHDIM+idx] ;
				f[j][idx] += force_4b[1*CHDIM+idx] ;
				f[k][idx] += force_4b[2*CHDIM+idx] ;
				f[l][idx] += force_4b[3*CHDIM+idx] ;
			}
			
            if (vflag_atom) 
            {
			    atmidxlst[0][0] = i;
			    atmidxlst[0][1] = j;
			    atmidxlst[1][0] = i;
			    atmidxlst[1][1] = k;
			    atmidxlst[2][0] = i;
			    atmidxlst[2][1] = l;
			    atmidxlst[3][0] = j;
			    atmidxlst[3][1] = k;
			    atmidxlst[4][0] = j;
			    atmidxlst[4][1] = l;
			    atmidxlst[5][0] = k;
			    atmidxlst[5][1] = l;
            }
			
			if (evflag)
				ev_tally_mb(4, 6, atmidxlst, energy, stensor);	

			CHIMES_PROF_FINE_LAP(PROF_4B_FORCE_TALLY);
            
		}
#ifdef CHIMES_PATH
		path_time_4b += MPI_Wtime() - time_4b;
#endif
	}

	CHIMES_PROF_BLOCK_END(PROF_4B_FORCE_TALLY);

	#ifdef FINGERPRINT
	if (tmp_FP)
	{
		std::stringstream filename_4b;
		filename_4b << ts << "." << std::to_string(chimes_calculator.rank) <<".4b_clusters.txt";
		writeClusterDataComp(filename_4b.str(), tmp_dist_4b);
	}
	#endif

if (vflag_fdotr) 
        virial_fdotr_compute();

	CHIMES_PROF_LAP(PROF_FDOTR);

#ifdef CHIMES_PROFILE
	CHIMES_PROF_END(PROF_OTHER);

	if (update->ntimestep % CHIMES_PROFILE_EVERY == 0)
		chimes_profile_report(world, comm->me, static_cast<long long>(update->ntimestep));
#endif

	return;
}

#ifdef CHIMES_PATH

// =============================================================================================
// PathChIMES evaluation: the LAMMPS side
// =============================================================================================
// The functions from here to the closing #endif are used only with "pair_style chimesFF pathchimes".
// The numerical kernels are in chimesFF (chimesFF/src/chimesFF.cpp, chimesFF_csf.cpp and chimesFF_k3k4.cpp; overview in chimesFF.cpp, section "PathChIMES
// evaluation"); the functions here prepare their input from the LAMMPS data
// structures and turn their output into forces, energy and virial.
//
// What happens in one call of compute() with pathchimes:
//
//   only when LAMMPS has rebuilt its neighbor list (neighbor->ago == 0):
//     build_path_neighlists()       lists of triplets and quadruplets (neighborlist_3mers/4mers)
//     build_path_pair_registry()    one index per distinct atom pair that occurs in those lists
//     build_path_3B_order()         triangles in the order the 3-body reuse kernel needs
//   every step:
//     compute_path_2B()             1- and 2-body terms
//     [loop in compute()]          distance, pair vector and basis cache of every registered pair
//     compute_path_3B_reuse()       3-body term           (or compute_path(3): tree sweep)
//     compute_path_4B_reuse()       4-body term           (or compute_path(4): tree sweep)
//
// Data that connects these steps:
//
//   pair index       position of a pair in path_pair_i/j/r/dr and in the basis cache of chimesFF
//   path_3mer_pair_idx, path_4mer_pair_idx
//                    for every cluster and slot: 2*(pair index) + direction bit
//   path_pair_deriv   dE/dr per pair index, summed over clusters by the reuse kernels
//
// Parallel runs: a cluster is evaluated by exactly one MPI rank, the rank that owns the atom
// with the smallest ownership key among its atoms. Forces on ghost atoms are sent back to their
// owners by LAMMPS (newton on is required by this pair style), so adding a force to a ghost atom
// here is correct.
//
// The kernels return dE/dr for each pair. For a pair (a,b) with vector d = x_b - x_a and
// distance r, the contributions are
//
//     f_a += (dE/dr) d / r        f_b -= (dE/dr) d / r        virial -= (dE/dr) d (x) d / r
//
// which is what every "fscalar" loop below does (fscalar = (dE/dr) / r).
// =============================================================================================
// Virial of one pair: stress -= (dE/dr) d (x) d / r, with fscalar = (dE/dr) / r and the six
// components in the order xx xy xz yy yz zz
static inline void path_add_virial(double *stress, double fscalar, const double *dr)
{
	stress[0] -= fscalar * dr[0] * dr[0];	// xx tensor component
	stress[1] -= fscalar * dr[0] * dr[1];	// xy tensor component
	stress[2] -= fscalar * dr[0] * dr[2];	// xz tensor component
	stress[3] -= fscalar * dr[1] * dr[1];	// yy tensor component
	stress[4] -= fscalar * dr[1] * dr[2];	// yz tensor component
	stress[5] -= fscalar * dr[2] * dr[2];	// zz tensor component
}

void PairCHIMES::report_path_instrumentation()
{
	// CHIMES_TIMING=1: seconds spent in each phase, maximum and mean over ranks.
	// CHIMES_MEMORY=1: bytes held by the many-body data structures on each rank and the process
	// high-water mark (VmHWM from /proc/self/status). Both are benchmark instrumentation.

	if (path_timing)
	{
		// Timers of this rank; reduced to the maximum and the sum over ranks and printed by rank 0.
		// A large difference between maximum and mean indicates uneven work between ranks.
		double local[6] = {path_time_neighlist, path_time_registry, path_time_cache, path_time_2b, path_time_3b, path_time_4b};
		double maxima[6], sums[6];

		MPI_Allreduce(local, maxima, 6, MPI_DOUBLE, MPI_MAX, world);
		MPI_Allreduce(local, sums,   6, MPI_DOUBLE, MPI_SUM, world);

		if (comm->me == 0)
		{
			const char *names[6] = {"mb_neighlist", "pair_registry", "pair_cache", "2body", "3body", "4body"};

			for (int k = 0; k < 6; k++)
				printf("CHIMES_TIMING %-14s max %12.6f s  mean %12.6f s\n", names[k], maxima[k], sums[k]/comm->nprocs);
		}
	}

	if (use_path && getenv("CHIMES_MEMORY") && (atoi(getenv("CHIMES_MEMORY")) > 0))
	{
		// Bytes of a vector of vectors: the outer array plus the heap block of every inner vector
		auto list_bytes = [](const std::vector<std::vector<int> > & lists) -> double
		{
			double bytes = lists.capacity() * sizeof(std::vector<int>);

			for (int c = 0; c < lists.size(); c++)
				bytes += lists[c].capacity() * sizeof(int);

			return bytes;
		};

		size_t cache_bytes, tree_bytes;

		chimes_calculator.path_memory(cache_bytes, tree_bytes);

		double batch_bytes = 0.0;

		for (int k = 0; k < path_batches.size(); k++)
			batch_bytes += path_batches[k].capacity() * sizeof(int);

		// Order: 3-body list, 4-body list, slot pair indices, pair registry, basis cache, batch lists
		// (plus 4-body reuse storage, added below), coefficient trees, process high-water mark
		double local[8] = {
			list_bytes(neighborlist_3mers),
			list_bytes(neighborlist_4mers),
			(double)(path_3mer_pair_idx.capacity() + path_4mer_pair_idx.capacity()) * sizeof(int),
			(double)(path_registry_keys.capacity() * sizeof(long long) + path_registry_vals.capacity() * sizeof(int)
			         + (path_pair_i.capacity() + path_pair_j.capacity()) * sizeof(int)
			         + (path_pair_r.capacity() + path_pair_dr.capacity()) * sizeof(double)),
			(double)cache_bytes, batch_bytes, (double)tree_bytes, 0.0 };

		if (path_4b_reuse)
			local[5] += (double)chimes_calculator.path_4B_reuse_bytes()
			          + (double)(path_pair_deriv.capacity() * sizeof(double) + (path_4b_atoms.capacity() + path_4b_pair_idxs.capacity()) * sizeof(int));

		// VmHWM = peak resident set size of the process in kB, as reported by the Linux kernel
		if (FILE *fp = fopen("/proc/self/status", "r"))
		{
			char line[256];

			while (fgets(line, sizeof line, fp))
				if (!strncmp(line, "VmHWM:", 6))
					local[7] = atof(line + 6) * 1024.0;

			fclose(fp);
		}

		double maxima[8], minima[8], sums[8];

		MPI_Allreduce(local, maxima, 8, MPI_DOUBLE, MPI_MAX, world);
		MPI_Allreduce(local, minima, 8, MPI_DOUBLE, MPI_MIN, world);
		MPI_Allreduce(local, sums,   8, MPI_DOUBLE, MPI_SUM, world);

		long long counts[3] = {(long long)neighborlist_3mers.size(), (long long)neighborlist_4mers.size(), (long long)path_pair_i.size()};
		long long count_sums[3], count_maxima[3];

		MPI_Allreduce(counts, count_sums,   3, MPI_LONG_LONG, MPI_SUM, world);
		MPI_Allreduce(counts, count_maxima, 3, MPI_LONG_LONG, MPI_MAX, world);

		if (comm->me == 0)
		{
			const char *names[8] = {"list_3mers", "list_4mers", "slot_pair_ids", "pair_registry", "pair_cache", "batches_k4", "trees", "vm_hwm"};

			for (int k = 0; k < 8; k++)
				printf("CHIMES_MEMORY %-14s min %14.0f  mean %14.0f  max %14.0f bytes\n", names[k], minima[k], sums[k]/comm->nprocs, maxima[k]);

			printf("CHIMES_MEMORY counts 3mers total %lld max %lld  4mers total %lld max %lld  pairs total %lld max %lld\n",
			       count_sums[0], count_maxima[0], count_sums[1], count_maxima[1], count_sums[2], count_maxima[2]);
		}
	}

	if (path_timing && use_path && path_3b_reuse)
	{
		// Reuse counts of the 3-body kernel, summed over ranks

		long long local[2], sums[2];

		chimes_calculator.path_3B_reuse_counts(local);

		MPI_Allreduce(local, sums, 2, MPI_LONG_LONG, MPI_SUM, world);

		if (comm->me == 0)
			printf("CHIMES_K3 pair matrices %lld  triangles %lld\n", sums[0], sums[1]);
	}

	if (path_timing && use_path && path_4b_reuse)
	{
		// Reuse counts of the hierarchical 4-body kernel, summed over ranks

		long long local[3], sums[3];

		chimes_calculator.path_4B_reuse_counts(local);

		MPI_Allreduce(local, sums, 3, MPI_LONG_LONG, MPI_SUM, world);

		if (comm->me == 0)
			printf("CHIMES_K4 (i,j) runs %lld  triangles %lld  tetrahedra %lld\n", sums[0], sums[1], sums[2]);
	}
}

// ---------------------------------------------------------------------------------------------
// Cluster lists
// ---------------------------------------------------------------------------------------------
bool PairCHIMES::build_path_neighlists()
{
	// ChIMES clusters are the sets of atoms in which every pair lies within the (padded) many-body
	// cutoff: the triangles and tetrahedra of the Vietoris-Rips complex of the atoms. For each local
	// atom i, take its forward neighbors (atoms later in the ownership order), compute their mutual
	// distances once and store the results as adjacency bitsets; triangles (i,a,b) are then the set
	// bits of the row of a after a, and tetrahedra (i,a,b,c) the set bits of row a AND row b after
	// b. This lists the same clusters as build_mb_neighlists, each once, from its first atom in the
	// ownership order.
	//
	// Ownership order: a cluster is evaluated by the rank that owns its first atom. Tag order (the
	// rule of build_mb_neighlists) is spatially correlated after replicate or read_data, so every
	// cluster that straddles a subdomain boundary goes to the same side and some ranks get far more
	// work than others. Ordering by a bijective hash of the tag (odd multiplier modulo 2^64) gives
	// each side an equal chance. The set of clusters and the energy are unchanged.
	//
	// Returns false on every rank, with the lists cleared, if any rank sees two neighbor candidates
	// with the same tag (periodic self-images of a box smaller than twice the padded cutoff), which
	// the bitsets cannot represent; the caller then uses build_mb_neighlists.

	if ((chimes_calculator.poly_orders[1] == 0) && (chimes_calculator.poly_orders[2] == 0))
		return true;	// 2-body model: no cluster lists

	neighborlist_3mers.clear();
	neighborlist_4mers.clear();

	tagint  *tag  = atom -> tag;
	int     *type = atom -> type;
	double **x    = atom -> x;

	// The lists are built with cutoff + skin so that they stay valid until LAMMPS rebuilds its
	// own neighbor list; the kernels apply the exact cutoffs at every step

	double maxcut_3b_padded = maxcut_3b + neighbor -> skin;
	double maxcut_4b_padded = maxcut_4b + neighbor -> skin;
	double cut_3b_sq = maxcut_3b_padded * maxcut_3b_padded;
	double cut_4b_sq = maxcut_4b_padded * maxcut_4b_padded;
	double cut_max_sq = std::max(cut_3b_sq, cut_4b_sq);
	bool   do_4b = chimes_calculator.poly_orders[2] > 0;

	// 0x9E3779B97F4A7C15 = floor(2^64 / golden ratio), the multiplier of Fibonacci hashing. It is
	// odd, so the multiplication modulo 2^64 is one-to-one: two different tags never get the same
	// key, and every rank computes the same key for the same atom.
	auto ownership_key = [&](tagint t) -> unsigned long long
	{
		return path_hash_ownership ? (unsigned long long)t * 0x9E3779B97F4A7C15ULL : (unsigned long long)t;
	};

	std::vector<std::pair<unsigned long long, int> > forward;    // (ownership key, local index) of the forward neighbors of i, sorted by key
	std::vector<unsigned long long>      adj_3b;     // [neighbor a][word] bit b set if a and b are within the 3-body cutoff
	std::vector<unsigned long long>      adj_4b;
	std::vector<char>                    in_3b;      // [neighbor a] a is within the 3-body cutoff of i
	std::vector<char>                    in_4b;

	int self_image = 0;

	for (int ii = 0; ii < list->inum; ii++)
	{
		int i = list->ilist[ii];

		if (chimes_type[type[i]-1] < 0)	// Not a ChIMES atom (hybrid pair styles)
			continue;

		int                *jlist = list->firstneigh[i];
		unsigned long long  key_i = ownership_key(tag[i]);

		// Step 1: forward neighbors of i = neighbors with a larger ownership key, inside the
		// larger of the two padded cutoffs

		forward.clear();

		for (int jj = 0; jj < list->numneigh[i]; jj++)
		{
			int j = jlist[jj] & NEIGHMASK;

			if ((j == i) || (chimes_type[type[j]-1] < 0))
				continue;

			unsigned long long key_j = ownership_key(tag[j]);

			// Only neighbors "after" i: this is what makes i the first atom of every cluster it lists
			if (key_j < key_i)
				continue;

			double dx = x[j][0] - x[i][0];
			double dy = x[j][1] - x[i][1];
			double dz = x[j][2] - x[i][2];

			if (dx*dx + dy*dy + dz*dz < cut_max_sq)
				forward.push_back(std::make_pair(key_j, j));
		}

		// Sorted by ownership key, so position a < b in "forward" means key(a) < key(b)

		std::sort(forward.begin(), forward.end());

		int nf    = forward.size();
		int nword = (nf + 63) / 64;	// 64-bit words per bitset row

		// Two periodic images of one atom in the neighbor list have the same tag and therefore the
		// same key; the ordering a < b < c cannot tell them apart. Detect this and give up (see the
		// end of the function).
		for (int a = 1; a < nf; a++)
			if (forward[a].first == forward[a-1].first)    // same tag (the hash is one-to-one)
				self_image = 1;

		if (self_image)
			break;

		adj_3b.assign((size_t)nf*nword, 0ULL);
		adj_4b.assign((size_t)nf*nword, 0ULL);
		in_3b.assign(nf, 0);
		in_4b.assign(nf, 0);

		// Step 2: distances from i and between forward neighbors, each computed once. Row a of
		// adj_3b (adj_4b) is a bitset over the forward neighbors: bit b is set if a and b are
		// within the padded 3-body (4-body) cutoff of each other.

		for (int a = 0; a < nf; a++)
		{
			int    ja = forward[a].second;
			double ax = x[ja][0] - x[i][0];
			double ay = x[ja][1] - x[i][1];
			double az = x[ja][2] - x[i][2];
			double ra_sq = ax*ax + ay*ay + az*az;

			// Is a itself within the 3-body (4-body) cutoff of i? The forward list was built with the
			// larger of the two cutoffs.
			in_3b[a] = ra_sq < cut_3b_sq;
			in_4b[a] = ra_sq < cut_4b_sq;

			for (int b = a+1; b < nf; b++)
			{
				int    jb = forward[b].second;
				double bx = x[jb][0] - x[ja][0];
				double by = x[jb][1] - x[ja][1];
				double bz = x[jb][2] - x[ja][2];
				double rab_sq = bx*bx + by*by + bz*bz;

				if (rab_sq < cut_3b_sq)
				{
					adj_3b[(size_t)a*nword + b/64] |= 1ULL << (b%64);
					adj_3b[(size_t)b*nword + a/64] |= 1ULL << (a%64);
				}
				if (rab_sq < cut_4b_sq)
				{
					adj_4b[(size_t)a*nword + b/64] |= 1ULL << (b%64);
					adj_4b[(size_t)b*nword + a/64] |= 1ULL << (a%64);
				}
			}
		}

		// Step 3: triangles (i,a,b) and tetrahedra (i,a,b,c) with a < b < c in the ownership order.
		// Each cluster is produced exactly once, by its atom with the lowest key.

		for (int a = 0; a < nf; a++)
		{
			for (int b = a+1; b < nf; b++)
			{
				// Read bit b of row a: are a and b within the cutoff of each other?
				bool edge_3b = (adj_3b[(size_t)a*nword + b/64] >> (b%64)) & 1ULL;
				bool edge_4b = (adj_4b[(size_t)a*nword + b/64] >> (b%64)) & 1ULL;

				// Triangle: all three pairs (i,a), (i,b), (a,b) within the padded 3-body cutoff
				if (in_3b[a] && in_3b[b] && edge_3b)
				{
					tmp_3mer[0] = i;
					tmp_3mer[1] = forward[a].second;
					tmp_3mer[2] = forward[b].second;
					neighborlist_3mers.push_back(tmp_3mer);
				}

				if (!do_4b || !(in_4b[a] && in_4b[b] && edge_4b))
					continue;

				// Fourth atoms: neighbors after b that are within the 4-body cutoff of both a and b
				//
				// One AND per 64 candidates gives the common neighbors of a and b. In the word that
				// contains b, the bits up to and including b are masked off so that c > b. The set
				// bits are read with count-trailing-zeros and cleared one at a time
				// (bits &= bits - 1 clears the lowest set bit).

				for (int w = b/64; w < nword; w++)
				{
					unsigned long long bits = adj_4b[(size_t)a*nword + w] & adj_4b[(size_t)b*nword + w];

					if (w == b/64)
						bits &= (b%64 == 63) ? 0ULL : (~0ULL << (b%64 + 1));

					while (bits)
					{
						int c = w*64 + __builtin_ctzll(bits);
						bits &= bits - 1;

						// c is within the cutoff of a and of b (from the bitsets); it must also be within the cutoff
						// of i
						if (!in_4b[c])
							continue;

						tmp_4mer[0] = i;
						tmp_4mer[1] = forward[a].second;
						tmp_4mer[2] = forward[b].second;
						tmp_4mer[3] = forward[c].second;
						neighborlist_4mers.push_back(tmp_4mer);
					}
				}
			}
		}
	}

	// The choice between this enumeration and build_mb_neighlists must be the same on every rank:
	// mixing them double-counts or drops clusters that span rank boundaries

	int any_self_image = 0;

	MPI_Allreduce(&self_image, &any_self_image, 1, MPI_INT, MPI_MAX, world);

	if (any_self_image)
	{
		neighborlist_3mers.clear();
		neighborlist_4mers.clear();

		if ((comm->me == 0) && !path_warned_self_image)
			std::cout << "chimesFF: pathchimes cluster lists fall back to the default loops (box smaller than twice the padded many-body cutoff)" << std::endl;

		path_warned_self_image = true;

		return false;
	}

	return true;
}

// ---------------------------------------------------------------------------------------------
// Pair registry
// ---------------------------------------------------------------------------------------------
// A pair that occurs in 100 clusters gets one index, one distance, one pair vector and one
// entry in the basis cache. The registry is the map from (atom, atom) to that index.
void PairCHIMES::build_path_pair_registry()
{
	// Give every distinct atom pair of the 3- and 4-body neighbor lists an index, and record for each
	// cluster slot its pair index and whether the slot runs against the stored (i < j) direction.
	// Called whenever the many-body neighbor lists are rebuilt.
	//
	// Stored value for a slot: 2*(pair index) + direction bit. The pair index addresses the pair
	// cache and the arrays path_pair_i/j/r/dr. The direction bit is 1 if the slot's atoms
	// (u,v) are stored as (v,u); the tree-sweep path uses it for the sign of the force. The
	// reuse kernels use only the pair index (">> 1") because they convert dE/dr to forces per
	// stored pair.

	path_pair_i.clear();
	path_pair_j.clear();
	path_3mer_pair_idx.resize(3*neighborlist_3mers.size());
	path_4mer_pair_idx.resize(6*neighborlist_4mers.size());

	// The pairs are looked up in a flat open-addressing hash table (linear probing, power-of-two
	// size, grown at half load) rather than a node-based map, which allocates per entry

	// nall = owned plus ghost atoms; i*nall + j (i < j) is a unique non-negative key for a pair.
	// The initial capacity is a power of two and at least 8 slots per atom.
	long long nall     = atom->nlocal + atom->nghost;
	size_t    capacity = 1024;

	while (capacity < 8 * (size_t)nall)
		capacity <<= 1;

	path_registry_keys.assign(capacity, -1);
	path_registry_vals.resize(capacity);

	// Position of a key in the table: its own slot if present, otherwise the first empty slot
	// of its probe sequence. Empty slots hold -1; keys are non-negative.

	auto table_slot = [&](long long key) -> size_t
	{
		// Fibonacci hash of the key, reduced to the table size with a bit mask (capacity is a power
		// of two). On a collision, try the next slot (linear probing).
		size_t h = (size_t)((unsigned long long)key * 0x9E3779B97F4A7C15ULL) & (capacity - 1);

		while ((path_registry_keys[h] >= 0) && (path_registry_keys[h] != key))
			h = (h + 1) & (capacity - 1);

		return h;
	};

	// Double the table and insert the existing entries again

	auto grow_table = [&]()
	{
		std::vector<long long> old_keys(path_registry_keys);
		std::vector<int>       old_vals(path_registry_vals);

		capacity <<= 1;

		path_registry_keys.assign(capacity, -1);
		path_registry_vals.resize(capacity);

		for (size_t t = 0; t < old_keys.size(); t++)
		{
			if (old_keys[t] < 0)
				continue;

			size_t h = table_slot(old_keys[t]);

			path_registry_keys[h] = old_keys[t];
			path_registry_vals[h] = old_vals[t];
		}
	};

	// Index of the pair (u,v), which is created if the pair is new. Local atom indices
	// (owned and ghost) identify the pair; they are valid until the next reneighboring, which
	// is when this function runs again.

	auto register_pair = [&](int u, int v) -> int
	{
		int       i   = (u < v) ? u : v;
		int       j   = (u < v) ? v : u;
		long long key = (long long)i*nall + j;
		size_t    h   = table_slot(key);
		int       idx;

		if (path_registry_keys[h] == key)
			idx = path_registry_vals[h];
		else
		{
			idx = path_pair_i.size();

			path_registry_keys[h] = key;
			path_registry_vals[h] = idx;
			path_pair_i.push_back(i);
			path_pair_j.push_back(j);

			if (2 * path_pair_i.size() > capacity)
				grow_table();
		}

		// Pack the pair index and the direction bit into one integer
		return 2*idx + ((u < v) ? 0 : 1);
	};

	for (int c = 0; c < neighborlist_3mers.size(); c++)
	{
		const std::vector<int> & atoms = neighborlist_3mers[c];

		path_3mer_pair_idx[3*c+0] = register_pair(atoms[0], atoms[1]);	// ij
		path_3mer_pair_idx[3*c+1] = register_pair(atoms[0], atoms[2]);	// ik
		path_3mer_pair_idx[3*c+2] = register_pair(atoms[1], atoms[2]);	// jk
	}

	for (int c = 0; c < neighborlist_4mers.size(); c++)
	{
		const std::vector<int> & atoms = neighborlist_4mers[c];

		path_4mer_pair_idx[6*c+0] = register_pair(atoms[0], atoms[1]);	// ij
		path_4mer_pair_idx[6*c+1] = register_pair(atoms[0], atoms[2]);	// ik
		path_4mer_pair_idx[6*c+2] = register_pair(atoms[0], atoms[3]);	// il
		path_4mer_pair_idx[6*c+3] = register_pair(atoms[1], atoms[2]);	// jk
		path_4mer_pair_idx[6*c+4] = register_pair(atoms[1], atoms[3]);	// jl
		path_4mer_pair_idx[6*c+5] = register_pair(atoms[2], atoms[3]);	// kl
	}

	// Per-pair distance and distance vector (filled every step in compute()) and the polynomial
	// cache of the calculator, all sized for the new number of pairs

	path_pair_r .resize(path_pair_i.size());
	path_pair_dr.resize(CHDIM*path_pair_i.size());

	chimes_calculator.path_resize_cache(path_pair_i.size());
}

// ---------------------------------------------------------------------------------------------
// 1- and 2-body terms
// ---------------------------------------------------------------------------------------------
void PairCHIMES::compute_path_2B()
{
	// 1- and 2-body forces, energy and virial. The pairs are those of the 2-body loop of compute():
	// i local, tag[j] > tag[i]. Pairs of one pair type are collected and evaluated path_lanes at a
	// time by chimesFF::path_compute_2B_batch, which returns the energy and dE/dr of each pair;
	// forces and stress follow from dE/dr and the pair vector, as in chimesFF::compute_2B. Pairs in
	// the penalty region or below the inner cutoff go to compute_2B one at a time.

	const int lanes    = chimesFF::path_lanes;
	const int natmtyps = chimes_calculator.natmtyps;

	double **x    = atom->x;
	double **f    = atom->f;
	int     *type = atom->type;
	tagint  *tag  = atom->tag;

	int   inum       = list->inum;
	int  *ilist      = list->ilist;
	int  *numneigh   = list->numneigh;
	int **firstneigh = list->firstneigh;

	// Per-atom energy or virial tallies need one ev_tally_mb call per pair; otherwise the summed
	// energy and virial are tallied once at the end

	const bool per_pair_tally = evflag && (eflag_atom || vflag_atom);
	const bool need_stress    = evflag && vflag_either;

	std::vector<double> stensor(6);
	int    atmidxlst[6][2] = {{0,0},{0,0},{0,0},{0,0},{0,0},{0,0}};
	// Work variables. stensor/atmidxlst are the arguments of ev_tally_mb; the *_sum variables
	// collect energy and virial when no per-atom tally is requested.
	double energy_1b_sum = 0.0;
	double energy_sum    = 0.0;
	double stress_sum[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
	double batch_energy[chimesFF::path_lanes];
	double batch_deriv[chimesFF::path_lanes];

	chimes2BTmp chimes_2btmp(chimes_calculator.poly_orders[0]);

	const int npairtyps = path_2b_batch_count.size();

	for (int p = 0; p < npairtyps; p++)
		path_2b_batch_count[p] = 0;

	// Evaluate the waiting pairs of pair type p (at most "lanes") and apply their forces and
	// tallies. Called when a buffer is full and once per pair type at the end.

	auto sweep_batch = [&](int p)
	{
		const int     npairs = path_2b_batch_count[p];
		const int    *atoms  = &path_2b_batch_atoms[p*lanes*2];
		const double *r      = &path_2b_batch_r[p*lanes];
		const double *drs    = &path_2b_batch_dr[p*lanes*CHDIM];

		chimes_calculator.path_compute_2B_batch(p, npairs, r, batch_energy, batch_deriv);

		for (int w = 0; w < npairs; w++)
		{
			const int     i       = atoms[2*w];
			const int     j       = atoms[2*w+1];
			const double *dr      = &drs[CHDIM*w];
			const double  fscalar = batch_deriv[w] / r[w];

			// dr = x_j - x_i. The force on j is -dE/dr * dr/r and the force on i is the opposite.

			for (int idx = 0; idx < CHDIM; idx++)
			{
				f[i][idx] += fscalar * dr[idx];
				f[j][idx] -= fscalar * dr[idx];
			}

			if (!evflag)
				continue;

			// Virial contribution of the pair: -(dE/dr) dr_a dr_b / r, the same expression as in
			// chimesFF::compute_2B

			if (per_pair_tally)
			{
				std::fill(stensor.begin(), stensor.end(), 0.0);
				path_add_virial(stensor.data(), fscalar, dr);

				atmidxlst[0][0] = i;
				atmidxlst[0][1] = j;

				ev_tally_mb(2, 1, atmidxlst, batch_energy[w], stensor);
			}
			else
			{
				energy_sum += batch_energy[w];

				if (need_stress)
					path_add_virial(stress_sum, fscalar, dr);
			}
		}

		path_2b_batch_count[p] = 0;
	};

	for (int ii = 0; ii < inum; ii++)
	{
		const int i     = ilist[ii];
		const int ityp  = chimes_type[type[i]-1];

		if (ityp < 0)
			continue;

		const tagint itag = tag[i];

		// Single-atom energy

		if (evflag)
		{
			double energy = 0.0;

			chimes_calculator.compute_1B(ityp, energy);

			if (per_pair_tally)
			{
				atmidxlst[0][0] = i;
				ev_tally_mb(1, 0, atmidxlst, energy, stensor);
			}
			else
				energy_1b_sum += energy;
		}

		const int   *jlist = firstneigh[i];
		const int    jnum  = numneigh[i];
		const double xi = x[i][0], yi = x[i][1], zi = x[i][2];
		const int   *pair_type_i = &path_2b_pair_type[ityp*natmtyps];

		for (int jj = 0; jj < jnum; jj++)
		{
			const int j = jlist[jj] & NEIGHMASK;

			if (tag[j] <= itag)	// each pair once: a full neighbor list was requested
				continue;

			const int jtyp = chimes_type[type[j]-1];

			if (jtyp < 0)
				continue;

			// p = ChIMES pair type of (i,j); it selects the cutoffs and the batch buffer
			const int    p     = pair_type_i[jtyp];
			const double outer = path_2b_outer[p];
			const double dx    = x[j][0] - xi;
			const double dy    = x[j][1] - yi;
			const double dz    = x[j][2] - zi;
			const double rsq   = dx*dx + dy*dy + dz*dz;

			// Most neighbors are beyond the 2-body cutoff (the neighbor list is built for the
			// largest cutoff plus skin); they are rejected before the square root is taken

			if (rsq >= outer*outer*(1.0 + 1.0e-12))	// surely beyond the cutoff; the exact test follows
				continue;

			const double dist = sqrt(rsq);

			if (dist >= outer)
				continue;

			// Above batch_min (with a small margin) the pair has no penalty term and the normal
			// polynomial form, so it can wait in the batch buffer of its pair type

			if (dist > path_2b_batch_min[p] + 1.0e-9)
			{
				const int w = path_2b_batch_count[p]++;

				path_2b_batch_atoms[(p*lanes + w)*2]         = i;
				path_2b_batch_atoms[(p*lanes + w)*2 + 1]     = j;
				path_2b_batch_r    [p*lanes + w]             = dist;
				path_2b_batch_dr   [(p*lanes + w)*CHDIM]     = dx;
				path_2b_batch_dr   [(p*lanes + w)*CHDIM + 1] = dy;
				path_2b_batch_dr   [(p*lanes + w)*CHDIM + 2] = dz;

				// Buffer full: evaluate these "lanes" pairs now
				if (w + 1 == lanes)
					sweep_batch(p);
			}
			else
			{
				// Penalty region or below the inner cutoff: compute_2B (updates badness, prints its warnings)

				double energy = 0.0;

				dr[0] = dx;
				dr[1] = dy;
				dr[2] = dz;

				typ_idxs_2b[0] = ityp;
				typ_idxs_2b[1] = jtyp;

				std::fill(force_2b.begin(), force_2b.end(), 0.0);
				std::fill(stensor.begin(), stensor.end(), 0.0);

				chimes_calculator.compute_2B(dist, dr, typ_idxs_2b, force_2b, stensor, energy, chimes_2btmp);

				for (int idx = 0; idx < CHDIM; idx++)
				{
					f[i][idx] += force_2b[0*CHDIM+idx];
					f[j][idx] += force_2b[1*CHDIM+idx];
				}

				atmidxlst[0][0] = i;
				atmidxlst[0][1] = j;

				if (evflag)
					ev_tally_mb(2, 1, atmidxlst, energy, stensor);
			}
		}
	}

	// Partly filled buffers

	for (int p = 0; p < npairtyps; p++)
		if (path_2b_batch_count[p] > 0)
			sweep_batch(p);

	// Global-only tallies: one call each for the summed 1-body energy and the summed 2-body energy
	// and virial (atmidxlst is not used)

	if (evflag && !per_pair_tally)
	{
		atmidxlst[0][0] = 0;
		atmidxlst[0][1] = 0;

		std::fill(stensor.begin(), stensor.end(), 0.0);

		ev_tally_mb(1, 0, atmidxlst, energy_1b_sum, stensor);

		for (int k = 0; k < 6; k++)
			stensor[k] = stress_sum[k];

		ev_tally_mb(2, 1, atmidxlst, energy_sum, stensor);
	}
}

// ---------------------------------------------------------------------------------------------
// 3-body term by pair-level reuse
// ---------------------------------------------------------------------------------------------
void PairCHIMES::build_path_3B_order()
{
	// Cluster key and slot pair indices of every triangle for chimesFF::path_compute_3B_reuse, in
	// list order. The kernel rebuilds its pair matrices when the (i,j) pair or the key changes, so in
	// a model with several atom types the triangles of each run of equal (i,j) are grouped by the
	// type of k. Called when the lists are rebuilt.

	const int ntriangles = neighborlist_3mers.size();
	const int natmtyps   = chimes_calculator.natmtyps;
	int      *type       = atom->type;

	path_3b_keys .resize(ntriangles);
	path_3b_pairs.resize(3*(size_t)ntriangles);

	if (natmtyps == 1)
	{
		// One cluster type: list order as it is

		path_3b_keys.assign(ntriangles, 0);

		// ">> 1" drops the direction bit and leaves the pair index
		for (size_t s = 0; s < 3*(size_t)ntriangles; s++)
			path_3b_pairs[s] = path_3mer_pair_idx[s] >> 1;

		return;
	}

	// Several atom types. The list is already grouped by (i,j): the list builders emit all
	// triangles of a pair consecutively. Within each (i,j) run the triangles are copied once per
	// type of atom k, which makes the triangles of one key consecutive without a sort.

	int typ_idxs[3];
	int run_begin = 0;
	int dest      = 0;

	while (run_begin < ntriangles)
	{
		// Slot 0 holds 2*(pair index of ij) + direction, the same for the whole run

		int run_end = run_begin + 1;

		while ((run_end < ntriangles) && (path_3mer_pair_idx[3*run_end] == path_3mer_pair_idx[3*run_begin]))
			run_end++;

		for (int ktyp = 0; ktyp < natmtyps; ktyp++)
		{
			for (int c = run_begin; c < run_end; c++)
			{
				const int *atoms = neighborlist_3mers[c].data();

				if (chimes_type[type[atoms[2]]-1] != ktyp)
					continue;

				for (int a = 0; a < 3; a++)
					typ_idxs[a] = chimes_type[type[atoms[a]]-1];

				path_3b_keys[dest] = chimes_calculator.path_cluster_key(3, typ_idxs);

				for (int s = 0; s < 3; s++)
					path_3b_pairs[3*(size_t)dest + s] = path_3mer_pair_idx[3*c + s] >> 1;

				dest++;
			}
		}

		run_begin = run_end;
	}

	path_3b_keys .resize(dest);	// equal to ntriangles unless an atom has no ChIMES type
	path_3b_pairs.resize(3*(size_t)dest);
}

void PairCHIMES::compute_path_3B_reuse()
{
	// 3-body forces, energy and virial by pair-level reuse (chimesFF::path_compute_3B_reuse), with
	// the triangles as prepared by build_path_3B_order. dE/dr is accumulated per pair and turned
	// into forces and virial once per pair. Only global energy and virial tallies are made; see
	// compute() for the per-atom case.

	// dE/dr of every registered pair, summed over all triangles that contain the pair

	path_pair_deriv.assign(path_pair_i.size(), 0.0);

	double energy = 0.0;

	chimes_calculator.path_compute_3B_reuse(path_3b_keys.size(), path_3b_keys.data(), path_3b_pairs.data(), path_pair_deriv.data(), energy);

	double stress[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

	path_apply_pair_deriv(stress);

	// One tally call with the summed energy and virial. ev_tally_mb uses the atom list only for
	// per-atom tallies, which are not requested on the steps that reach this function, so the
	// atoms of the first triangle are passed as a valid placeholder.

	if (evflag && !neighborlist_3mers.empty())
	{
		int        atmidxlst[6][2] = {{0,0},{0,0},{0,0},{0,0},{0,0},{0,0}};
		const int *atoms = neighborlist_3mers[0].data();

		atmidxlst[0][0] = atoms[0];
		atmidxlst[0][1] = atoms[1];
		atmidxlst[1][0] = atoms[0];
		atmidxlst[1][1] = atoms[2];
		atmidxlst[2][0] = atoms[1];
		atmidxlst[2][1] = atoms[2];

		std::vector<double> stensor(stress, stress + 6);

		ev_tally_mb(3, 3, atmidxlst, energy, stensor);
	}
}

// ---------------------------------------------------------------------------------------------
// Forces and virial from dE/dr accumulated per pair (used by both reuse kernels)
// ---------------------------------------------------------------------------------------------
void PairCHIMES::path_apply_pair_deriv(double *stress)
{
	// path_pair_deriv[p] holds dE/dr of registered pair p, summed over all clusters that contain
	// the pair. One force update per pair instead of one per pair per cluster. dr is the stored
	// vector from path_pair_i to path_pair_j, so no direction bit is needed here. Pairs that
	// received nothing (beyond the cutoffs) are skipped. The virial is added to stress[0..5].

	double **f = atom->f;

	const int npairs_registered = path_pair_i.size();

	for (int p = 0; p < npairs_registered; p++)
	{
		double deriv = path_pair_deriv[p];

		if (deriv == 0.0)
			continue;

		int     i       = path_pair_i[p];
		int     j       = path_pair_j[p];
		double *dr      = &path_pair_dr[CHDIM*p];
		double  fscalar = deriv / path_pair_r[p];

		for (int idx = 0; idx < CHDIM; idx++)
		{
			f[i][idx] += fscalar * dr[idx];
			f[j][idx] -= fscalar * dr[idx];
		}

		path_add_virial(stress, fscalar, dr);
	}
}

// ---------------------------------------------------------------------------------------------
// 3- or 4-body term by the tree sweep (fallback of the reuse kernels, and the path used on
// steps with per-atom tallies)
// ---------------------------------------------------------------------------------------------
void PairCHIMES::compute_path(int nbody)
{
	// 3- or 4-body forces, energy and virial from the pair cache. Each cluster returns its energy and
	// dE/dr for every slot; the forces and stress of a slot follow from dE/dr and the pair vector,
	// as in chimesFF::compute_3B/compute_4B.

	const int   npairs         = (nbody == 3) ? 3 : 6;
	const int (*slot_atoms)[2] = (nbody == 3) ? chimes_path_slot_atoms_3b : chimes_path_slot_atoms_4b;

	const std::vector<std::vector<int> > & clusters         = (nbody == 3) ? neighborlist_3mers : neighborlist_4mers;
	const int                            * cluster_pair_idx = (nbody == 3) ? path_3mer_pair_idx.data() : path_4mer_pair_idx.data();

	double **f    = atom->f;
	int     *type = atom->type;

	// Per-atom energy or virial tallies need one ev_tally_mb call per cluster; otherwise the summed
	// energy and virial are tallied once at the end

	bool per_cluster_tally = evflag && (eflag_atom || vflag_atom);

	std::vector<double> stensor(6);
	int    atmidxlst[6][2];
	int    typ_idxs[4];
	int    pair_idxs[6];
	double deriv[6];
	double energy;
	double energy_sum = 0.0;
	double stress_sum[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

	// Forces and stress of each slot of one evaluated cluster from its dE/dr, then the tallies

	// c = index of the cluster in the neighbor list; deriv[s] = dE/dr of slot s
	auto apply_cluster = [&](int c, double energy, const double *deriv)
	{
		const int *atoms = clusters[c].data();

		double stress[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

		for (int s = 0; s < npairs; s++)
		{
			int     p       = cluster_pair_idx[npairs*c + s] >> 1;
			double  sign    = (cluster_pair_idx[npairs*c + s] & 1) ? -1.0 : 1.0;	// slot runs against the stored direction
			double *dr      = &path_pair_dr[CHDIM*p];
			double  fscalar = deriv[s] / path_pair_r[p];
			int     u       = atoms[slot_atoms[s][0]];
			int     v       = atoms[slot_atoms[s][1]];

			// dr is stored from the lower to the higher local index; sign turns it into the
			// vector from u to v. The stress is quadratic in dr and needs no sign.

			for (int idx = 0; idx < CHDIM; idx++)
			{
				f[u][idx] += sign * fscalar * dr[idx];
				f[v][idx] -= sign * fscalar * dr[idx];
			}

			path_add_virial(stress, fscalar, dr);
		}

		if (per_cluster_tally)
		{
			for (int s = 0; s < npairs; s++)
			{
				atmidxlst[s][0] = atoms[slot_atoms[s][0]];
				atmidxlst[s][1] = atoms[slot_atoms[s][1]];
			}

			for (int k = 0; k < 6; k++)
				stensor[k] = stress[k];

			ev_tally_mb(nbody, npairs, atmidxlst, energy, stensor);
		}
		else
		{
			energy_sum += energy;

			for (int k = 0; k < 6; k++)
				stress_sum[k] += stress[k];
		}
	};

	if (path_simd)
	{
		// Active clusters are collected per cluster key and swept path_lanes at a time

		const int lanes = chimesFF::path_lanes;
		const int nkeys = chimes_calculator.path_ncluster_keys(nbody);

		if (path_batches.size() < nkeys)
			path_batches.resize(nkeys);

		for (int k = 0; k < nkeys; k++)
			path_batches[k].clear();

		int    batch_pair_idxs[chimesFF::path_lanes * 6];
		double batch_energy[chimesFF::path_lanes];
		double batch_deriv[chimesFF::path_lanes * 6];

		// Evaluate the waiting clusters of one key (at most "lanes") in one tree sweep, then
		// apply forces and tallies cluster by cluster

		auto sweep_batch = [&](int key)
		{
			std::vector<int> & batch = path_batches[key];
			int nclusters = batch.size();

			for (int w = 0; w < nclusters; w++)
				for (int s = 0; s < npairs; s++)
					batch_pair_idxs[w*npairs + s] = cluster_pair_idx[npairs*batch[w] + s] >> 1;

			chimes_calculator.path_compute_batch(nbody, key, batch_pair_idxs, nclusters, batch_energy, batch_deriv);

			for (int w = 0; w < nclusters; w++)
				apply_cluster(batch[w], batch_energy[w], &batch_deriv[w*npairs]);

			batch.clear();
		};

		for (int c = 0; c < clusters.size(); c++)
		{
			const int *atoms = clusters[c].data();

			for (int a = 0; a < nbody; a++)
				typ_idxs[a] = chimes_type[type[atoms[a]]-1];

			for (int s = 0; s < npairs; s++)
				pair_idxs[s] = cluster_pair_idx[npairs*c + s] >> 1;

			int key = chimes_calculator.path_cluster_key(nbody, typ_idxs);

			// Clusters with a pair beyond its cutoff are dropped here, so every lane of a batch
			// holds a cluster that interacts

			if (!chimes_calculator.path_cluster_active(nbody, key, pair_idxs))
				continue;

			path_batches[key].push_back(c);

			// A full batch of this cluster type: sweep it now
			if (path_batches[key].size() == lanes)
				sweep_batch(key);
		}

		// Remaining partly filled batches, one per cluster type
		for (int k = 0; k < nkeys; k++)
			if (!path_batches[k].empty())
				sweep_batch(k);
	}
	else
	{
		// "nosimd": one scalar tree sweep per cluster; returns false for an inactive cluster

		for (int c = 0; c < clusters.size(); c++)
		{
			const int *atoms = clusters[c].data();

			for (int a = 0; a < nbody; a++)
				typ_idxs[a] = chimes_type[type[atoms[a]]-1];

			for (int s = 0; s < npairs; s++)
				pair_idxs[s] = cluster_pair_idx[npairs*c + s] >> 1;

			int key = chimes_calculator.path_cluster_key(nbody, typ_idxs);

			if (chimes_calculator.path_compute_cluster(nbody, key, pair_idxs, energy, deriv))
				apply_cluster(c, energy, deriv);
		}
	}

	// Global-only tallies: one call carries the summed energy and virial (atmidxlst is not used)

	if (evflag && !per_cluster_tally && !clusters.empty())
	{
		const int *atoms = clusters[0].data();

		for (int s = 0; s < npairs; s++)
		{
			atmidxlst[s][0] = atoms[slot_atoms[s][0]];
			atmidxlst[s][1] = atoms[slot_atoms[s][1]];
		}

		for (int k = 0; k < 6; k++)
			stensor[k] = stress_sum[k];

		ev_tally_mb(nbody, npairs, atmidxlst, energy_sum, stensor);
	}
}

// ---------------------------------------------------------------------------------------------
// 4-body term by hierarchical reuse
// ---------------------------------------------------------------------------------------------
void PairCHIMES::compute_path_4B_reuse()
{
	// 4-body forces, energy and virial by hierarchical reuse (chimesFF::path_compute_4B_reuse).
	// Active clusters are grouped by type key in list order, so the (i,j) and (i,j,k) runs of each
	// key stay contiguous; dE/dr is accumulated per pair and turned into forces and virial once per
	// pair. Only global energy and virial tallies are made; see compute() for the per-atom case.

	int *type = atom->type;

	const int nkeys = chimes_calculator.path_ncluster_keys(4);

	path_pair_deriv.assign(path_pair_i.size(), 0.0);

	if (path_batches.size() < nkeys)
		path_batches.resize(nkeys);

	for (int k = 0; k < nkeys; k++)
		path_batches[k].clear();

	int typ_idxs[4];
	int pair_idxs[6];

	// Step 1: keep the tetrahedra whose six pairs are all inside their cutoffs, one list per
	// type key. The neighbor list is ordered by (i, j, k, l), and appending in list order keeps
	// that order inside each key, which is the order the kernel needs to find its runs.

	for (int c = 0; c < neighborlist_4mers.size(); c++)
	{
		const int *atoms = neighborlist_4mers[c].data();

		for (int a = 0; a < 4; a++)
			typ_idxs[a] = chimes_type[type[atoms[a]]-1];

		for (int s = 0; s < 6; s++)
			pair_idxs[s] = path_4mer_pair_idx[6*c + s] >> 1;

		int key = chimes_calculator.path_cluster_key(4, typ_idxs);

		if (chimes_calculator.path_cluster_active(4, key, pair_idxs))
			path_batches[key].push_back(c);
	}

	double energy = 0.0;

	for (int key = 0; key < nkeys; key++)
	{
		const std::vector<int> & clusters  = path_batches[key];
		const int                nclusters = clusters.size();

		if (nclusters == 0)
			continue;

		// Step 2: flat arrays of the atoms and pair indices of this key's tetrahedra, then one
		// kernel call for the key. The kernel adds to energy and to path_pair_deriv.

		path_4b_atoms    .resize(4*nclusters);
		path_4b_pair_idxs.resize(6*nclusters);

		for (int w = 0; w < nclusters; w++)
		{
			const int *atoms = neighborlist_4mers[clusters[w]].data();

			for (int a = 0; a < 4; a++)
				path_4b_atoms[4*w + a] = atoms[a];

			for (int s = 0; s < 6; s++)
				path_4b_pair_idxs[6*w + s] = path_4mer_pair_idx[6*clusters[w] + s] >> 1;
		}

		chimes_calculator.path_compute_4B_reuse(key, nclusters, path_4b_atoms.data(), path_4b_pair_idxs.data(), path_pair_deriv.data(), energy);
	}

	// Step 3: forces and virial, once per pair, from the accumulated dE/dr

	double stress[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

	path_apply_pair_deriv(stress);

	// One tally call with the summed energy and virial (atom list is a placeholder, as in
	// compute_path_3B_reuse)

	if (evflag && !neighborlist_4mers.empty())
	{
		int        atmidxlst[6][2];
		const int *atoms = neighborlist_4mers[0].data();

		for (int s = 0; s < 6; s++)
		{
			atmidxlst[s][0] = atoms[chimes_path_slot_atoms_4b[s][0]];
			atmidxlst[s][1] = atoms[chimes_path_slot_atoms_4b[s][1]];
		}

		std::vector<double> stensor(stress, stress + 6);

		ev_tally_mb(4, 6, atmidxlst, energy, stensor);
	}
}

#endif

void PairCHIMES::set_chimes_type()
{
	if(comm->me == 0)
		std::cout << "Attempting to match LAMMPS and ChIMES atom types by comparing masses. Looking for matches within a tolerance of 1e-3." << std::endl;
	int nmatches = 0;

	chimes_type.assign(atom->ntypes, -1);

	for (int i=1; i<= atom->ntypes; i++) // Lammps indexing starts at 1
	{
		bool matched = false;
		for (int j=0; j<chimes_calculator.natmtyps; j++) // ChIMES indexing starts at 0
		{
			if (comm->me == 0)
				std::cout << "LAMMPS atom type idx: " << i << " LAMMPS mass: " << atom->mass[i] << " ; " << "ChIMES atom type idx: " << j << " ChIMES mass: " << chimes_calculator.masses[j] << " ... status: " << std::endl;
			if (abs(atom->mass[i] - chimes_calculator.masses[j]) < 1e-3) // Masses should match to at least 3 decimal places
			{
				chimes_type[i-1] = j;
				nmatches++;
				matched = true;
				if(comm->me == 0)
					std::cout << "Match" << std::endl;
				break;
			}
		}
		if (!matched && comm->me == 0)
			std::cout << "No match" << std::endl;
	}

	if (nmatches == 0 && comm->me == 0)
	{
		std::cout << "ERROR: No element matches found between LAMMPS data file and ChIMES parameter file!" << std::endl;
		std::cout << "       Either check your atom masses or do not request ChIMES interactions" << std::endl;
		exit(0);
	}
	else if (nmatches < atom->ntypes && comm->me == 0)
	{
		// Commented out to allow for hybrid/overlay pair style. For example, combining ChIMES description for carbon 
		// with LJ description of Ar for simulations of carbon nanoparticles in an argon bath
		//std::cout << "ERROR: LAMMPS coordinate file has " << atom->ntypes << " atom type masses" << std::endl; 
		//std::cout << "       but only found " << nmatches << " matches with the ChIMES parameter file." << std::endl;
		//exit(0);
 
		std::cout << "WARNING: LAMMPS coordinate file has " << atom->ntypes << " atom type masses" << std::endl;
		std::cout << "       but only found " << nmatches << " matches with the ChIMES parameter file." << std::endl;
		std::cout << "       Will not use ChIMES to evaluate interactions related to unmatched atom types!" << std::endl;
	}
}
							
void PairCHIMES::write_restart(){}			
void PairCHIMES::read_restart(){}				
void PairCHIMES::write_restart_settings(){}		
void PairCHIMES::read_restart_settings(){}	
void PairCHIMES::single(){}					
