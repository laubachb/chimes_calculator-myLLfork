
.. _etc:

ChIMES in LAMMPS
=============================================

We are currently working toward ChIMES calculator implementation in `LAMMPS <https://lammps.sandia.gov>`_ as a USER package. In the interim, we have provided a capability for compiling the `stable_29Aug2024_update1 <https://github.com/lammps/lammps.git build/>`_ version of LAMMPS with ChIMES as a pairstyle in this package.



Quick start
^^^^^^^^^^^^^^^^

.. Note ::

    To compile LAMMPS with ChIMES, you must have C++11 and MPI compilers avillable. As with installation of the ChIMES Calculator itself, if you are on a HPC using module files, you may need to load them first. Module files are already configured for a handful of HPC - inspect the contents of modfiles to see if yours is listed. If it is (e.g., LLNL-LC.mod), execute ``export hosttype=LLNL-LC`` Otherwise, load the appropriate modules by hand before running the install script.

    Note that Intel oneapi compilers (which are now free) can be used to properly configure your enviroment for all Intel capabilities (e.g., icc, mpiicpc, mkl, etc.) - simply locate and execute the setvars.sh script within your Intel installation.



Navigate to ``etc/lmp`` and execute  ``./install.sh`` to install. Once complete, the installation can be tested by navigating to ``etc/lmp/tests`` and either running the entire test suite via ``./run_tests.sh``, which takes roughly 15 minutes, or running an individual test by entering an example folder and executing ``../../exe/lmp_mpi_chimes -i in.lammps``. 

The install script compiles with LAMMPS packages ``manybody`` and ``extra-pair``. Additional packages can be included by adding appropriate commands to the ``etc/lmp/install.sh`` script. For example, to add the MOLECULE package, one would add the line highlighted in yellow below:


.. code-block :: 
    :lineno-start: 114
    :emphasize-lines: 6
    
    # Compile
    
    cd build/${lammps}/src
    make yes-manybody
    make yes-extra-pair
    make yes-molecule
    make -j 4 mpi_chimes
    cd -

    


.. Tip ::

    Additional flags can be specified during installation to enable features such as model tabulation (``./install.sh TABULATION``, ``TABULATION_PROF`` or ``BOTH``) and configuration fingerprint generation (``./install.sh FINGERPRINT``). For more details, see :ref:`tabulation` and the :ref:`utils` page.
    

Running
^^^^^^^^^^^^^^^^

To run a simulation using ChIMES parameters, a block like the following is needed in the main LAMMPS input file (i.e. ``in.lammps``):

.. code-block:: text

    pair_style	chimesFF
    pair_coeff	* *   some_standard_chimes_parameter_file.txt 

Note that the following must also be set in the main LAMMPS input file, to use ChIMES:

.. code-block:: text

    units       real		
    newton      on 		
    atom_style  atomic		
    atom_modify sort 0 0.0	

**Important Considerations:**

Atom Type Mass Matching
"""""""""""""""""""""

The element masses defined in the ChIMES parameter file must match the masses defined in the LAMMPS data file. The matching is done by comparing masses to within 0.001 atomic mass units. The order of atom types in the files does not matter - only the mass values need to match.

For example, if your ChIMES parameter file defines elements with masses 12.011 and 15.999, then your LAMMPS data file must have atom types with matching masses, regardless of the order they appear in the files.

**ChIMES Parameter File Example:**
The parameter file defines atom types with specific masses:

.. code-block:: text

    ATOM TYPES: 2

    # TYPEIDX #     # ATM_TYP #     # ATMCHRG #     # ATMMASS #
    0               C               0               12.011
    1               O               0               15.999

**LAMMPS Data File Example:**
The data file must have atom types with matching masses (order doesn't matter):

.. code-block:: text
  
    2 atom types

    Masses

    1 12.0107  # C (matches ChIMES mass 12.011 within tolerance)
    2 15.9994  # O (matches ChIMES mass 15.999 within tolerance)

**Important:** If no mass matches are found between the ChIMES parameter file and LAMMPS data file, the simulation will terminate with an error, as ChIMES cannot be used for any interactions.

Hybrid Overlay Usage
"""""""""""""""""""

ChIMES can be used simultaneously with other potentials using LAMMPS ``hybrid/overlay`` pair style so that forces from each sub-style add together. The subsections below each use their own heading for a distinct overlay pattern.

ChIMES with MOMB and Lennard-Jones
++++++++++++++++++++++++++++++++++

Combine one ChIMES parameter file with MOMB (many-body van der Waals) and Lennard-Jones for different atom-type pairs.

.. code-block:: text

    pair_style      hybrid/overlay chimesFF momb 9.0 0.75 20.0 lj/cut 10.0
    pair_coeff      * * chimesFF ${param_file}
    pair_coeff      1 1 momb 0.0 1.0 1.0 418.26 2.904
    pair_coeff      1 2 lj/cut 0.25   3.5
    pair_coeff      2 2 lj/cut 0.25   3.5

Here ChIMES supplies the bonded / short-range ML-IAP description, while MOMB and ``lj/cut`` supply additional van der Waals channels as specified by the ``pair_coeff`` lines.

TurboChIMES multilayer (two ``chimesFF`` layers)
++++++++++++++++++++++++++++++++++++++++++++++++

A **multilayer (TurboChIMES)** fit from the Active Learning Driver and ChIMES LSQ produces **two** reduced parameter files—one per hyperparameter layer—typically named ``0params.txt.reduced`` and ``1params.txt.reduced`` by convention. The **0** file is the **short-ranged** layer (dense basis, smaller effective outer cutoffs in the fit); the **1** file is the **long-ranged** layer (sparser basis, smoother mid- to long-range behavior). Use **two** ``chimesFF`` entries in ``hybrid/overlay`` and assign each file to a different sub-style index.

.. code-block:: text

    pair_style      hybrid/overlay chimesFF for_fitting chimesFF for_fitting
    pair_coeff      * * chimesFF  1  0params.txt.reduced
    pair_coeff      * * chimesFF  2  1params.txt.reduced

The integer after ``chimesFF`` on each ``pair_coeff`` line selects which ``chimesFF`` instance in the ``pair_style`` list receives that file: **1** → short-range layer (**0params**), **2** → long-range layer (**1params**). For production runs (outside the LSQ fitting workflow), replace ``for_fitting`` with the appropriate keyword for your build, as for a single ``pair_style chimesFF`` run.

**Important:** Both parameter files must remain **consistent** with the same LAMMPS data file (atom typing, masses, and ``atom_style``) and with how the model was trained; only the split of resolution across range differs between the two files.

D2 dispersion correction (MOMB with ChIMES)
++++++++++++++++++++++++++++++++++++++++++++++

This pattern uses **hybrid ChIMES + MOMB** specifically to add **D2 dispersion correction** in LAMMPS. Whether to include MOMB and which parameters to use follow your ChIMES parameterization; do not add MOMB arbitrarily.

**Important:** When using MOMB with ChIMES, you must include the ``make yes-extra-pair`` command in the ``install.sh`` script when compiling LAMMPS to enable the MOMB potential support.

.. code-block:: text

    # Compile

    cd build/${lammps}/src
    make yes-manybody
    make yes-extra-pair

.. Warning::

    1. Implementation assumes outer cutoffs for (n+1)-body interactions are always :math:`\le` those for n-body interactions
    2. This capability is still under testing - please `let us know <https://groups.google.com/g/chimes_software>`_ if you observe strange behavior
    3. Assumes user wants single-atom energies to be added to the system energy. If you don't want to, zero the energy offsets in the parameter file


Compressed sparse fiber evaluation (pathchimes)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Installing with ``./install.sh PATHCHIMES`` (which adds ``-DCHIMES_PATH`` to the compiler flags) compiles in the PathChIMES evaluation of the 2-, 3- and 4-body ChIMES terms, an exact and faster reorganization of the default evaluation, selected at run time by the keyword ``pathchimes``. ``PATHCHIMES`` can be given alone or together with one of the other install options, in either order, for example ``./install.sh TABULATION PATHCHIMES``, ``./install.sh TABULATION_PROF PATHCHIMES`` or ``./install.sh FINGERPRINT PATHCHIMES``. Without the keyword, an executable built with ``PATHCHIMES`` runs the default code.

.. code-block:: text

    ./install.sh PATHCHIMES

In the LAMMPS input:

.. code-block:: text

    neighbor        0.3 bin
    neigh_modify    delay 0 every 1 check yes
    pair_style      chimesFF pathchimes
    pair_coeff      * * some_standard_chimes_parameter_file.txt

``pathchimes`` evaluates the same polynomials with the same coefficients as the default code, reordered. Energies, forces and the virial agree with the default evaluation to floating-point roundoff (relative differences of about 1e-13, the size of the differences the default code shows between MPI rank counts), and parameter files are unchanged. It combines:

* a per-pair cache of the cutoff-weighted Chebyshev polynomials and their derivatives, computed once per pair per step instead of once per cluster the pair belongs to;
* sum factorization: the coefficients of each cluster type are stored as a compressed sparse fiber tree, and one sweep of the tree returns the cluster energy and every pair derivative, so partial products shared by terms are formed once;
* SIMD batches: eight clusters of the same type pass through the tree together, one per lane of an AVX-512 register (double precision);
* pair-level reuse for the 3-body term: the coefficient tensor is contracted with the polynomials of a pair once for all triangles on that pair, and each triangle then takes three small matrix-vector products;
* hierarchical reuse for the 4-body term: the cluster list is walked as a prefix tree of pairs, triangles and tetrahedra, and the contractions common to the tetrahedra on one pair or one triangle are done once;
* pair-level symmetry for the 4-body term: for cluster types whose coefficient tensor is unchanged by exchanging the last two atoms (tested on the coefficients when the parameter file is read; this holds when the two atoms are the same element) and that have 4 or more basis functions per pair, half of the pair-level table is contracted and the other half copied;
* SIMD batches for the 2-body term: eight pairs of one pair type share the Morse transformation, the Chebyshev recurrences and the cutoff function (pairs in the penalty region or below the inner cutoff are evaluated one at a time by the default code);
* cluster lists built as the triangles and tetrahedra of the Vietoris-Rips complex with adjacency bitsets instead of nested distance loops (the default loops are used automatically, on every rank, when the box is smaller than twice the padded many-body cutoff);
* a flat hash table for the pair bookkeeping, and cluster ownership by a hash of the atom tag rather than the tag itself, which balances the work across MPI ranks.

Keywords after ``pathchimes`` switch single changes off for testing: ``nosimd`` (one cluster at a time), ``norips`` (default cluster-list loops), ``orient tag`` (default ownership rule), ``nok4`` (4-body term by the tree sweep instead of hierarchical reuse), ``nok3`` (3-body term by the tree sweep instead of pair-level reuse), ``nok`` (short for ``nok3 nok4``: both many-body terms by the tree sweep, with every other change left on), ``nok4sym`` (hierarchical reuse without the pair-level symmetry) and ``no2bsimd`` (2-body term one pair at a time). Setting the environment variable ``CHIMES_TIMING=1`` prints the time spent in each phase at exit, and ``CHIMES_MEMORY=1`` the memory held by the many-body data structures. Without the ``PATHCHIMES`` build option the keyword is an error.

When ``pathchimes`` starts it prints one line that lists the active kernels, for example:

.. code-block:: text

    chimesFF: pathchimes evaluation enabled; SIMD batches on, bitset cluster lists on, cluster ownership by hashed tag, 4-body by hierarchical reuse with pair-level symmetry, 3-body by pair-level reuse, 2-body in SIMD batches

Cases in which ``pathchimes`` or one of its kernels is not used:

* ``pathchimes`` evaluates the analytic polynomials. It is ignored, with a message, when the parameter file requests tabulated 3-body parameters or a tabulated or decomposed 4-body term (CPD-Poly, tabulated CPD, SVD 4|2 or SVD 3|3; see the ``TABULATION`` option), and in fingerprint runs. The run then uses the same code as without the keyword and gives the same output.
* With a tabulated 2-body term only, ``pathchimes`` is used for the 3- and 4-body terms and the 2-body term is read from its table.
* The pair-level and hierarchical reuse kernels need 2 to 16 (3-body) and 2 to 8 (4-body) basis functions per pair. Outside these ranges the term is evaluated by the tree sweep, with a message.
* On steps that need per-atom energies or per-atom virials (for example ``compute pe/atom`` or ``compute stress/atom``), the 3- and 4-body terms are evaluated by the tree sweep, because the reuse kernels return sums over clusters and not per-cluster values. Results are the same.
* When the box is thinner than twice the padded many-body cutoff, the cluster lists are built by the default loops.

For full speed compile with OpenMP SIMD and the target vector instruction set; the makefiles set ``-qopenmp-simd``, and the UT-TACC makefile also ``-xCORE-AVX512``. A neighbor skin of about 0.3 Angstrom is recommended: cluster lists are rebuilt cheaply, and a smaller skin keeps fewer inactive clusters in them.

Time per MD step on one node with two Intel Xeon Platinum 8480+ processors (112 MPI ranks, Intel ``icpx`` 2024.2.1, AVX-512, 0.3 Angstrom skin, median of three runs):

=============================  =======  ============  ===============================  ============  =======
Model                          Atoms    Default (ms)  ``pathchimes nok4 nok3 no2bsimd`` (ms)  ``pathchimes`` (ms)  Speedup
=============================  =======  ============  ===============================  ============  =======
Carbon-2.0 Large (2+3+4-body)  12,800   17,359        114                              28.5          610x
Carbon-2.0 Small (2+3+4-body)  102,400  684           50.3                             29.3          23x
Water (2+3-body)               49,152   3,061         515                              389           7.9x
=============================  =======  ============  ===============================  ============  =======

The fourth column is the evaluation without the three reuse and 2-body kernels (tree sweeps only). The speedup is the default time divided by the ``pathchimes`` time. The gain grows with the number of 4-body coefficients and is smallest for models whose time is dominated by building the cluster lists.

To check an installation, run the scripts in ``etc/lmp/tests/test_suite-pathchimes`` (see ``etc/lmp/tests/README``):

* ``roundoff_check.sh`` compares energy, virial and every force component between the default evaluation and each ``pathchimes`` option for five cases: Carbon-2.0 Small, HN3 (two elements), Carbon-2.0 Large in a box with periodic self-images, water (no 4-body term) and a compressed carbon cell with pairs in the penalty region;
* ``peratom_check.sh`` compares per-atom energies and per-atom virials;
* ``tabulation_check.sh`` (needs ``./install.sh TABULATION PATHCHIMES``) checks that ``pathchimes`` is ignored for a 4-body CPD parameter file and that the output is then unchanged.

All three print ``PASS`` or ``FAIL`` for each comparison; relative differences of 1e-15 to 1e-13 are expected.
