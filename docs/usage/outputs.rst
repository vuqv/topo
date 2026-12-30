Output files and the run log
============================

Every run writes all of its files into one self-contained folder, set by
``output_dir`` (default ``traj/``) and named ``<outname>`` (default ``traj``).


The files a run produces
------------------------

After ``topo-mdrun -f md.ini`` finishes, the run folder contains:

.. list-table::
   :header-rows: 1
   :widths: 26 12 62

   * - File
     - Format
     - Contents / use
   * - ``<outname>.dcd``
     - binary
     - Trajectory: coordinates written every ``nstxout`` steps. Open with VMD, MDAnalysis, or mdtraj (load alongside the ``.psf``).
   * - ``<outname>.log``
     - text
     - State log: step, time, energies, temperature, speed, ETA, every ``nstlog`` steps. Fixed-width and machine-parsable (see below).
   * - ``<outname>.psf``
     - text
     - Topology of the CA model (atoms, masses, charges, bonds). Needed to load the ``.dcd`` in analysis tools.
   * - ``<outname>_pairs.csv``
     - text
     - :math:`R`, ε and λ of the Ashbaugh–Hatch force for each pair of bead types in the system, and the source of each value (:ref:`bead-registry`).
   * - ``<outname>.chk``
     - binary
     - Checkpoint: full dynamical state (positions and velocities), every ``nstchk`` steps. Used to restart (:doc:`../tutorials/A3_restart`).
   * - ``<outname>_final.pdb``
     - text
     - Last conformation (CA PDB). Reuse as ``init_position`` to seed a follow-up run.
   * - ``<pdb_prefix>_CA.pdb``
     - text
     - Native structure at CA resolution: the input ``pdb_file`` coarse-grained to its alpha carbons, in the same bead order as the ``.dcd``. The coordinates are those of the input, also with ``minimize = yes`` and after a restart. Use it as the reference for aligning or computing RMSD of the simulated trajectory against the native state. Named from the input PDB basename (``P0CX28_clean.pdb`` → ``P0CX28_clean_CA.pdb``), not ``outname``.
   * - ``<outname>_runinfo.log``
     - text (INI)
     - Run provenance: package versions, hardware, GPU, timing, coordinate/velocity sources. See below.

Conditional files:

* ``<outname>_multi.psf``: written when ``n_copies > 1``: the combined
  multi-chain topology matching the multi-copy ``.dcd`` (the plain ``.psf``
  remains the single-chain topology). See :doc:`../tutorials/A4_multicopy`.
* ``<outname>_quench.dcd`` / ``<outname>_quench.log``: written when
  ``anneal = yes``: the quench-phase trajectory and log, kept separate from the
  production ``.dcd`` / ``.log`` so the hot phase never contaminates your
  production ensemble. See :doc:`../tutorials/A6_anneal`.
* ``<outname>_start.pdb`` / ``<outname>_rna.json``: written at the start of a run with RNA, and
  kept unchanged by a restart. The ``.pdb`` is the starting structure of the whole system
  (protein and RNA beads). The ``.json`` is a small text record; the simulation never reads it.
  It serves two purposes:

  - *To rebuild the starting RNA.* It keeps the RNA model, source of λ, sequence, temperature,
    charges (``tis``) and the seed. A random seed is stored in no other file.
  - *For analysis.* ``n_beads`` and ``first_bead`` tell a script which beads are RNA, because the
    ``.dcd`` holds only coordinates. The scripts of tutorials A.8 and A.9 use them.

  With a protein it also holds the closest protein–RNA distance: as requested (``distance_nm``),
  as generated (``distance_generated_nm``) and at the start of the dynamics, after energy
  minimization (``distance_start_nm``).

  *With* ``init_position``, both files describe the coordinates you supplied: ``start`` is
  ``init_position``, and the first two distances are empty, because the generated placement is
  not used. With several copies, which can then differ, ``_start.pdb`` holds all copies, as
  ``_final.pdb`` does, and ``distance_start_nm`` is a list with one value for each copy.

  The ``.psf``, ``.dcd`` and ``_final.pdb`` files hold both
  molecules, protein first, while ``<pdb_prefix>_CA.pdb`` holds the protein only. See
  :doc:`../tutorials/A8_rna_chain` and :doc:`../tutorials/A9_protein_rna`.
* ``<pdb_prefix>_stride.dat``: cached STRIDE hydrogen-bond output, written next
  to the input PDB (not in the run folder) the first time the model is built.
  Reused automatically on later runs; delete to force regeneration.

.. note::

   *Several protein chains in a periodic box.* Native contacts are bonds, so OpenMM counts chains
   with native contacts between them as one molecule, and wraps them into the box together. A
   complex is therefore written whole. After the chains dissociate, one of them can be written
   outside the box; use the minimum image for distances between chains. Energies and forces are
   not affected.

.. tip::

   Each run overwrites the ``traj/`` folder. To keep several runs side by
   side, point each at its own folder (``output_dir = runs/P0CX28_T300``) or
   change ``outname``.


The state log format
--------------------

The ``.log`` is written by :class:`topo.reporter.topo_reporter.topoReporter`, a
subclass of OpenMM's ``StateDataReporter`` tuned for readability and easy
parsing. Each float column is rounded to ``log_precision`` decimals (default 4)
and right-justified to ``log_width`` characters (default 14), columns are
separated by two spaces, and the header is a ``#`` comment line:

.. code-block:: text

   #         Step       Time (ps)   Potential Energy (kJ/mole)   Kinetic Energy (kJ/mole)   ...   Temperature (K)   Speed (ns/day)   Time Remaining
              1000           15.0                   -1234.5678                    312.4567   ...          301.2345         123.4567       0:01:23
              2000           30.0                   -1241.0021                    305.1180   ...          299.8765         124.0012       0:01:10

Default columns: step, time (ps), potential energy, kinetic energy, total energy,
temperature, speed (ns/day), and estimated time remaining. The energies are in
kJ/mol.

* ``log_precision``: decimals for float columns; ``None`` gives OpenMM's full
  ``repr`` precision.
* ``log_width``: minimum column width for alignment; ``None`` disables
  fixed-width padding.

On a restart, the reporter *appends* to the existing ``.log`` and ``.dcd``
(no repeated header), so a multi-stage run stays one continuous record. In an
annealing run, the quench writes ``_quench.log`` and the production log's
step counter is reset to 0 (see :doc:`../tutorials/A6_anneal`).

Parsing the log in Python
~~~~~~~~~~~~~~~~~~~~~~~~~~

Use the companion reader, which returns a ``{column_name: [values...]}`` dict
(numeric columns as floats, others as strings) and respects the two-space
separator so multi-word headers like ``Potential Energy (kJ/mole)`` stay intact:

.. code-block:: python

   import numpy as np
   from topo.reporter.topo_reporter import readOpenMMReporterFile

   data = readOpenMMReporterFile("traj/traj.log")
   step = np.array(data["Step"])
   pe   = np.array(data["Potential Energy (kJ/mole)"])
   temp = np.array(data["Temperature (K)"])
   print("mean T:", round(temp.mean(), 1), "K")

This is the recommended way to plot energy or temperature vs. time, or to check
that a run is healthy (stable temperature near ``ref_t``, non-exploding
potential energy).


The run-provenance record
-------------------------

``<outname>_runinfo.log`` is an INI-format side channel (written by
:mod:`topo.utils.runinfo`) that does not affect the simulation but records
everything you need to reproduce or debug it:

* ``[run_start]``: start timestamp; the control file and checkpoint paths;
  whether this was a restart; steps planned; initial coordinate and velocity
  sources (checkpoint vs. ``init_position`` vs. ``pdb_file``, and Boltzmann
  velocities at ``ref_t``); Python / NumPy / ParmEd / OpenMM versions; hostname,
  OS, CPU count, requested threads; and the selected OpenMM platform.
* ``[cuda_metadata]``: on GPU runs: CUDA device name, driver/runtime versions,
  precision, and an ``nvidia-smi`` snapshot.
* ``[run_end]``: end timestamp, wall-clock elapsed time, final step and
  simulated time, and the path to the final structure.

Keep this file with your trajectory: it answers "what exactly did I run, on what
hardware, from which coordinates?" long after the job is gone.


Loading a trajectory for analysis
---------------------------------

.. code-block:: python

   import MDAnalysis as mda
   u = mda.Universe("traj/traj.psf", "traj/traj.dcd")     # single chain
   print(u.atoms.n_atoms, "CA beads,", len(u.trajectory), "frames")

   # multi-copy run: use the combined topology
   u_multi = mda.Universe("traj/traj_multi.psf", "traj/traj.dcd")

To align the trajectory to the native state, load the CA-resolution native
structure written next to the trajectory (same bead order as the ``.dcd``) as a
reference:

.. code-block:: python

   import MDAnalysis as mda
   from MDAnalysis.analysis import align, rms

   ref = mda.Universe("traj/P0CX28_clean_CA.pdb")          # native, CA resolution
   u   = mda.Universe("traj/traj.psf", "traj/traj.dcd")
   R = rms.RMSD(u, ref, select="name CA").run()            # RMSD vs. native per frame

From there, compute RMSD, radius of gyration, or the native-contact score *Q*
(:doc:`native_contacts`). For multi-copy runs, split the combined DCD into
per-copy trajectories first with :func:`topo.split_chains`
(:doc:`../tutorials/A4_multicopy`).
