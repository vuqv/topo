Simulation control options
==========================

Simulation parameters are read from an ``.ini`` file (e.g. ``md.ini``) by
:func:`topo.read_simulation_config`, which returns a
:class:`~topo.utils.config.SimulationConfig`.

* The file is a flat list of ``key = value`` lines.
* Comments: inline or on their own line, starting with ``;`` or ``#``.
* Keyword and value are separated by ``=`` or ``:``.
* Every option below has a default except the ones marked *required*; you
  only need to set the options you want to change.

Running a simulation
--------------------

The runner lives in the package as :mod:`topo.mdrun`. Once TOPO is installed
(``pip install -e .`` from the repo root) any of these are equivalent:

.. code-block:: bash

    topo-mdrun -f md.ini              # installed console command
    python -m topo.mdrun -f md.ini    # module form
    python run_simulation.py -f md.ini  # tutorial shim (calls topo.mdrun)

Example ``md.ini``:

.. code-block::

        ; --- system input & force field ---
        pdb_file = 2ww4.pdb
        model = topo         ; TOPO model (only option currently)
        domain_def = domain.yaml       ; optional
        stride_output_file = stride.dat ; optional

        ; --- integration & bonds ---
        md_steps = 500_000   ; number of steps (underscores allowed)
        dt = 0.015           ; time step in ps
        constraints = None   ; None (flexible bonds) or AllBonds (rigid)

        ; --- thermostat (temperature coupling) ---
        tcoupl = yes
        ref_t = 310          ; Kelvin (also the low/refold temperature when annealing)
        tau_t = 0.05         ; ps^-1

        ; --- temperature protocol (anneal / quench) -- off by default ---
        ; Two phases: a quench (-> <outname>_quench.dcd/.log) then production
        ; (md_steps at ref_t -> <outname>.dcd/.log). anneal_steps is SEPARATE
        ; from md_steps; grand total = anneal_steps (+ ramp) + md_steps.
        ; anneal = yes       ; hold at t_high then quench/cool down to ref_t
        ; t_high = 600       ; Kelvin (high/unfolding temperature)
        ; anneal_steps = 1_000_000   ; quench-phase steps held at t_high
        ; anneal_ramp = jump ; jump (instant drop) or linear (gradual cool)
        ; anneal_ramp_steps = 500_000      ; linear only: quench-phase ramp t_high -> ref_t
        ; anneal_ramp_increments = 20      ; linear only: discrete T steps in the ramp

        ; --- periodic boundaries & pressure ---
        pbc = yes
        box_dimension = 30   ; cubic 30 nm; or [30, 30, 60] for a box
        pcoupl = no
        ref_p = 1
        frequency_p = 25

        ; --- multi-copy replication (off by default) ---
        ; n_copies = 10      ; independent, non-interacting copies in one run
        ; copy_shift = 5.0   ; nm, initial x-offset between copies

        ; --- output & reporting  (all files -> <output_dir>/<outname>.*, default traj/traj.*) ---
        output_dir = traj
        outname = traj
        nstxout = 1000       ; steps between trajectory (DCD) writes
        nstchk = 5000        ; steps between checkpoint writes (default: nstxout)
        nstlog = 1000        ; steps between log writes
        nstcomm = 100        ; center-of-mass motion removal; omit for multi-chain runs
        log_precision = 4    ; decimal places for float columns in the .log
        log_width = 14       ; min column width for aligned, fixed-width .log

        ; --- initial state, restart & minimization ---
        ; init_position = traj/traj_final.pdb   ; optional starting coordinates
        restart = no
        minimize = no

        ; --- hardware ---
        device = GPU
        ppn = 4


Parameter summary
+++++++++++++++++

"Required = yes" means the run cannot proceed without it. Options with a default
may be omitted. ``—`` in the *Default* column means there is no default (the
option is either required, or only meaningful in a specific mode noted in the
description).

.. list-table::
   :header-rows: 1
   :widths: 20 28 10 42

   * - Option
     - Type (default)
     - Required
     - Description
   * - System input & force field
     -
     -
     -
   * - ``pdb_file``
     - str (``—``)
     - yes, unless ``rna_sequence`` is set
     - Input structure (``.pdb`` / ``.cif``) used to build the model (topology, force field) and, by default, the initial coordinates. It may hold a protein in complex with one RNA chain, all-atom; do not set ``rna_sequence`` then. See :ref:`rna-from-structure`.
   * - ``model``
     - str (``topo``)
     - no
     - Force-field model. Only ``topo`` is currently supported.
   * - ``domain_def``
     - str (``—``)
     - no
     - Path to a domain YAML for per-domain sidechain-contact scaling. If omitted, all SS contacts use scale 1.0. See :doc:`domain_definition`.
   * - ``stride_output_file``
     - str (``—``)
     - no
     - Path to a precomputed STRIDE output. If omitted, STRIDE is run automatically on the structure (and cached to ``{prefix}_stride.dat``).
   * - ``bead_files``
     - path(s) (``—``)
     - no
     - Files with new bead types and pair parameters, separated by spaces. See :ref:`bead-registry`.
   * - RNA chain: optional, alone or with the protein of ``pdb_file``
     -
     -
     -
   * - ``rna_sequence``
     - str (``—``)
     - no
     - Not needed when ``pdb_file`` contains the RNA. RNA sequence, 5′ to 3′, or the path of a FASTA / text file (``.fa``, ``.fasta``, ``.fna``, ``.txt``). T is read as U. ``rna_model = tis`` needs ``tcoupl = yes`` and cannot be combined with ``anneal``. See :ref:`rna-model`.
   * - ``rna_model``
     - str (``tis``)
     - with ``calvados2`` or ``hps_urry`` in ``domain_def``
     - RNA model: ``tis``, ``calvados2`` or ``hps_urry``. With disordered residues it must match their ``model:`` (``bt`` goes with ``tis``). See :ref:`rna-pairing`.
   * - ``rna_seed``
     - int (random)
     - no
     - Seed of the generated starting coordinates; not used for an RNA read from ``pdb_file``. The value used is written to ``<outname>_rna.json``.
   * - ``rna_phosphate_charge``
     - float (``-1``)
     - no
     - ``tis`` only. Charge of each phosphate. Change it only to compare with the published model.
   * - ``rna_terminal_charge``
     - float (``0``)
     - no
     - ``tis`` only. Charge of the phosphate after the last nucleotide.
   * - ``rna_distance``
     - float (``1.0``)
     - no
     - With ``pdb_file`` and ``rna_sequence``: starting distance (nm) between the protein and the closest RNA bead, over the periodic images too. A distance that does not fit in the box stops with an error. The direction and orientation follow ``rna_seed``.
   * - Integration & bonds
     -
     -
     -
   * - ``md_steps``
     - int (``10_000``)
     - no
     - Total number of integration steps. Underscores are allowed (``500_000``). The default is a smoke-test length (150 ps at ``dt = 0.015``); production runs set this explicitly.
   * - ``dt``
     - float [ps] (``0.015``)
     - no
     - Integration time step.
   * - ``constraints``
     - str (``None``)
     - no
     - Bond treatment: ``None`` (flexible harmonic bonds) or ``AllBonds`` (rigid bonds via constraints). Mutually exclusive.
   * - ``constraint_tolerance``
     - float (``1e-5``)
     - no
     - Integrator relative constraint tolerance. Only meaningful with ``constraints = AllBonds``.
   * - Thermostat (temperature coupling)
     -
     -
     -
   * - ``tcoupl``
     - bool (``yes``)
     - no
     - Langevin thermostat. Only ``yes`` is supported; ``no`` stops with an error when the control file is read.
   * - ``ref_t``
     - float [K] (``300``)
     - no
     - Reference temperature.
   * - ``tau_t``
     - float [ps⁻¹] (``0.05``)
     - no
     - Friction coefficient coupling the system to the heat bath.
   * - Temperature protocol (anneal / quench): optional, off by default
     -
     -
     -
   * - ``anneal``
     - bool (``no``)
     - no
     - Temperature protocol. ``no`` → constant-temperature equilibrium at ``ref_t`` (one phase). ``yes`` → a quench phase (hold at ``t_high``, then quench/cool to ``ref_t``; written to ``<outname>_quench.dcd``/``.log``) followed by a production phase (``md_steps`` at ``ref_t``; written to ``<outname>.dcd``/``.log``). Requires ``tcoupl = yes``. See :doc:`../tutorials/A6_anneal`.
   * - ``t_high``
     - float [K] (``—``)
     - if ``anneal = yes``
     - High (unfolding) temperature held during the quench phase. ``ref_t`` is reused as the low/refold temperature (there is no ``t_low``).
   * - ``anneal_steps``
     - int > 0 (``0``)
     - no
     - Quench-phase steps held at ``t_high``. Separate from ``md_steps`` (grand total = ``anneal_steps`` (+ ``anneal_ramp_steps``) + ``md_steps``). Must be many thermal relaxation times (``~1/tau_t``) and long enough to unfold. Used when ``anneal = yes``.
   * - ``anneal_ramp``
     - str (``jump``)
     - no
     - ``jump`` = instantaneous drop ``t_high → ref_t`` at the phase boundary (delta T-jump; best for folding kinetics). ``linear`` = gradual cool-down inside the quench phase (best for refolding yield). Used when ``anneal = yes``.
   * - ``anneal_ramp_steps``
     - int (``0``)
     - no
     - Additional quench-phase steps spent ramping ``t_high → ref_t`` (on top of ``anneal_steps``). Used only when ``anneal_ramp = linear``.
   * - ``anneal_ramp_increments``
     - int (``20``)
     - no
     - Number of discrete temperature steps in the ramp; the last lands exactly on ``ref_t``. Used only when ``anneal_ramp = linear``.
   * - Periodic boundaries & pressure: optional
     -
     -
     -
   * - ``pbc``
     - bool (``no``)
     - no
     - Periodic boundary conditions on/off.
   * - ``box_dimension``
     - float or [x,y,z] [nm] (``—``)
     - if ``pbc = yes``
     - Box size: a scalar ``L`` gives a cubic ``L×L×L`` box; a list ``[x, y, z]`` a rectangular box.
   * - ``pcoupl``
     - bool (``no``)
     - no
     - Monte Carlo barostat on/off. Requires ``pbc = yes``.
   * - ``ref_p``
     - float [bar] (``1``)
     - no
     - Reference pressure. Used when ``pcoupl = yes``.
   * - ``frequency_p``
     - int [steps] (``25``)
     - no
     - Barostat move attempt frequency. Used when ``pcoupl = yes``.
   * - Multi-copy replication: optional, off by default
     -
     -
     -
   * - ``n_copies``
     - int (``1``)
     - no
     - Number of independent, non-interacting copies of the input chain to pack into one simulation (better GPU utilization; ``n_copies`` trajectories per run). ``1`` disables replication. See :doc:`../tutorials/A4_multicopy`.
   * - ``copy_shift``
     - float [nm] (``5.0``)
     - no
     - Initial x-translation between successive copies. Only used when ``n_copies > 1``; since copies never interact, the exact value affects only the starting layout, not the physics.
   * - Output & reporting
     -
     -
     -
   * - ``output_dir``
     - str (``traj``)
     - no
     - Folder for all generated files; created if missing. One run = one self-contained folder.
   * - ``outname``
     - str (``traj``)
     - no
     - Basename for generated files: ``<output_dir>/<outname>.dcd``, ``.log``, ``.psf``, ``.chk``, ``_runinfo.log`` (and ``_multi.psf`` for multi-copy).
   * - ``checkpoint``
     - str (``<output_dir>/<outname>.chk``)
     - no
     - Explicit checkpoint path override. Normally leave unset so it lands in the run folder.
   * - ``nstxout``
     - int (``5000``)
     - no
     - Steps between writing the trajectory (DCD).
   * - ``nstchk``
     - int (``nstxout``)
     - no
     - Steps between writing the checkpoint. Defaults to ``nstxout`` when unset, so checkpoint and trajectory frequency can be decoupled (e.g. frequent checkpoints, sparser frames).
   * - ``nstlog``
     - int (``5000``)
     - no
     - Steps between writing the energy/temperature log.
   * - ``nstcomm``
     - int (``—``, off)
     - no
     - Steps between center-of-mass motion removals. Unset by default → no COM removal. COM removal suits a single chain but couples the drift of independent chains, so leave it off for multi-copy runs (``n_copies > 1``).
   * - ``log_precision``
     - int (``4``)
     - no
     - Decimal places for floating-point columns (energies, time, temperature, ...) in the ``.log``. Set to ``None`` for OpenMM's full ``repr`` precision.
   * - ``log_width``
     - int (``14``)
     - no
     - Minimum width (characters) of each ``.log`` column, right-justified, so columns line up. Each column uses ``max(header_length, log_width)``. Set to ``None`` to disable fixed-width formatting.
   * - Initial state, restart & minimization
     -
     -
     -
   * - ``init_position``
     - str (``—``)
     - no
     - Optional PDB of starting coordinates for a fresh run (atom count must match the system). With several copies the file must hold all of them, each with its own start if you like. The coordinates are used as they are: ``minimize`` and ``rna_distance`` do not apply. If unset, the coordinates from ``pdb_file`` are used. Ignored on a successful restart (coordinates come from the checkpoint).
   * - ``restart``
     - bool (``no``)
     - no
     - Restart from ``checkpoint`` instead of the PDB coordinates; ``minimize`` is then ignored. If the checkpoint does not exist, the run starts fresh. With ``rna_model = tis``, ``ref_t`` must be the temperature of the checkpoint.
   * - ``minimize``
     - bool (``yes``)
     - no
     - Energy-minimize the input structure before dynamics. Ignored when a checkpoint is loaded.
   * - Hardware
     -
     -
     -
   * - ``device``
     - str (``CPU``)
     - no
     - Compute platform: ``CPU`` or ``GPU`` (CUDA).
   * - ``ppn``
     - int (``1``)
     - no
     - Number of CPU threads. Used when ``device = CPU``.

.. note::

   Boolean options accept ``yes``/``no``, ``true``/``false``, ``1``/``0``
   (parsed by :func:`topo.utils.config.strtobool`).


Notes on individual options
+++++++++++++++++++++++++++

``domain_def`` and ``stride_output_file``
    Both are optional inputs to the TOPO structure-based non-bonded potential.
    Omit ``domain_def`` for no domain scaling (every SS contact scaled by 1.0).
    Omit ``stride_output_file`` to let the builder run STRIDE for you (STRIDE must
    be on ``PATH``); supply a path to reuse a precomputed file.

Bond treatment (``constraints``)
    ``None`` (default; also ``none`` / empty) adds a harmonic bond force and no
    constraints (flexible bonds), and runs at the usual 15 fs / 0.015 ps time step.
    ``AllBonds`` instead makes every bond a rigid distance constraint and adds no
    harmonic bond force. The two modes are mutually exclusive. To continue a run
    made before this default changed, set ``constraints = AllBonds``.

Temperature / pressure coupling
    Every run uses the Langevin thermostat with ``ref_t`` and ``tau_t``; ``ref_p``
    and ``frequency_p`` are only used when ``pcoupl = yes``. Pressure coupling additionally
    requires ``pbc = yes`` (asserted at parse time).

Temperature protocol (``anneal`` / ``t_high`` / ``anneal_*``)
    By default a run is equilibrium: the Langevin thermostat is held at
    ``ref_t`` for all ``md_steps``, written to ``<outname>.dcd`` / ``.log``.
    Setting ``anneal = yes`` splits the run into two phases, each writing its
    own trajectory and log:

    * Quench: hold at ``t_high`` for ``anneal_steps`` and, for
      ``anneal_ramp = linear``, cool to ``ref_t`` over ``anneal_ramp_steps`` (in
      ``anneal_ramp_increments`` discrete temperature steps). Written to
      ``<outname>_quench.dcd`` / ``.log``.
    * Production: ``md_steps`` at ``ref_t``. Written to the usual
      ``<outname>.dcd`` / ``.log``, so the production trajectory is never
      contaminated by the hot hold.

    ``anneal_steps`` is therefore separate from ``md_steps``: the grand total
    is ``anneal_steps`` (+ ``anneal_ramp_steps`` for ``linear``) + ``md_steps``.
    For ``anneal_ramp = jump`` the drop to ``ref_t`` is instantaneous and lands
    exactly on the boundary between the two files. ``ref_t`` is always the low /
    refold temperature: there is no separate ``t_low`` key. The runner prints
    both phases at startup.

    The quench is a one-time preparation: it writes no checkpoint, and the
    step/time clock is reset to zero when production starts, so the production
    run looks like an ordinary standalone run (``Step`` from 0) and the single
    checkpoint ``<outname>.chk`` holds only production state. Positions and
    velocities carry over in the same context. Consequently restart applies to
    production only: ``restart = yes`` skips the quench and resumes production
    from the checkpoint (appending to ``<outname>.dcd`` / ``.log``); a run killed
    during the short quench has no checkpoint yet, so a restart falls back to a
    fresh run and redoes the quench.

    Choose ``jump`` for clean folding kinetics (folding happens at a single
    temperature) and ``linear`` for maximum refolding yield. A Langevin
    thermostat relaxes toward a new setpoint over roughly ``1/tau_t``, so
    ``anneal_steps`` must be many relaxation times (and long enough to actually
    unfold the protein), with a production-typical ``tau_t = 0.05`` ps⁻¹ (≈20 ps
    relaxation) that means a hold of many nanoseconds. Annealing requires
    ``tcoupl = yes``. See :doc:`../tutorials/A6_anneal` for a full walkthrough.

Periodic boundary conditions
    Turning ``pbc`` on affects the non-bonded forces and how coordinates are
    written to the PDB/DCD (handled internally). ``box_dimension`` must be given
    when ``pbc = yes``; an invalid/empty value silently disables PBC.

Multi-copy runs (``n_copies`` / ``copy_shift``)
    A single coarse-grained chain (a few hundred beads) badly underuses a GPU.
    Setting ``n_copies > 1`` packs that many independent copies of the input chain
    into one ``System`` and yields one trajectory per copy. The copies are
    guaranteed non-interacting: bonded terms and constraints are duplicated per
    copy, and every ``CustomNonbondedForce`` (Yukawa electrostatics and
    Ashbaugh–Hatch) is restricted to intra-copy interaction groups, so
    the total potential energy is exactly ``n_copies ×`` the single-chain energy.
    ``copy_shift`` sets the initial x-offset between copies (layout only). The
    runner (:mod:`topo.mdrun`) replicates automatically via
    :func:`topo.make_noninteracting_copies` whenever ``n_copies > 1``; afterwards
    split the combined trajectory into per-copy DCDs with
    :func:`topo.split_chains` (memory-bounded streaming; CLI
    ``python -m topo.utils.multichain``). See :doc:`../tutorials/A4_multicopy` for
    a complete walkthrough.

Output layout (``output_dir`` / ``outname``)
    Every generated file is written to ``<output_dir>/<outname><suffix>``, so a run
    is one self-contained folder (default ``traj/``): ``traj.dcd`` (trajectory),
    ``traj.log`` (state log), ``traj.psf`` (single-chain topology), ``traj.chk``
    (checkpoint), ``traj_final.pdb`` (last conformation; reusable as
    ``init_position`` for a follow-up run), ``traj_runinfo.log`` (provenance), and
    ``traj_multi.psf`` for a multi-copy run. ``output_dir`` is created
    automatically if missing. To keep
    several runs side by side, point each at its own folder (e.g.
    ``output_dir = runs/P0CX28_T300``) or change ``outname``.

Output frequency and log formatting (``nstxout`` / ``nstchk`` / ``nstcomm`` / ``log_precision`` / ``log_width``)
    ``nstxout`` controls trajectory (DCD) frames; ``nstchk`` controls checkpoint
    writes and defaults to ``nstxout`` when unset, so the two can be decoupled.
    ``nstcomm`` is off unless set: center-of-mass motion removal is only
    appropriate for a single chain (it couples the drift of independent chains),
    so leave it unset for multi-copy runs. The log reporter is
    :class:`topo.topoReporter`, which writes a fixed-width, aligned ``.log``:
    ``log_precision`` sets the decimals for float columns (default ``4``;
    ``None`` for full precision) and ``log_width`` sets the minimum column width
    (default ``14``; ``None`` to disable padding). Columns are separated by two
    spaces and the header is a ``#`` comment, so the log stays both human-readable
    and machine-parsable (see :func:`topo.reporter.readOpenMMReporterFile`).

``restart`` and ``minimize``
    ``restart = yes`` loads positions and velocities from ``checkpoint`` and
    continues; reporters append to the existing log/trajectory, and ``minimize``
    is forced off. With ``restart = no`` you may choose ``minimize``. A native
    input structure is already the energy minimum of the structure-based model,
    so minimization is usually unnecessary.

Initial coordinates and velocities (``init_position``)
    The starting state is resolved as follows (and recorded in
    ``<outname>_runinfo.log`` under ``initial_coordinates`` / ``initial_velocities``):

    * ``restart = yes`` with the checkpoint present → positions *and* velocities
      come from the checkpoint.
    * Otherwise (a fresh start, including ``restart = yes`` when the checkpoint
      is missing, which prints a warning) → coordinates come from ``init_position``
      if set, else from ``pdb_file``; velocities are drawn from the Boltzmann
      distribution at ``ref_t``.

    Every run also writes ``<outname>_final.pdb`` (the last conformation), which
    you can pass as ``init_position`` to seed a follow-up run.

Hardware (``device`` / ``ppn``)
    ``device = GPU`` runs on CUDA (mixed precision). ``device = CPU`` uses ``ppn``
    threads; ``ppn`` is ignored on GPU.
