"""Shared simulation engine: build the system and set up an OpenMM ``Simulation``.

This is the layer common to every run mode. It does the parts that do not depend
on the *temperature protocol*:

    * :func:`build_system`      -- coarse-grain model, multi-copy replication,
                                   topology (PSF) dump, COM-motion removal.
    * :func:`setup_simulation`  -- integrator, platform, restart/checkpoint,
                                   starting coordinates/velocities, reporters,
                                   run-metadata header.
    * :func:`finalize_simulation` -- save checkpoint, write final structure,
                                   close out run metadata, print wall time.

The temperature *protocol* (constant-temperature equilibrium vs. annealing /
quenching) lives with each runner -- see :mod:`topo.mdrun.protocol`. Equilibrium
is just the degenerate one-stage schedule, so both protocols share everything in
this module. A future nascent-chain (translation) runner can reuse the same
build/setup/finalize helpers and supply its own driver loop.
"""
from dataclasses import dataclass
import json
from pathlib import Path
from typing import Any, Optional
import time
import warnings

import numpy as np
import openmm as mm
from openmm import unit

import parmed as pmd
from parmed.exceptions import OpenMMWarning

import topo
from topo.core.rna import closest_distance

# Suppress OpenMM warnings (same as the original runner).
warnings.filterwarnings("ignore", category=OpenMMWarning)


@dataclass
class BuiltSystem:
    """Outputs of :func:`build_system`."""
    cgModel: Any
    system: Any
    topology: Any
    positions: Any


@dataclass
class RunContext:
    """Outputs of :func:`setup_simulation` needed to run and finalize."""
    simulation: Any
    checkpoint: str
    restart_active: bool
    done_steps: int            # steps already completed (0 unless restart)
    runinfo_path: str


def build_system(cfg) -> BuiltSystem:
    """Build the coarse-grain model and (optionally) replicate it into copies.

    Mirrors the original ``mdrun`` build block: build the single-chain model,
    replicate into ``n_copies`` non-interacting copies when requested, dump the
    PSF topology (and a ``_multi.psf`` for multi-copy runs), and add a
    ``CMMotionRemover`` only when ``nstcomm`` is set.
    """
    rna = cfg.has_rna()
    if rna:
        cfg.check_rna()
        if cfg.pdb_file is not None:
            cgModel = topo.models.buildProteinRNAModel(cfg.pdb_file, **cfg.rna_kwargs())
        else:
            cgModel = topo.models.buildRNAModel(cfg.rna_sequence, **cfg.rna_kwargs())
    else:
        cgModel = topo.models.buildCoarseGrainModel(cfg.pdb_file, **cfg.build_kwargs())
    print("Model built successfully...")

    # Single chain by default; replicate into non-interacting copies if requested.
    if cfg.n_copies > 1:
        system, topology, positions = topo.make_noninteracting_copies(
            cgModel.system, cgModel.topology, cgModel.positions,
            n_copies=cfg.n_copies, shift=cfg.copy_shift * unit.nanometer)
    else:
        system, topology, positions = cgModel.system, cgModel.topology, cgModel.positions

    # Write the topology as PSF. The single-chain topology is always <outname>.psf;
    # a multi-copy run additionally writes <outname>_multi.psf for the combined DCD.
    cgModel.dumpTopology(cfg.output_path('.psf'))               # single-chain
    cgModel.dumpPairTable(cfg.output_path('_pairs.csv'))        # R, epsilon, lambda

    if cfg.pdb_file is not None:
        # Also write the native structure in CG (CA-only) resolution: the alpha carbons of
        # the input structure, before energy minimization -- a reference for aligning the
        # simulated trajectory to the native CG state. It is the same for every RNA model
        # and after a restart. Named from the
        # input pdb_file basename (e.g. P0CX28_clean.pdb -> P0CX28_clean_CA.pdb) so
        # it is tied to the source structure rather than the run's outname.
        ca_native = str(Path(cfg.output_dir) / f'{Path(cfg.pdb_file).stem}_CA.pdb')
        cgModel.dumpStructure(ca_native, native=True)
        if not getattr(cfg, 'quiet', False):
            print(f"Wrote native CG (CA-only) structure to {ca_native}")

    if cfg.n_copies > 1:
        pmd.openmm.load_topology(topology, system=system, xyz=positions).save(
            cfg.output_path('_multi.psf'), overwrite=True)      # multi-chain

    # Remove center-of-mass motion only when nstcomm is set. COM removal suits a
    # single chain but couples the drift of multiple independent chains, so it is
    # off unless explicitly requested in the config.
    if cfg.nstcomm is not None:
        system.addForce(mm.CMMotionRemover(cfg.nstcomm))

    return BuiltSystem(cgModel=cgModel, system=system,
                       topology=topology, positions=positions)


def _check_stacking_temperature(context, cfg) -> None:
    """Raise ``ValueError`` if a loaded checkpoint has another RNA stacking temperature.

    A checkpoint restores the global parameters of the forces, so the stacking energy would
    keep the old temperature while the thermostat takes the new one.
    """
    if "stacking_T" not in context.getParameters():
        return
    old, new = context.getParameter("stacking_T"), cfg.temperature_K()
    if abs(old - new) > 1e-6:
        raise ValueError(
            f"The checkpoint was written at {old:g} K, but ref_t = {new:g} K. The stacking energy "
            f"of rna_model = {cfg.rna_model} depends on the temperature. Set ref_t = {old:g} to "
            f"continue, or start a new run at {new:g} K from the last structure (init_position).")


def _write_rna_record(cfg, built, positions) -> None:
    """Write the starting structure and what is needed to rebuild the RNA.

    ``positions`` are the coordinates that the dynamics starts from. Generated copies are all
    alike, so the structure file holds one of them. Copies from ``init_position`` can differ:
    the file then holds all of them, and ``distance_start_nm`` has one value for each.
    """
    model, supplied = built.cgModel, bool(cfg.init_position)
    mixed = cfg.pdb_file is not None
    rna = model.rna if mixed else model
    every_copy = supplied and cfg.n_copies > 1
    x = np.array([list(p) for p in positions.value_in_unit(unit.nanometer)])
    with open(cfg.output_path('_start.pdb'), 'w') as file:
        topology, saved = ((built.topology, x) if every_copy
                           else (model.topology, x[:model.n_atoms]))
        mm.app.PDBFile.writeFile(topology, saved * unit.nanometer, file)
    start = None
    if mixed:
        n = model.rna_start
        start = [round(closest_distance(copy[:n], copy[n:], cfg.box_dimension), 3)
                 for copy in x.reshape(cfg.n_copies, model.n_atoms, 3)[:None if every_copy else 1]]
        start = start if every_copy else start[0]
    placed = mixed and rna.seed is not None and not supplied
    record = dict(rna_model=rna.rna_model, lambda_source=rna.lambda_table.source,
                  sequence=rna.sequence, n_nucleotides=len(rna.sequence),
                  n_beads=rna.n_atoms, first_bead=model.rna_start if mixed else 0, seed=rna.seed,
                  protein=cfg.pdb_file,
                  start=("init_position" if supplied else
                         "pdb_file" if rna.seed is None else "generated"),
                  distance_nm=cfg.rna_distance if placed else None,
                  distance_generated_nm=model.rna_distance if placed else None,
                  distance_start_nm=start,
                  temperature_K=cfg.temperature_K(), **rna.settings,
                  init_position=cfg.init_position)
    Path(cfg.output_path('_rna.json')).write_text(json.dumps(record, indent=2) + '\n')


def setup_simulation(cfg, built: BuiltSystem,
                     control_file: Optional[str] = None) -> RunContext:
    """Create the OpenMM ``Simulation`` and bring it to a ready-to-step state.

    Handles platform selection, the Langevin integrator (created at ``ref_t``;
    the protocol driver sets the per-stage temperature), restart/checkpoint
    loading, starting coordinates/velocities for a fresh run, output reporters,
    and the run-metadata header. The integrator's initial temperature is
    irrelevant to the run because the protocol calls ``setTemperature`` before
    the first step, but ``ref_t`` keeps equilibrium runs byte-for-byte identical.
    """
    integrator = mm.LangevinIntegrator(cfg.ref_t, cfg.tau_t, cfg.dt)
    # Constraint tolerance applies to rigid (AllBonds) bonds; harmless otherwise.
    integrator.setConstraintTolerance(cfg.constraint_tolerance)

    platform, properties = cfg.make_platform()
    simulation = mm.app.Simulation(built.topology, built.system, integrator,
                                   platform, properties)

    # Resolve the checkpoint path (defaults to <output_dir>/<outname>.chk).
    checkpoint = cfg.checkpoint_path()
    built_source = (f"pdb_file '{cfg.pdb_file}'" if cfg.pdb_file
                    else "coordinates generated from rna_sequence")

    # Coordinate / velocity sourcing:
    #   restart=yes + checkpoint present -> positions AND velocities from checkpoint.
    #   otherwise (fresh start, including restart with a missing checkpoint):
    #       coordinates from init_position if set, else the built model (pdb_file);
    #       velocities drawn from the Boltzmann distribution at ref_t.
    restart_active = cfg.restart_active()
    if cfg.restart and not restart_active:
        src = (f"init_position '{cfg.init_position}'" if cfg.init_position
               else built_source)
        print(f"[warning] restart=yes but checkpoint not found ({checkpoint}); "
              f"starting fresh from {src} with Boltzmann velocities at {cfg.ref_t}.")

    if restart_active:
        simulation.loadCheckpoint(checkpoint)
        _check_stacking_temperature(simulation.context, cfg)
        done_steps = simulation.context.getState().getStepCount()
        print(f"Restart simulation from step: {done_steps}")
        # Report the energy of the loaded checkpoint state (what will actually be
        # simulated), not the input structure. The build-time check was skipped
        # on restart (cfg.build_kwargs() sets check_forces=False).
        built.cgModel.reportEnergy(simulation, header='Restart-state potential energy')
        coord_source = f"checkpoint ({checkpoint})"
        vel_source = f"checkpoint ({checkpoint})"
    else:
        # Choose the starting coordinates: explicit init_position, else the
        # coordinates of the structure used to build the system (pdb_file).
        if cfg.init_position:
            init_pos = mm.app.PDBFile(cfg.init_position).getPositions()
            if len(init_pos) != built.system.getNumParticles():
                raise SystemExit(
                    f"init_position '{cfg.init_position}' has {len(init_pos)} atoms but the "
                    f"system has {built.system.getNumParticles()}; they must match.")
            coord_source = f"init_position ({cfg.init_position})"
        else:
            init_pos = built.positions
            coord_source = (f"pdb_file ({cfg.pdb_file})" if cfg.pdb_file else built_source)

        # Use the input coordinates as-is (no shift into the positive octant):
        # an automatic translation would corrupt carefully placed coordinates,
        # e.g. multi-copy layouts (topo.make_noninteracting_copies) and
        # translation/ribosome geometries that depend on absolute positions.
        simulation.context.setPositions(init_pos)
        simulation.context.setVelocitiesToTemperature(cfg.ref_t)
        # Written here, from the coordinates in use. A restart keeps the original files.
        if cfg.has_rna():
            _write_rna_record(cfg, built, init_pos)
        done_steps = 0
        vel_source = f"Boltzmann distribution at {cfg.ref_t}"

    # Reporters are attached per phase by the runner (see attach_reporters), so a
    # quench phase can write <outname>_quench.* while production writes
    # <outname>.*. Here we only record run provenance (package versions, hardware,
    # GPU, timing) -- a side channel that does not affect the simulation.
    #
    # Planned steps: a fresh run does the whole protocol (quench + production =
    # total_steps); a restart skips the quench entirely and only finishes the
    # remaining production (md_steps - done_steps, since done_steps is now
    # production-relative).
    if restart_active:
        steps_planned = cfg.md_steps - done_steps
    else:
        steps_planned = cfg.total_steps()
    # Runinfo path/mode: normally <outname>_runinfo.log (one per run). A driver may
    # instead point every phase at one shared file and fold them (cfg.runinfo_path +
    # cfg.runinfo_append/_section), e.g. the CSP runner writes one traj_runinfo.log per
    # residue with a section per stage. These cfg attrs are absent for ordinary runs.
    runinfo_path = getattr(cfg, 'runinfo_path', None) or cfg.output_path('_runinfo.log')
    topo.runinfo.write_run_start(
        runinfo_path,
        control_file=control_file,
        checkpoint_file=checkpoint,
        restart=restart_active,
        steps_planned=steps_planned,
        simulation=simulation,
        use_gpu=(cfg.device == 'GPU'),
        ppn=cfg.ppn,
        coord_source=coord_source,
        vel_source=vel_source,
        title=getattr(cfg, 'runinfo_title', None),
        append=getattr(cfg, 'runinfo_append', False),
        section_label=getattr(cfg, 'runinfo_section', None),
        extra=getattr(cfg, 'runinfo_extra', None),
    )
    if not getattr(cfg, 'quiet', False):
        print(f"[tracking] writing run metadata to {runinfo_path}")

    return RunContext(simulation=simulation, checkpoint=checkpoint,
                      restart_active=restart_active, done_steps=done_steps,
                      runinfo_path=runinfo_path)


def attach_reporters(cfg, simulation, suffix='', append=False, total_steps=None,
                     checkpoint=True, trajectory=True):
    """(Re)attach the checkpoint / trajectory / log reporters for one phase.

    Replaces ``simulation.reporters`` so the runner can switch output file sets
    between the quench phase (``suffix='_quench'``) and production (``suffix=''``).

    Parameters
    ----------
    suffix : str
        Inserted before the extension: ``''`` -> ``<outname>.dcd`` / ``.log``;
        ``'_quench'`` -> ``<outname>_quench.dcd`` / ``.log``.
    append : bool
        Append to (rather than truncate) the DCD/log -- used when a restart
        resumes this phase, so the log header is not re-written.
    total_steps : int, optional
        Value reported as the run length for the log's remaining-time/speed
        columns; defaults to ``cfg.md_steps``. Each phase keeps its own step
        clock (the quench clock is reset before production), so this is the
        phase length, not a grand total.
    checkpoint : bool
        Whether to write the ``<outname>.chk`` checkpoint. The quench phase sets
        this ``False`` -- it is short and never restarted, so the checkpoint only
        ever holds production state and a restart resumes production cleanly.
    trajectory : bool
        Whether to attach the standard full-system ``<outname>.dcd`` reporter. The
        CSP nascent-only path sets this ``False`` and attaches its own
        :class:`NascentDCDReporter` afterwards, so the trajectory file is opened once
        (no double-open of the same path).
    """
    if total_steps is None:
        total_steps = cfg.md_steps

    # Checkpoint frequency (nstchk) is independent of the trajectory frequency
    # (nstxout); nstchk defaults to nstxout when not set in the config.
    simulation.reporters = []
    if checkpoint:
        simulation.reporters.append(mm.app.CheckpointReporter(cfg.checkpoint_path(), cfg.nstchk))
    if trajectory:
        simulation.reporters.append(
            mm.app.DCDReporter(cfg.output_path(suffix + '.dcd'), cfg.nstxout,
                               enforcePeriodicBox=bool(cfg.pbc), append=append))
    # topo.topoReporter writes a clean, fixed-width log: each float column uses
    # log_precision decimals and every column is padded to log_width characters so
    # the columns line up. Columns are separated by two spaces (aligned and still
    # machine-parsable via topo.reporter.readOpenMMReporterFile).
    simulation.reporters.append(
        topo.topoReporter(cfg.output_path(suffix + '.log'), cfg.nstlog,
                          precision=cfg.log_precision, width=cfg.log_width,
                          step=True, time=True,
                          potentialEnergy=True, kineticEnergy=True, totalEnergy=True,
                          temperature=True, remainingTime=True, speed=True,
                          totalSteps=total_steps, separator='  ', append=append))


def finalize_simulation(cfg, ctx: RunContext, topology, start_epoch: float) -> None:
    """Save the final checkpoint, write the last conformation, close metadata."""
    simulation = ctx.simulation
    simulation.saveCheckpoint(ctx.checkpoint)

    # Write the last conformation as a PDB so it can seed a later run via
    # init_position. Uses the (possibly multi-copy) simulation topology.
    final_pdb = cfg.output_path('_final.pdb')
    last_positions = simulation.context.getState(
        getPositions=True, enforcePeriodicBox=bool(cfg.pbc)).getPositions()
    with open(final_pdb, 'w') as fh:
        mm.app.PDBFile.writeFile(topology, last_positions, fh)
    if not getattr(cfg, 'quiet', False):
        print(f"Wrote last conformation to {final_pdb}")

    topo.runinfo.write_run_end(ctx.runinfo_path, simulation=simulation,
                               start_epoch=start_epoch, final_structure=final_pdb)
    if not getattr(cfg, 'quiet', False):
        print("--- Finished in %s seconds ---" % (time.time() - start_epoch))
