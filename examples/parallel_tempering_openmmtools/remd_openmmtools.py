#!/usr/bin/env python3
"""
remd_openmmtools.py -- parallel-tempering REMD via openmmtools.multistate.

Built on TOPO's public building blocks: the ``md.ini`` system is built with
``topo.engine.build_system`` and handed to openmmtools' ParallelTemperingSampler.
The same script is used in Tutorial C.1 (tutorials/C1_temperature_remd), which also
shows how to analyse the output with MBAR.

Requires openmmtools: ``conda install -c conda-forge openmmtools`` (MPI optional).

Features
--------
* FULL TRAJECTORY STORAGE: every CG bead is registered as an analysis particle,
  so positions of every replica are written at EVERY iteration (the example only
  had coordinates every ``cycles // 10`` iterations -> ~10 frames, useless for
  P(Q)). Velocities are not stored per iteration (``velocity_interval=0``); the
  checkpoint file still keeps full positions+velocities for restart.
* Online MBAR disabled (``online_analysis_interval=None``): with 1e5 iterations
  the default every-200-iterations MBAR becomes the bottleneck. Do MBAR offline.
* MPI parallel: launch with ``mpirun -np <nreplicas>``; openmmtools distributes
  replica propagation over ranks. Each Context is pinned to ONE CPU thread.
  The system is built on rank 0 only (TOPO writes .psf/.pdb files) and broadcast
  to the other ranks as serialized XML.
* ``--restart``: resume from the NetCDF checkpoint (``from_storage``).
* ``--max-hours``: stop at a checkpoint boundary before the wall-time limit.

Outputs (under the md.ini ``output_dir``)
    <outname>_remd.nc              energies u[iter, replica, state], state
                                   assignments, per-iteration positions (all beads)
    <outname>_remd_checkpoint.nc   full positions+velocities every
                                   --checkpoint-interval iterations (restart)
    <outname>.log                  openmmtools iteration log
    <outname>.psf, *_CA.pdb        CG topology / reference (from TOPO build)

Convert to per-temperature DCDs + energies table with ``export_openmmtools.py``.

Run::

    python remd_openmmtools.py -f md.ini --tmin 300 --tmax 500 --nreplicas 8 \
        --exchange-interval 1000 --cycles 100
    # in parallel, one process per replica:
    mpirun -np 8 python remd_openmmtools.py ...  (same options)
    # resubmit after a time-out:
    mpirun -np 10 python remd_openmmtools.py ... --restart
"""
import argparse
import logging
import os
import sys
import time

# One OpenMM CPU thread per process; parallelism comes from MPI ranks.
os.environ.setdefault('OPENMM_CPU_THREADS', '1')

import openmm as mm
from openmm import unit

from topo import engine
from topo.utils.config import read_simulation_config

try:
    import mpiplus
    from openmmtools import states, mcmc, cache
    from openmmtools.multistate import ParallelTemperingSampler, MultiStateReporter
except ImportError:
    sys.exit("openmmtools is required: conda install -c conda-forge openmmtools")


def parse_args():
    parser = argparse.ArgumentParser(
        prog="remd_openmmtools.py",
        description="Parallel-tempering REMD on a TOPO CG model via openmmtools.")
    parser.add_argument('-input', '-f', required=True,
                        help='simulation config file (md.ini) -- supplies the system')
    parser.add_argument('--tmin', type=float, required=True, help='lowest T (K)')
    parser.add_argument('--tmax', type=float, required=True, help='highest T (K)')
    parser.add_argument('--nreplicas', type=int, required=True, help='number of rungs')
    parser.add_argument('--exchange-interval', type=int, default=1000,
                        help='MD steps per iteration between exchanges (default 1000)')
    parser.add_argument('--cycles', type=int, default=None,
                        help='total iterations (default: md_steps // exchange-interval)')
    parser.add_argument('--checkpoint-interval', type=int, default=100,
                        help='iterations between full checkpoints (default 100)')
    parser.add_argument('--max-hours', type=float, default=None,
                        help='stop at a checkpoint boundary after this many hours')
    parser.add_argument('--restart', action='store_true',
                        help='resume from the existing <outname>_remd.nc storage')
    if len(sys.argv) == 1:
        parser.print_help()
        sys.exit(0)
    return parser.parse_args()


def build_on_root(cfg, mpicomm):
    """Build the TOPO system on rank 0 only and broadcast (system XML, positions).

    ``engine.build_system`` writes the CG .psf/.pdb; letting every MPI rank do that
    concurrently into the same folder would race on those files.
    """
    rank = 0 if mpicomm is None else mpicomm.rank
    payload = None
    if rank == 0:
        built = engine.build_system(cfg)
        pos_nm = built.positions.value_in_unit(unit.nanometer) \
            if unit.is_quantity(built.positions) else built.positions
        payload = (mm.XmlSerializer.serialize(built.system),
                   [tuple(map(float, p)) for p in pos_nm])
    if mpicomm is not None:
        payload = mpicomm.bcast(payload, root=0)
    system = mm.XmlSerializer.deserialize(payload[0])
    positions = unit.Quantity(payload[1], unit.nanometer)
    return system, positions


def main():
    args = parse_args()
    wall_start = time.time()
    # mpiplus treats SLURM_PROCID, which SLURM sets in every job, as an MPI launch,
    # so a plain `python remd_openmmtools.py` inside a SLURM job would try to start
    # MPI and abort. Use MPI only when an MPI launcher set a rank variable.
    if not any(v in os.environ for v in ('OMPI_COMM_WORLD_RANK', 'PMI_RANK',
                                         'PMIX_RANK', 'MPI_LOCALRANKID')):
        mpiplus.mpiplus.disable_mpi = True
    mpicomm = mpiplus.get_mpicomm()
    rank = 0 if mpicomm is None else mpicomm.rank
    nranks = 1 if mpicomm is None else mpicomm.size

    cfg = read_simulation_config(args.input)
    if rank == 0:
        cfg.prepare_output_dir()
        print(f"OpenMM version: {mm.__version__}; MPI ranks: {nranks}", flush=True)
    if mpicomm is not None:
        mpicomm.barrier()

    # openmmtools logs per-iteration progress through stdlib logging -> file (rank 0).
    if rank == 0:
        handler = logging.FileHandler(cfg.output_path('.log'),
                                      mode='a' if args.restart else 'w')
        handler.setFormatter(logging.Formatter('%(asctime)s  %(levelname)-7s  %(message)s',
                                               datefmt='%Y-%m-%d %H:%M:%S'))
        root = logging.getLogger()
        root.setLevel(logging.INFO)
        root.addHandler(handler)

    tau_t = cfg.tau_t if cfg.tau_t is not None else 0.05 / unit.picoseconds
    cycles = args.cycles if args.cycles is not None else max(1, cfg.md_steps // args.exchange_interval)

    # Pin the device from md.ini; CPU contexts get exactly one thread.
    platform, properties = cfg.make_platform()
    if platform.getName() == 'CPU':
        properties = {'Threads': '1'}
    cache.global_context_cache = cache.ContextCache(platform=platform,
                                                    platform_properties=properties)

    storage_path = cfg.output_path('_remd.nc')

    if args.restart:
        reporter = MultiStateReporter(storage_path, open_mode='a',
                                      checkpoint_interval=args.checkpoint_interval)
        sampler = ParallelTemperingSampler.from_storage(reporter)
        if rank == 0:
            print(f"Restarting from iteration {sampler.iteration} of {cycles}", flush=True)
    else:
        system, positions = build_on_root(cfg, mpicomm)
        n_particles = system.getNumParticles()

        ref_state = states.ThermodynamicState(system=system,
                                              temperature=args.tmin * unit.kelvin)
        box_vectors = system.getDefaultPeriodicBoxVectors() if cfg.pbc else None
        sampler_state = states.SamplerState(positions=positions, box_vectors=box_vectors)

        move = mcmc.LangevinDynamicsMove(timestep=cfg.dt,
                                         collision_rate=tau_t,
                                         n_steps=args.exchange_interval,
                                         reassign_velocities=False)

        sampler = ParallelTemperingSampler(mcmc_moves=move,
                                           number_of_iterations=cycles,
                                           online_analysis_interval=None)
        reporter = MultiStateReporter(
            storage_path,
            checkpoint_interval=args.checkpoint_interval,
            analysis_particle_indices=tuple(range(n_particles)),  # all CG beads
            position_interval=1,      # analysis positions every iteration
            velocity_interval=0)      # no per-iteration velocities (checkpoint keeps them)
        sampler.create(thermodynamic_state=ref_state,
                       sampler_states=sampler_state,
                       storage=reporter,
                       min_temperature=args.tmin * unit.kelvin,
                       max_temperature=args.tmax * unit.kelvin,
                       n_temperatures=args.nreplicas)
        if cfg.minimize:
            sampler.minimize()

    if rank == 0:
        temps = [s.temperature.value_in_unit(unit.kelvin) for s in sampler._thermodynamic_states]
        print("Temperature ladder (K): " + ", ".join(f"{t:.2f}" for t in temps))
        print(f"{cycles} iterations x {args.exchange_interval} steps; "
              f"checkpoint every {args.checkpoint_interval} iterations", flush=True)

    # Run in checkpoint-sized chunks so a --max-hours stop lands exactly on a
    # checkpoint (nothing lost on restart). Rank 0 decides; all ranks follow.
    t0 = time.time()
    start_iter = sampler.iteration
    while sampler.iteration < cycles:
        chunk = min(args.checkpoint_interval - sampler.iteration % args.checkpoint_interval,
                    cycles - sampler.iteration)
        sampler.run(n_iterations=chunk)
        stop = False
        if rank == 0:
            it = sampler.iteration
            rate = (it - start_iter) / (time.time() - t0)
            eta_h = (cycles - it) / rate / 3600.0 if rate > 0 else float('nan')
            if it % max(1, cycles // 100) < chunk or it == cycles:
                print(f"  iteration {it}/{cycles} ({100 * it / cycles:5.1f}%)  "
                      f"{rate * args.exchange_interval:.0f} steps/s/replica  ETA {eta_h:.1f} h",
                      flush=True)
            stop = (args.max_hours is not None and
                    (time.time() - wall_start) / 3600.0 > args.max_hours and it < cycles)
        if mpicomm is not None:
            stop = mpicomm.bcast(stop, root=0)
        if stop:
            if rank == 0:
                print(f"--max-hours reached at iteration {sampler.iteration} "
                      f"(checkpoint). Resubmit with --restart.", flush=True)
            break

    if rank == 0 and sampler.iteration >= cycles:
        print(f"Done. NetCDF: {storage_path}", flush=True)
    reporter.close()


if __name__ == '__main__':
    main()
