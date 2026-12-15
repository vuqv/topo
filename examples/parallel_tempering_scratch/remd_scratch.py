#!/usr/bin/env python3
"""
remd_scratch.py -- temperature replica-exchange MD (parallel tempering), hand-written.

A hackable REMD driver built on TOPO's public building blocks (``topo.engine`` +
the ``md.ini`` config): one readable file to copy and edit. The same script is used
in Tutorial C.1 (tutorials/C1_temperature_remd), which also shows how to analyse
the output with MBAR.

Features
--------
* PARALLEL replicas: each replica has its own single-threaded OpenMM Context and
  replicas are propagated concurrently in a thread pool (OpenMM releases the GIL
  inside ``step()``; benchmarked ~linear scaling). Use 1 core per replica.
* Per-frame energy table ``<outname>_energies.dat``: row k holds the potential
  energy (kJ/mol) of every temperature rung at the moment DCD frame k was written
  (end of cycle k, BEFORE the exchange) -- exactly the (U, x) pairs needed for
  WHAM/MBAR reweighting.
* Walker tracking ``<outname>_walkers.dat``: which original walker sits at each
  rung after the exchange step of every cycle (for round-trip diagnostics).
* Checkpoint / restart: every ``--checkpoint-every`` cycles the replica states,
  RNG state, counters and the byte sizes of all output files are saved. On
  ``--restart`` all outputs are truncated back to the checkpoint (so frames written
  after the last checkpoint are never duplicated) and the run continues.
* ``--max-hours``: stop cleanly at a cycle boundary (with a checkpoint) before the
  wall-time limit, so a resubmission with ``--restart`` continues seamlessly.

Each Context stays at a FIXED temperature (configurations are swapped, velocities
rescaled by sqrt(T_new/T_old)), so ``<outname>_repNN.dcd`` is the canonical ensemble
at rung NN -- no demultiplexing needed.

Outputs (under the md.ini ``output_dir``)
    <outname>_repNN.dcd / .log    trajectory + log per temperature rung
    <outname>_energies.dat        U (kJ/mol) per rung, one row per DCD frame
    <outname>_walkers.dat         walker id at each rung after each exchange
    <outname>_remd.log            exchange attempts + per-pair acceptance summary
    <outname>_checkpoint.pkl      restart checkpoint
    <outname>_repNN_final.pdb     final structure per rung
    <outname>.psf, *_CA.pdb       CG topology / reference (from TOPO build)

Run::

    python remd_scratch.py -f md.ini --tmin 300 --tmax 500 --nreplicas 8 \
        --exchange-interval 1000 --cycles 100 --seed 1
    # resubmit after a time-out:
    python remd_scratch.py ... --restart
"""
import argparse
import math
import os
import pickle
import random
import struct
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import openmm as mm
from openmm import unit

import topo
from topo import engine
from topo.utils.config import read_simulation_config

# Molar Boltzmann constant: beta = 1 / (KB_NA * T) in mol/kJ, pairs with kJ/mol.
KB_NA = unit.BOLTZMANN_CONSTANT_kB * unit.AVOGADRO_CONSTANT_NA


def geometric_ladder(t_min, t_max, n):
    """Return ``n`` temperatures (Kelvin, plain floats) spaced geometrically."""
    if n < 2:
        raise SystemExit("need at least 2 replicas for REMD")
    ratio = (t_max / t_min) ** (1.0 / (n - 1))
    return [t_min * ratio ** i for i in range(n)]


def make_replica(cfg, built, temperature, tau_t):
    """One OpenMM ``Simulation`` at ``temperature`` (K), single CPU thread.

    All replicas share ``built.system``; each has its own integrator/Context. The
    thread count is forced to 1 because parallelism comes from running replicas
    concurrently, not from threading inside one tiny CG Context.
    """
    integrator = mm.LangevinIntegrator(temperature * unit.kelvin, tau_t, cfg.dt)
    integrator.setConstraintTolerance(cfg.constraint_tolerance)
    platform, properties = cfg.make_platform()
    if platform.getName() == 'CPU':
        properties = {'Threads': '1'}
    return mm.app.Simulation(built.topology, built.system, integrator,
                             platform, properties)


def attach_replica_reporters(cfg, sim, prefix, total_steps, append):
    """DCD + aligned .log reporters writing to ``<prefix>.dcd`` / ``.log``."""
    sim.reporters = [
        mm.app.DCDReporter(prefix + '.dcd', cfg.nstxout,
                           append=append and os.path.exists(prefix + '.dcd'),
                           enforcePeriodicBox=bool(cfg.pbc)),
        topo.topoReporter(prefix + '.log', cfg.nstlog,
                          precision=cfg.log_precision, width=cfg.log_width,
                          step=True, time=True,
                          potentialEnergy=True, kineticEnergy=True, totalEnergy=True,
                          temperature=True, remainingTime=True, speed=True,
                          totalSteps=total_steps, separator='  ',
                          append=append and os.path.exists(prefix + '.log')),
    ]


def potential_energy(sim):
    """Potential energy of a replica in kJ/mol (plain float)."""
    state = sim.context.getState(getEnergy=True)
    return state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)


def swap_configurations(sim_a, temp_a, sim_b, temp_b, pbc):
    """Exchange coordinates of two replicas, rescaling velocities to each T."""
    state_a = sim_a.context.getState(getPositions=True, getVelocities=True,
                                     enforcePeriodicBox=pbc)
    state_b = sim_b.context.getState(getPositions=True, getVelocities=True,
                                     enforcePeriodicBox=pbc)
    sim_a.context.setPositions(state_b.getPositions())
    sim_a.context.setVelocities(state_b.getVelocities() * (temp_a / temp_b) ** 0.5)
    sim_b.context.setPositions(state_a.getPositions())
    sim_b.context.setVelocities(state_a.getVelocities() * (temp_b / temp_a) ** 0.5)


# --------------------------------------------------------------------------- #
# checkpoint / restart
# --------------------------------------------------------------------------- #
def output_files(base, n):
    """All files appended to during the run (truncated back on restart)."""
    files = [f"{base}_energies.dat", f"{base}_walkers.dat", f"{base}_remd.log"]
    for i in range(n):
        files += [f"{base}_rep{i:02d}.dcd", f"{base}_rep{i:02d}.log"]
    return files


def dcd_frame_count(path):
    """Number of frames in a DCD, from its header (NSET at byte 8)."""
    if not os.path.exists(path) or os.path.getsize(path) < 12:
        return 0
    with open(path, 'rb') as fh:
        fh.seek(8)
        return struct.unpack('<i', fh.read(4))[0]


def write_checkpoint(path, replicas, cycle_done, rng, attempts, accepts, walker_at,
                     base, n, args, temps):
    """Atomically save everything needed to continue after ``cycle_done`` cycles.

    File sizes are recorded AFTER all reporters/flushes of this cycle, so on
    restart truncating to them removes anything written after this checkpoint.
    """
    ckpt = dict(
        cycle_done=cycle_done,
        rng_state=rng.getstate(),
        attempts=list(attempts), accepts=list(accepts), walker_at=list(walker_at),
        current_steps=[sim.currentStep for sim in replicas],
        states=[mm.XmlSerializer.serialize(
            sim.context.getState(getPositions=True, getVelocities=True))
            for sim in replicas],
        # Reporters open their files lazily on first report -> missing = size 0.
        file_sizes={f: (os.path.getsize(f) if os.path.exists(f) else 0)
                    for f in output_files(base, n)},
        dcd_frames=[dcd_frame_count(f"{base}_rep{i:02d}.dcd") for i in range(n)],
        ladder=temps, nreplicas=args.nreplicas,
        exchange_interval=args.exchange_interval,
    )
    tmp = path + '.tmp'
    with open(tmp, 'wb') as fh:
        pickle.dump(ckpt, fh)
    os.replace(tmp, path)


def truncate_outputs(ckpt, base):
    """Cut every output file back to its checkpointed size and fix DCD headers."""
    for f, size in ckpt['file_sizes'].items():
        if not os.path.exists(f):
            continue
        if size == 0:
            os.remove(f)        # not yet written at checkpoint -> start it fresh
            continue
        with open(f, 'r+b') as fh:
            fh.truncate(size)
    for i, nframes in enumerate(ckpt['dcd_frames']):
        dcd = f"{base}_rep{i:02d}.dcd"
        if nframes and os.path.exists(dcd):
            with open(dcd, 'r+b') as fh:   # DCD header: NSET (frame count) at byte 8
                fh.seek(8)
                fh.write(struct.pack('<i', nframes))


def parse_args():
    parser = argparse.ArgumentParser(
        prog="remd_scratch.py",
        description="Temperature replica-exchange MD on TOPO CG models "
                    "(parallel replicas, energies table, restart).")
    parser.add_argument('-input', '-f', required=True,
                        help='simulation config file (md.ini) -- supplies the system')
    parser.add_argument('--tmin', type=float, required=True, help='lowest T (K)')
    parser.add_argument('--tmax', type=float, required=True, help='highest T (K)')
    parser.add_argument('--nreplicas', type=int, required=True, help='number of rungs')
    parser.add_argument('--exchange-interval', type=int, default=1000,
                        help='MD steps between exchange attempts (default 1000)')
    parser.add_argument('--cycles', type=int, default=None,
                        help='total exchange cycles (default: md_steps // exchange-interval)')
    parser.add_argument('--seed', type=int, default=None,
                        help='RNG seed for the Metropolis accept/reject stream')
    parser.add_argument('--threads', type=int, default=None,
                        help='replicas propagated concurrently (default: SLURM_NTASKS '
                             'or SLURM_CPUS_PER_TASK, else nreplicas)')
    parser.add_argument('--checkpoint-every', type=int, default=500,
                        help='cycles between checkpoints (default 500)')
    parser.add_argument('--max-hours', type=float, default=None,
                        help='stop cleanly (with checkpoint) after this many hours')
    parser.add_argument('--restart', action='store_true',
                        help='continue from <outname>_checkpoint.pkl')
    if len(sys.argv) == 1:
        parser.print_help()
        sys.exit(0)
    return parser.parse_args()


def default_threads(nreplicas):
    for var in ('SLURM_NTASKS', 'SLURM_CPUS_PER_TASK'):
        if os.environ.get(var, '').isdigit() and int(os.environ[var]) > 1:
            return min(nreplicas, int(os.environ[var]))
    return nreplicas


def main():
    args = parse_args()
    wall_start = time.time()
    print(f"OpenMM version: {mm.__version__}")

    cfg = read_simulation_config(args.input)
    cfg.prepare_output_dir()
    tau_t = cfg.tau_t if cfg.tau_t is not None else 0.05 / unit.picoseconds
    if cfg.nstxout != args.exchange_interval:
        print(f"WARNING: nstxout ({cfg.nstxout}) != exchange interval "
              f"({args.exchange_interval}); the energies table is per cycle, so DCD "
              f"frames and energy rows will NOT be paired 1:1.")

    built = engine.build_system(cfg)

    temps = geometric_ladder(args.tmin, args.tmax, args.nreplicas)
    betas = [1.0 / (KB_NA * (t * unit.kelvin)).value_in_unit(unit.kilojoule_per_mole)
             for t in temps]
    cycles = args.cycles if args.cycles is not None else max(1, cfg.md_steps // args.exchange_interval)
    total_steps = cycles * args.exchange_interval
    n = args.nreplicas
    nthreads = args.threads or default_threads(n)
    print("Temperature ladder (K): " + ", ".join(f"{t:.2f}" for t in temps))
    print(f"{cycles} cycles x {args.exchange_interval} steps = {total_steps} steps/replica; "
          f"{nthreads} replicas in parallel")

    base = cfg.output_path('')
    ckpt_path = f"{base}_checkpoint.pkl"

    replicas = [make_replica(cfg, built, t, tau_t) for t in temps]

    if args.restart:
        with open(ckpt_path, 'rb') as fh:
            ckpt = pickle.load(fh)
        if [round(t, 6) for t in ckpt['ladder']] != [round(t, 6) for t in temps] or \
                ckpt['exchange_interval'] != args.exchange_interval:
            raise SystemExit("restart ladder / exchange interval differ from checkpoint")
        truncate_outputs(ckpt, base)
        for sim, xml, step in zip(replicas, ckpt['states'], ckpt['current_steps']):
            state = mm.XmlSerializer.deserialize(xml)
            sim.context.setPositions(state.getPositions())
            sim.context.setVelocities(state.getVelocities())
            sim.currentStep = step
        start_cycle = ckpt['cycle_done']
        attempts, accepts = ckpt['attempts'], ckpt['accepts']
        walker_at = ckpt['walker_at']
        rng = random.Random()
        rng.setstate(ckpt['rng_state'])
        print(f"Restarting after cycle {start_cycle} (outputs truncated to checkpoint)")
    else:
        for sim in replicas:
            sim.context.setPositions(built.positions)
        if cfg.minimize:
            print("Minimizing starting structure...")
            replicas[0].minimizeEnergy()
            min_pos = replicas[0].context.getState(getPositions=True).getPositions()
            for sim in replicas:
                sim.context.setPositions(min_pos)
        for sim, t in zip(replicas, temps):
            sim.context.setVelocitiesToTemperature(t * unit.kelvin)
        start_cycle = 0
        attempts, accepts = [0] * (n - 1), [0] * (n - 1)
        walker_at = list(range(n))          # walker id currently at rung i
        rng = random.Random(args.seed)
        ladder_line = "# ladder (K): " + " ".join(f"{t:.4f}" for t in temps) + "\n"
        with open(f"{base}_remd.log", 'w') as fh:
            fh.write("# temperature-REMD exchange log\n" + ladder_line)
            fh.write("# columns: cycle  pair(i,i+1)  dU_kJ/mol  accepted\n")
        with open(f"{base}_energies.dat", 'w') as fh:
            fh.write("# potential energy (kJ/mol) of each rung at each saved frame "
                     "(end of cycle, before exchange); row k <-> DCD frame k\n")
            fh.write(ladder_line)
            fh.write("# cycle " + " ".join(f"U_rep{i:02d}" for i in range(n)) + "\n")
        with open(f"{base}_walkers.dat", 'w') as fh:
            fh.write("# walker id at each rung after the exchange of each cycle\n")
            fh.write(ladder_line)
            fh.write("# cycle " + " ".join(f"rep{i:02d}" for i in range(n)) + "\n")

    for i, sim in enumerate(replicas):
        attach_replica_reporters(cfg, sim, f"{base}_rep{i:02d}", total_steps,
                                 append=args.restart)

    print("REMD started", flush=True)
    t0 = time.time()
    pool = ThreadPoolExecutor(max_workers=nthreads)
    stopped_early = False

    for cycle in range(start_cycle, cycles):
        # 1) Propagate all replicas concurrently (GIL released inside step()).
        list(pool.map(lambda s: s.step(args.exchange_interval), replicas))

        # 2) Energies at the saved frame (before exchange) -> energies table.
        energies = [potential_energy(sim) for sim in replicas]
        with open(f"{base}_energies.dat", 'a') as fh:
            fh.write(f"{cycle:8d} " + " ".join(f"{u:.4f}" for u in energies) + "\n")

        # 3) Neighbour swaps, alternating even/odd pairs each cycle.
        cycle_lines = []
        for i in range(cycle % 2, n - 1, 2):
            j = i + 1
            # Sugita-Okamoto: accept with min(1, exp[(b_i - b_j)(U_i - U_j)]).
            delta = (betas[i] - betas[j]) * (energies[i] - energies[j])
            accepted = delta >= 0.0 or rng.random() < math.exp(delta)
            attempts[i] += 1
            if accepted:
                accepts[i] += 1
                swap_configurations(replicas[i], temps[i], replicas[j], temps[j],
                                    bool(cfg.pbc))
                energies[i], energies[j] = energies[j], energies[i]
                walker_at[i], walker_at[j] = walker_at[j], walker_at[i]
            cycle_lines.append(f"{cycle:8d}  ({i:2d},{j:2d})  "
                               f"{energies[j] - energies[i]:12.3f}  {int(accepted)}")
        with open(f"{base}_remd.log", 'a') as fh:
            fh.write("\n".join(cycle_lines) + "\n")
        with open(f"{base}_walkers.dat", 'a') as fh:
            fh.write(f"{cycle:8d} " + " ".join(str(w) for w in walker_at) + "\n")

        done = cycle + 1
        out_of_time = (args.max_hours is not None and
                       (time.time() - wall_start) / 3600.0 > args.max_hours)
        if done % args.checkpoint_every == 0 or done == cycles or out_of_time:
            write_checkpoint(ckpt_path, replicas, done, rng, attempts, accepts,
                             walker_at, base, n, args, temps)
        if done % max(1, cycles // 100) == 0 or done == cycles:
            rate = (done - start_cycle) / (time.time() - t0)
            eta_h = (cycles - done) / rate / 3600.0
            print(f"  cycle {done}/{cycles} ({100 * done / cycles:5.1f}%)  "
                  f"{rate * args.exchange_interval:.0f} steps/s/replica  ETA {eta_h:.1f} h",
                  flush=True)
        if out_of_time and done < cycles:
            print(f"--max-hours reached after cycle {done}; checkpoint written. "
                  f"Resubmit with --restart.")
            stopped_early = True
            break

    pool.shutdown()

    # Per-pair acceptance summary (cumulative over all segments).
    summary = []
    for i in range(n - 1):
        ratio = accepts[i] / attempts[i] if attempts[i] else 0.0
        summary.append(f"  ({i:2d},{i+1:2d})  {temps[i]:7.2f}<->{temps[i+1]:7.2f} K  "
                       f"{ratio:5.3f}  ({accepts[i]}/{attempts[i]})")
    print("Exchange acceptance ratios:\n" + "\n".join(summary))
    if stopped_early:
        return

    with open(f"{base}_remd.log", 'a') as fh:
        fh.write("\n# per-pair acceptance ratios\n" + "\n".join(summary) + "\n")
    for i, sim in enumerate(replicas):
        pos = sim.context.getState(getPositions=True,
                                   enforcePeriodicBox=bool(cfg.pbc)).getPositions()
        with open(f"{base}_rep{i:02d}_final.pdb", 'w') as fh:
            mm.app.PDBFile.writeFile(built.topology, pos, fh)
    print(f"--- Finished {cycles} cycles in {(time.time() - t0) / 3600:.2f} h (this segment) ---")


if __name__ == '__main__':
    main()
