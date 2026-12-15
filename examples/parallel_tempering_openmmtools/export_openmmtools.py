#!/usr/bin/env python3
"""
export_openmmtools.py -- demultiplex an openmmtools REMD NetCDF into per-temperature
DCD trajectories + an energies table, in the SAME format remd_scratch.py writes.

After export, the MBAR analysis of Tutorial C.1 (``analyze_remd.py``) can treat both methods
identically:

    <outdir>/remd_repNN.dcd      configurations sampled at temperature state NN (Å)
    <outdir>/remd_energies.dat   U (kJ/mol) per state; row k <-> DCD frame k
    <outdir>/remd_walkers.dat    replica (walker) index occupying each state
    <outdir>/remd.psf            copy of the CG topology (for convenience)

Only netCDF4 + numpy + mdtraj are used (openmmtools is NOT imported, so this is
safe to run inside a SLURM job without triggering MPI initialisation).

Conventions (openmmtools MultiStateReporter):
    energies[i, r, k]  reduced potential of replica r's configuration at iteration
                       i evaluated in state k (kT units); for NVT u = beta_k * U
    states[i, r]       state index occupied by replica r at iteration i
    positions[i, r]    analysis-particle positions of replica r at iteration i (nm)
Iteration 0 is the initial (unpropagated) configuration and is skipped.

Usage::

    python export_openmmtools.py out/remd_remd.nc --psf out/remd.psf -o out/demux
"""
import argparse
import base64
import re
import shutil
import struct
from pathlib import Path

import netCDF4
import numpy as np
from mdtraj.formats import DCDTrajectoryFile

# Molar Boltzmann constant in kJ/(mol K) (CODATA, as used by OpenMM).
KB_KJ_MOL_K = 0.008314462618


def read_temperatures(ds):
    """Temperatures (K) of each thermodynamic state from the YAML serialization.

    The temperature value is a numpy float64 stored as a base64 ``!!binary`` block.
    """
    grp = ds.groups['thermodynamic_states']
    temps = []
    for k in range(len(grp.variables)):
        var = grp.variables[f'state{k}']
        var.set_auto_chartostring(False)
        text = b''.join(np.asarray(var[:]).ravel()).decode()
        block = text.split('temperature:', 1)[1]
        m = re.search(r'!!binary \|\s*\n\s*(\S+)', block)
        if m:
            temps.append(struct.unpack('<d', base64.b64decode(m.group(1)))[0])
        else:   # plain-number fallback
            temps.append(float(re.search(r'value:\s*([0-9.eE+-]+)', block).group(1)))
    return np.array(temps)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('nc', help='openmmtools storage, e.g. out/remd_remd.nc')
    p.add_argument('--psf', default=None, help='CG topology to copy next to the DCDs')
    p.add_argument('-o', '--outdir', default='out/demux', help='output folder')
    p.add_argument('--chunk', type=int, default=2000,
                   help='iterations read per block (memory control)')
    args = p.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    ds = netCDF4.Dataset(args.nc, 'r')
    temps = read_temperatures(ds)
    betas = 1.0 / (KB_KJ_MOL_K * temps)
    n_states = len(temps)
    last = int(ds.variables['last_iteration'][0])
    n_iter = min(last + 1, ds.variables['positions'].shape[0])
    n_rep = ds.variables['states'].shape[1]
    print(f"{n_states} states, {n_rep} replicas, iterations 1..{n_iter - 1} "
          f"(last_iteration={last})")
    print("ladder (K): " + " ".join(f"{t:.4f}" for t in temps))

    ladder_line = "# ladder (K): " + " ".join(f"{t:.4f}" for t in temps) + "\n"
    fe = open(out / 'remd_energies.dat', 'w')
    fe.write("# potential energy (kJ/mol) of each temperature state at each iteration "
             "(demuxed from openmmtools); row k <-> DCD frame k\n")
    fe.write(ladder_line)
    fe.write("# cycle " + " ".join(f"U_rep{k:02d}" for k in range(n_states)) + "\n")
    fw = open(out / 'remd_walkers.dat', 'w')
    fw.write("# replica (walker) index occupying each temperature state\n" + ladder_line)
    fw.write("# cycle " + " ".join(f"rep{k:02d}" for k in range(n_states)) + "\n")

    dcds = [DCDTrajectoryFile(str(out / f'remd_rep{k:02d}.dcd'), 'w', force_overwrite=True)
            for k in range(n_states)]

    for start in range(1, n_iter, args.chunk):
        stop = min(start + args.chunk, n_iter)
        st = np.asarray(ds.variables['states'][start:stop])            # (b, R)
        u = np.asarray(ds.variables['energies'][start:stop])           # (b, R, K)
        pos = np.asarray(ds.variables['positions'][start:stop])        # (b, R, N, 3) nm
        b = st.shape[0]
        # rep_at[i, k] = replica sitting in state k at iteration i
        rep_at = np.argsort(st, axis=1)
        rows = np.arange(b)[:, None]
        # Physical U of the configuration in state k: u[i, r, k] / beta_k
        U = u[rows, rep_at, np.arange(n_states)[None, :]] / betas[None, :]
        for i in range(b):
            fe.write(f"{start + i:8d} " + " ".join(f"{x:.4f}" for x in U[i]) + "\n")
            fw.write(f"{start + i:8d} " + " ".join(str(r) for r in rep_at[i]) + "\n")
        for k in range(n_states):
            xyz = pos[np.arange(b), rep_at[:, k]] * 10.0                 # nm -> Å
            dcds[k].write(xyz.astype(np.float32))
        print(f"  exported iterations {start}..{stop - 1}", flush=True)

    for d in dcds:
        d.close()
    fe.close()
    fw.close()
    if args.psf:
        shutil.copy(args.psf, out / 'remd.psf')
    print(f"Done -> {out}/ (remd_repNN.dcd, remd_energies.dat, remd_walkers.dat)")


if __name__ == '__main__':
    main()
