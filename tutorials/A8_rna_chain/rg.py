"""Mass-weighted radius of gyration of the RNA, averaged over the copies of a run.

    python rg.py [--run traj] [--skip 0.2]
"""
import argparse
import json

import MDAnalysis as mda
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--skip", type=float, default=0.2, help="fraction of frames to discard")
parser.add_argument("--run", default="traj", help="output folder of the run")
args = parser.parse_args()

n = json.load(open(f"{args.run}/traj_rna.json"))["n_beads"]
mass = mda.Universe(f"{args.run}/traj.psf").atoms.masses            # one chain
u = mda.Universe(f"{args.run}/traj_multi.psf", f"{args.run}/traj.dcd")     # all copies
rg = []
for frame in u.trajectory:
    x = frame.positions.reshape(-1, n, 3).astype(float)      # copy, bead, xyz
    x -= np.average(x, axis=1, weights=mass)[:, None]
    rg.append(np.sqrt(np.average((x ** 2).sum(-1), axis=1, weights=mass)))
rg = np.array(rg)                                            # frame, copy
print("Rg in ten blocks of the run (A):", *(f"{b.mean():.1f}" for b in np.array_split(rg, 10)))
rg = rg[int(args.skip * len(rg)):]
per_copy = rg.mean(axis=0)
print(f"{len(rg)} frames, {len(per_copy)} copies")
print(f"Rg = {per_copy.mean():.2f} +/- {per_copy.std(ddof=1) / np.sqrt(len(per_copy)):.2f} A")
