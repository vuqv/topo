"""Protein-RNA contacts, and native contacts kept by the protein, in one run.

    python contacts.py md_sequence.ini

A protein-RNA contact is a residue-bead pair within 1.2 times its contact distance. A native
contact is a pair of CA atoms closer than 8 A in the input structure and at least four
residues apart; it is kept while the distance is below 1.2 times the native one. This is a
geometric measure, not the list of native contacts in TOPO's force field. All frames are
used. Errors are the standard error over the copies.
"""
import json
import sys
from pathlib import Path

import MDAnalysis as mda
import numpy as np

import topo

cfg = topo.read_simulation_config(sys.argv[1], verbose=False)
out = Path(cfg.output_dir)
record = json.loads((out / "traj_rna.json").read_text())
first, box = record["first_bead"], 10 * cfg.box_dimension[0]
kwargs = dict(cfg.rna_kwargs(), seed=record["seed"], minimize=False, check_forces=False)
model = topo.models.buildProteinRNAModel(cfg.pdb_file, **kwargs)
contact = 10 * model.contactDistances()[:first, first:]
native = mda.Universe(str(out / f"{Path(cfg.pdb_file).stem}_CA.pdb")).atoms.positions
native_d = np.linalg.norm(native[:, None] - native[None], axis=-1)
i, j = np.triu_indices(first, 4)
i, j = i[native_d[i, j] < 8], j[native_d[i, j] < 8]

u = mda.Universe(str(out / "traj_multi.psf"), str(out / "traj.dcd"))
bound, kept, touched = [], [], np.zeros(first)
for frame in u.trajectory:
    x = frame.positions.reshape(-1, model.n_atoms, 3).astype(float)     # copy, bead, xyz
    for copy in x:
        d = copy[:first, None] - copy[None, first:]
        d -= box * np.round(d / box)                                    # nearest image
        hit = np.linalg.norm(d, axis=-1) < 1.2 * contact
        touched += hit.any(1)
        bound.append(hit.any())
        kept.append((np.linalg.norm(copy[i] - copy[j], axis=-1) < 1.2 * native_d[i, j]).mean())
bound = np.array(bound).reshape(len(u.trajectory), -1)
kept = np.array(kept).reshape(bound.shape)
error = lambda per_copy: per_copy.std(ddof=1) / len(per_copy) ** 0.5 if len(per_copy) > 1 else np.nan
charge = np.array(model.particles_charge[:first])
print(f"{bound.shape[0]} frames, {bound.shape[1]} copies")
print(f"protein and RNA in contact: {100 * bound.mean():.1f} +/- {100 * error(bound.mean(0)):.1f}% of the frames")
print(f"  first saved frame: {100 * bound[0].mean():.0f}% of the copies;",
      "quarters of the run:", ", ".join(f"{100 * q.mean():.0f}%" for q in np.array_split(bound, 4)))
print(f"native contacts kept by the protein: {100 * kept.mean():.1f} +/- {100 * error(kept.mean(0)):.1f}%")
touched /= bound.size
for name, group in (("positive", charge > 0), ("neutral", charge == 0), ("negative", charge < 0)):
    print(f"contact probability per {name} residue: {touched[group].mean():.3f}")
