# Tutorial A.8: An RNA chain

**Goal:** simulate an unstructured RNA from its sequence and measure its radius of
gyration (Rg).

**Time:** about 2 minutes on a T4 GPU.

**Prerequisite:** [Tutorial A.1](A1_single_domain.md) for the runner and
[Tutorial A.4](A4_multicopy.md) for many copies in one run.

![rU30 relaxing from its generated starting chain](img/process.gif)

*One rU30 chain with `tis` during the first 0.9 ns, from the generated start. Orange: phosphate. Grey: sugar. Green: base.*

---

## The model in brief

TOPO has three RNA models, chosen with `rna_model`. This tutorial uses `tis`, the default, and
shows [how to switch](#choose-another-rna-model). In `tis`, each nucleotide has three beads: phosphate (P), sugar (S) and base (B). One more phosphate
follows the last nucleotide, so N nucleotides give 3N + 1 beads. Neighbouring bases stack,
phosphates repel each other, and all beads have a hard core. There is **no base pairing**: use
this model for unstructured RNA only. Details: [Unstructured RNA](../usage/model_theory.rst).

![Beads of the three RNA models](img/bead_models.png)

*Three nucleotides in each model (not to scale). Solid lines are bonds, dotted lines are stacking. The orange beads carry the charge, −1 each, except the extra P of `tis`, which has none.*

## Files in this folder

| File | Role |
|------|------|
| `md.ini` | Simulation settings, with the RNA sequence. |
| `rg.py` | Computes Rg after the run. |

There is no PDB file and no `domain.yaml`: everything follows from the sequence.

## The input

```ini
rna_sequence = UUUUUUUUUUUUUUUUUUUUUUUUUUUUUU   ; 5' to 3', or the path of a FASTA file
rna_model = tis
rna_seed = 1
tcoupl = yes
ref_t = 293.15
```

- `rna_sequence`: A, C, G and U; T is read as U.
- `rna_model`: `tis`, `calvados2` or `hps_urry`.
- `rna_seed`: sets the shape of the generated starting chain. Without it the seed is random; the
  value used is saved in `traj/traj_rna.json`.
- With `tis`, `ref_t` also sets the stacking energy, so the temperature must stay constant. A run with
  `anneal = yes` stops with an error, and so does a restart at another `ref_t`.

All options are listed in [Simulation control options](../usage/simulation_control.rst).

## Run it

```bash
topo-mdrun -f md.ini
python rg.py
```

Besides the usual files (see [Tutorial A.3](A3_restart.md)), `traj/` holds `traj_start.pdb` (the
starting chain) and `traj_rna.json`, a small text record of the RNA model, sequence, seed and
number of beads. The simulation does not read it; `rg.py` does, and with the seed you can rebuild
the same starting chain.

## What to look for

```
Rg in ten blocks of the run (A): 26.8 26.7 26.7 26.7 26.7 26.7 26.9 26.9 26.7 26.8
160 frames, 100 copies
Rg = 26.76 +/- 0.05 A
```

- **How `rg.py` works.** It discards the first 20% of the frames, averages the mass-weighted Rg over
  time within each copy, and reports the mean of the copies. The error is the standard error over
  the 100 copies, which are independent.
- **Is the run long enough?** The generated chain starts extended. Here the blocks show no drift:
  the start is forgotten within the first block. If the first blocks differ from the later ones,
  discard more frames with `--skip` or run longer.

![Rg against time, and Rg of the three models](img/rg.png)

*Left: Rg of three single copies and the mean of all 100. The single chains fluctuate widely; the mean is steady. Right: Rg of the [three models](#choose-another-rna-model) in this demo (error bars, standard error over the copies) and the measured value. The figure comes from a repeat of the runs, so its values differ slightly from the numbers on this page.*

This is rU30 at 20 °C. The measured value is 26.8 ± 0.6 Å, and the published simulation of the
model gives 26.29 Å (Zhang, Maity and Nguyen, *Biophys. J.* 125, 3456, 2026).

## Choose another RNA model

Change two lines of `md.ini`, so that the new run does not overwrite the first one:

```ini
rna_model = calvados2          ; or hps_urry
output_dir = traj_calvados2
```

```bash
topo-mdrun -f md.ini
python rg.py --run traj_calvados2
```

| `rna_model` | Beads per nucleotide | Stacking | Does the sequence matter? | Rg of rU30 in this demo (Å) |
|---|---|---|---|---|
| `tis` | 3 | yes | yes | 26.76 ± 0.05 |
| `calvados2` | 2 | yes | no | 26.80 ± 0.06 |
| `hps_urry` | 1 | no | yes, weakly | 26.16 ± 0.04 |

- **Which one?** See [Which RNA model should I use](../usage/model_theory.rst).
- **For RNA with a disordered protein the choice is fixed.** The RNA model must match the IDR
  model: `bt` with `tis`, `calvados2` with `calvados2`, `hps_urry` with `hps_urry`.
- **The published sizes differ from these.** They are 28.8 Å for `calvados2` and 27.0 Å for
  `hps_urry`. TOPO gives the same values with the published electrostatics, but its own shorter
  cutoff makes these chains smaller. See [Unstructured RNA](../usage/model_theory.rst).

## Limit: one RNA chain per system

A system can contain only one RNA chain (one strand). Two or more RNA chains that interact
with each other, such as a duplex, are not supported. `n_copies` is something else: it runs
independent copies of the whole system, and the RNA of one copy does not feel the RNA of
another.

Limits of the model and planned extensions are listed in
[Unstructured RNA](../usage/model_theory.rst).

## Try next

- **Another sequence.** With `tis`, use 30 A's. Adenines stack more strongly than uracils; a
  long run gives 25.5 Å.
- **Longer sampling.** The demo is 15 ns per copy. For a measurement use 300 ns
  (`md_steps = 20_000_000`).
- **No GPU?** Set `device = CPU` and lower `n_copies` to 5 and `md_steps` to 100_000.
- **RNA with a protein:** [Tutorial A.9](A9_protein_rna.md).
