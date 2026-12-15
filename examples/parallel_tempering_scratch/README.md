# Parallel tempering (REMD) — from scratch

A **dependency-free** temperature replica-exchange driver:
[`remd_scratch.py`](remd_scratch.py) implements parallel tempering directly on TOPO's public
building blocks (`topo.engine` + OpenMM), with no external sampling library. It is
the readable reference for *how REMD actually works* — copy it when you want full
control of the exchange loop, or when you can't install
[openmmtools](../parallel_tempering_openmmtools) (the managed alternative).

This folder is **self-contained** — inputs, [`md.ini`](md.ini), and the script all
live here. Run from this directory.

## How it works

- Builds the coarse-grained system **once** and shares it across N OpenMM
  `Context`s, one per replica.
- Lays out a **geometric** temperature ladder between `--tmin` and `--tmax`.
- Runs the replicas **in parallel threads** (`--threads`, default: one per
  replica): each cycle steps every replica for `--exchange-interval` steps, then
  attempts nearest-neighbour swaps (alternating even/odd pairs). On CPU each
  replica uses one thread.
- Accepts swaps with the standard Sugita–Okamoto Metropolis criterion,
  `Δ = (β_i − β_j)(U_i − U_j)`. On acceptance it swaps **coordinates** and
  rescales velocities by `√(T_new/T_old)`, so each `Context` stays at a fixed
  temperature — meaning `out/remd_rep00.dcd` is the coldest canonical ensemble,
  `_rep01` the next rung, and so on, **ready for analysis without demultiplexing**.

- Writes the **energy of every saved frame** and the **position of every replica
  on the ladder**, which MBAR and the mixing checks need.
- Saves a **checkpoint** every `--checkpoint-every` cycles. `--restart` continues
  from it, and `--max-hours` stops cleanly before a job's time limit.

[Tutorial C.1](../../tutorials/C1_temperature_remd/README.md) uses this script on
a real protein and shows how to analyse the output with MBAR.

## Contents

| File | Purpose |
| --- | --- |
| [`remd_scratch.py`](remd_scratch.py) | the from-scratch REMD driver |
| [`md.ini`](md.ini) | base MD settings (system, dt, friction, device) |
| `P0CX28_clean.pdb`, `domain.yaml`, `P0CX28_clean_stride.dat` | the demo system |

No extra dependencies beyond OpenMM + TOPO.

## Run

```bash
python remd_scratch.py -f md.ini --tmin 300 --tmax 500 --nreplicas 8 \
    --exchange-interval 1000 --seed 1
```

- `--tmin/--tmax/--nreplicas` — geometric ladder (K); `ref_t` in the `md.ini` is ignored.
- `--exchange-interval` — MD steps between exchange attempts.
- `--cycles` — number of cycles (default: `md_steps // exchange-interval`).
- `--seed` — RNG seed for the Metropolis accept/reject stream (reproducibility).
- `--threads` — replicas run at the same time (default: one per replica).
- `--checkpoint-every`, `--restart`, `--max-hours` — checkpointing and restart.

Keep `nstxout` and `nstlog` in [`md.ini`](md.ini) equal to `--exchange-interval`,
so every saved frame has exactly one energy row. The script warns if they differ.

## Outputs (under `out/`)

| File | Contents |
| --- | --- |
| `remd_repNN.dcd` / `.log` | one trajectory + log per temperature rung (fixed-T ensembles) |
| `remd_energies.dat` | potential energy (kJ/mol) of each rung at each saved frame; row *k* ↔ DCD frame *k* |
| `remd_walkers.dat` | which replica sits at each rung after every cycle (round trips) |
| `remd_remd.log` | exchange log: per-cycle attempts + per-pair acceptance ratios |
| `remd_checkpoint.pkl` | restart checkpoint |
| `remd_repNN_final.pdb` | last frame of each replica (seed for a follow-up run) |
| `remd.psf`, `P0CX28_clean_CA.pdb` | topology / CG reference |

The per-pair acceptance summary is printed at the end and appended to
`remd_remd.log`. Aim for **neighbour acceptance ≈ 0.2–0.4** across the ladder; if
a pair drops below ~0.2, add replicas there or narrow the range.

---

This script needs no OpenMM *extension* at all — it drives the raw OpenMM
`Context` API that `topo.engine` exposes. When you'd rather not hand-roll the
exchange loop, the same TOPO `openmm.System` drops straight into
[openmmtools](../parallel_tempering_openmmtools) or any other OpenMM-compatible
sampler.
