# Proposal

> **Status:** design approved by Quyen, 2026-12-26. No code written yet. Work on branch `feat/tis-mrna`.

## Why

TOPO has three models for disordered regions (`bt`, `calvados2`, `hps_urry`) but only one mobile RNA chain, the three-bead TIS model, which attracts protein by charge only. CALVADOS and HPS each come with their own RNA model. Adding these two lets a user keep protein and RNA within one model family.

## What Changes

- Add the key `rna_model = tis | calvados2 | hps_urry` to `md.ini`. The default is `tis`.
- Add the CALVADOS RNA chain, two beads per nucleotide (Yasuda et al. 2025; parameters from the authors' code).
- Add the HPS RNA chain, one bead per nucleotide (Regy et al. 2020; parameters from the `cosmo` package).
- Add one λ file for each RNA model in `topo/parameters/data/rna/`: `tis.yaml` (all zero), `calvados2.yaml` and `hps_urry.yaml`. The protein files in `data/idr/` do not change.
- Pair each IDR model with exactly one RNA model:

| `disordered: model:` | `rna_model` | Protein–RNA short-range term |
|---|---|---|
| `bt` | `tis` | λ = 0, as now |
| `calvados2` | `calvados2` | λ = (CALVADOS 2 residue λ + RNA bead λ) / 2 |
| `hps_urry` | `hps_urry` | λ = (HPS-Urry residue λ + HPS-KR nucleotide λ) / 2 |

- Stop with an error for any other pair.
- Move the present RNA code into one class for each RNA model, with shared code for reading a sequence and placing the RNA.
- **BREAKING:** `calvados2` or `hps_urry` together with RNA and no `rna_model` runs with TIS today. It will stop with an error that names the key to add. No test, tutorial or Chaperna input uses this combination.

Not included: several RNA chains in one system, base pairing, new parameter fitting, mixing of RNA models (for example CALVADOS λ on TIS bases), and RNA in co-translational runs.

## Capabilities

### New Capabilities

- `rna-model-selection`: the `rna_model` key, the allowed pairs, the source of the protein–RNA λ, and the errors.
- `calvados2-rna-model`: the two-bead chain.
- `hps-urry-rna-model`: the one-bead chain.

### Modified Capabilities

- `rna-chain-model`: requirements that describe the TIS chain now say so.
- `rna-interactions`: λ, bead sizes, charges and exclusions of RNA pairs come from the RNA model; the present values are kept for `tis`.

## Impact

- **Code:** `topo/core/rna.py`, `topo/core/models.py`, `topo/core/system.py` (exclusions only), `topo/utils/config.py`, `topo/engine.py`, `scripts/make_idr_lambda_tables.py` and three λ files in `topo/parameters/data/rna/`, `topo/parameters/rna_parameters.py` (renamed `rna_tis.py`), new `rna_calvados2.py` and `rna_hps_urry.py`, tests, docs and tutorials.
- **Protein-only runs, and `bt` or fully folded protein with TIS RNA:** same energies as before.
