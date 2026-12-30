---
title: "Proposal: one nonbonded force and a bead registry for TOPO"
project: chaperna
tags: [project/chaperna, openspec, topo, force-field, proposal]
date: 2026-12-31
---

# Proposal

> **Status: draft for review by Quyen. Nothing is implemented.** Branch `feat/unified-nonbonded`, from `dev` (`6173292`), worktree `src/topo-unified` on Roar.

> **Canonical copy** in the TOPO repo, `openspec/changes/unified-nonbonded/`. The copy in the chaperna vault has the same text. The scripts and output behind the numbers are in `evidence/` of the TOPO copy.

## Why

TOPO evaluates short-range pairs with three forces and two functional forms:

| Pair | Now | ε (kcal/mol) |
|---|---|---|
| IDR–IDR, IDR–folded | Ashbaugh–Hatch (AH) | 0.2 |
| RNA–any | AH, λ from the RNA model (0 for `tis`) | 0.2 |
| folded–folded, native | 12-10-6 | from the structure |
| folded–folded, non-native | 12-10-6 | 0.000132 |
| ribosome–nascent chain | 12-10-6, separate force | 0.000132 |

- The last two rows are only excluded volume. AH with λ = 0 does the same job.
- Each new kind of bead now needs changes in several places in the code.
- The name `P` means two beads: the `tis` phosphate (Rmin/2 = 1.89 Å) and the ribosome phosphate (6.45 Å).

## What changes

- **AH handles every pair that is not a native contact.** λ = 0 gives excluded volume only.
- **12-10-6 is kept for native contacts only**, as a list, with R and ε from the structure as now.
- **Yukawa** is unchanged.
- **One ε = 0.2 kcal/mol** for all AH pairs. Radii of folded and ribosome beads are multiplied by 0.709, so that their effective size stays close to the present one.
- **Bead registry:** each bead has a unique name and its own mass, charge and Rmin/2. A new bead is added with a file, without code.

## What does not change

- Bonds, angles, torsions, stacking, electrostatics, native contacts, the IDR and RNA λ tables.
- Energies of a fully disordered protein, of RNA alone, and of the two together.

## Impact

- **Physics changes** for folded domains (non-native pairs, contacts with IDRs and RNA) and for the ribosome. `nscale` must be checked again.
- **Chaperna does not use this** (Quyen, 2026-12-30). `topo-prod` follows `main`, so this branch is not merged into `main` or `dev` while chaperna runs depend on them, and only when Quyen says so.
- **Code:** `core/system.py`, `core/models.py`, `core/rna.py`, `utils/nonbonded.py`, `utils/multichain.py`, `csp/ribosome.py`, `parameters/`.

## Branch or new package

A branch is proposed. The bonded terms, native contacts, CSP, analysis and tests stay the same, and a second package would need every later fix twice. If the two models must live side by side for long, a tagged release of the present version does that.
