---
title: "Tasks: one nonbonded force and a bead registry"
project: chaperna
tags: [project/chaperna, openspec, topo, force-field, tasks]
date: 2026-12-31
---

# Tasks

> **Status: approved by Quyen and implemented on 2026-12-31; validation passed; merged into `dev` on 2026-12-31 (`68280e3`), not into `main`.** The last version before it has the tag `pre-unified-nonbonded` (`6173292`).

> **Canonical copy** in the TOPO repo, `openspec/changes/unified-nonbonded/`. The copy in the chaperna vault has the same text. The scripts and output behind the numbers are in `evidence/` of the TOPO copy.

All code tasks are in the TOPO repo, on `feat/unified-nonbonded`. Each group is one commit with the test suite passing.

## 0. Specs

- [x] 0.1 Create the branch and worktree.
- [x] 0.2 Compare the two cores; compute the strain of the native JMJD3 folded domain.
- [x] 0.3 Write the specs.
- [x] 0.4 **Review by Quyen:** approved 2026-12-31. Limit for Q (V5): 0.02, accepted the same day.

## 1. Reference energies

- [x] 1.1 Store energies and forces of the present code (`6173292`), by term, for: folded, mixed, disordered, each RNA model, protein with RNA, ribosome with a nascent chain.

## 2. Bead registry

- [x] 2.1 Reader and checks for bead and pair files; `bead_files` in the control file.
- [x] 2.2 Move the present beads into the registry under the names of D6.
- [x] 2.3 Table of ε and λ by kind of bead (D5), explicit pair entries, and the report.
- **Verify:** every present mass, charge, radius and λ is unchanged.

## 3. Forces off the ribosome

- [x] 3.1 One AH force: R from the radii of the particles, ε and λ from tables by type and kind, explicit R where given.
- [x] 3.2 Native term as a bond list, with charge, switch and periodic box.
- [x] 3.3 Same exclusions in AH and Yukawa.
- [x] 3.4 Remove the 12-10-6 nonbonded force and the interaction groups that split pairs.
- [x] 3.5 Copies: add `CustomBondForce` to `multichain.py`, which does not support it now.
- [x] 3.6 Energy names in the log.
- [x] 3.7 Correct the comments that say OpenMM takes the union of overlapping interaction groups; it counts such pairs twice.
- **Verify:** V1, V2 and V3 off the ribosome.

## 4. Ribosome

- [x] 4.1 Ribosome beads join the AH force; remove the separate 12-10-6 force.
- [x] 4.2 Flexible L24 loop on the same terms; its electrostatics are as before.
- [x] 4.3 Cylinder tunnel: nothing depends on the removed force; it now passes the radii of the chain.
- **Verify:** V2 with the ribosome.

## 5. Documentation

- [x] 5.1 Model theory, "how to add a bead" with a worked example, changelog.

## 6. Validation simulations

- [x] 6.1 V4 speed.
- [x] 6.2 V5 on 1AKE: no difference found, so V6 is not needed.
- [x] 6.3 V7 quench of 1AKE, V8 mixed protein, V10 RNA alone.
- [x] 6.3b V9 full-length synthesis, 10 runs for each version, and V10 repeats of `tis` with protein: no difference found.
- [x] 6.3c Review (R1–R8 in `design.md`): all comments answered.
- [x] 6.4 Report, then **decision by Quyen**: merge into `dev`, 2026-12-31.

## 7. Merge

- [x] 7.1 Tag the version before (`pre-unified-nonbonded`) and merge into `dev` (Quyen, 2026-12-31).
- [ ] 7.2 Merge into `main`, which `topo-prod` and the chaperna runs use: only when Quyen says so.
