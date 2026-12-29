# Tasks

> **Status: implemented on `feat/csp-cold-start`, 2026-12-29; the end-to-end check on a GPU is still to run.** Templates exist for all four shipped ribosomes, not only the human one. The branch is a worktree at `src/topo-coldstart` on Roar; `main` and `feat/tis-mrna` are untouched.

> **Canonical copy.** A read-only copy for the owner lives in the chaperna vault at `openspec/changes/csp-equilibrium-cold-start/`; changes are made here.


Branch `feat/csp-cold-start`, from `dev`. Each group is one commit with the suite green at its end.

## 1. Template format and loader

- [x] 1.1 Read a template PDB into an `(N, 3)` array in nm, N-terminus first, and parse the ribosome name and SHA-256 from its REMARK lines.
- [x] 1.2 Validate on load: consecutive distances within 10% of the CG bond length, every bead at least a stated clearance from the nearest ribosome bead, and the ribosome checksum equal to the structure in use. Each failure raises an error naming the file and the offending residue.
- **Verify**: unit tests cover a good template, a short bond, a buried bead and a foreign ribosome; each error message names the file.

## 2. Seeding from a template

- [x] 2.1 Place the template so its last row sits on the run's P-site target, without rotation.
- [x] 2.2 For `L0` greater than the template, extend straight outward from its outermost two beads at the CG bond length; for `L0` smaller, take its last `L0` rows.
- [x] 2.3 Replace the straight layout in the bead path; keep it in the cylinder runner and for `L0 = 1`.
- **Verify**: seeded structures at `L0` = 30, 60 and 900 have correct bond lengths and no bead closer to the ribosome than the floor; `L0 = 1` is byte-identical to before.

## 3. Control file

- [x] 3.1 Resolve the template automatically beside the ribosome file, with `cold_start_pdb` as an override.
- [x] 3.2 With an explicit ribosome and `L0 > 1` and no template, abort with a message naming both paths it looked at. No fallback.
- **Verify**: a run without a template fails before any MD; one with it starts.

## 4. Building a template

- [x] 4.1 A tool that takes a finished synthesis output root and a length, keeps the last `N` residues of that length's final structure, and writes the template with its provenance.
- [x] 4.2 Refuse to build from a run whose ribosome differs from the one the template is named for.
- **Verify**: a template built from the a006 `L1grow` run loads cleanly and reproduces its source coordinates.

## 5. A template for every shipped ribosome (Quyen, 2026-12-29)

- [x] 5.1 Grow 4c5c from residue 1 to 60 against each of the four structures, 5 to 7 minutes each on a P100, no `[stability]` line in any of them.
- [x] 5.2 Cut a 60-residue template from each and commit it beside its structure. Closest approach to the ribosome: E. coli 0.360 nm, yeast 0.453, N. crassa 0.456, human 0.426, against a 0.20 nm floor and the 0.117 nm of the straight layout.
- [x] 5.3 The full `*_model_cg.pdb` models have no template, since the lookup and the checksum are per file. Decided 2026-12-29: ship none. `*_model_cg.pdb` is the re-truncation master and the `ribosome` key takes a truncated file, so no run points at one. The case that does arise is a user's own crop from `truncate_ribosome.py`, which cannot be shipped for; `ribosome_preparation.md` now says such a crop needs its own template and gives the command. Confirm or overrule.
- **Verify**: **passed, 2026-12-29.** JMJD3 from residue 900 on the human 60S ran all three residues at dt = 0.015 ps with no `[stability]` line, where the straight layout needed three halvings and never finished one. Job 59198628, 4 min 17 s.

## 6. A collinear seed is its own failure (found 2026-12-29)

The first `L0 = 900` run still died, with an infinite or NaN energy at the minimization starting point. The cause was the extension itself: laid perfectly straight, every bond angle is 180 degrees and the angle force is singular. That is why `core.cold_start_positions` carries a transverse zig-zag.

- [x] 6.1 Give the extended residues the same zig-zag, on the same scale. Superseded 2026-12-29: the amplitude is no longer copied from `core` but derived from the 130 degree basin, which also keeps the bonds exact (section 7).
- [x] 6.2 Reject three beads straighter than 179.4 degrees in `validate`, so this cannot pass the checks again.

## 7. The part of the chain that has already emerged

The template covers the tunnel. Everything past the exit is a zig-zag along +x, so at `L0 = 900` the run starts with 840 residues in a 290 nm spike. It is stable, but it is not a conformation the model would ever produce. It was also thought to be slow, at 566 to 634 steps/s against 4,363 in a run grown to the same length, because the spike inflates the nonbonded grid; that comparison was with FRQ, a different protein, force field and ribosome, and both halves of it are now disproven (7.1).

2026-12-29: the zig-zag is now built at `COLD_START_ANGLE_DEG` = 130, the extended basin, with the advance and offset as the legs of one bond, so bonds are exactly 0.381 nm and satisfy `constraints = AllBonds` as they stand. Measured gain: potential energy after the first 500 steps at L = 900 is +7.1499e+03 kJ/mol, against +1.2919e+04 for the earlier 162 degree stretched layout. The spike itself is unchanged in kind, so 7.1 and 7.3 stand.

- [x] 7.1 Measure how long the extended part takes to collapse, and what the speed is once it has. Done 2026-12-29, job 59202524: 6.00 h on one T4, L = 900 to 908 at the production `scale_factor`, 279 ns, no stability line. Rg over residues 1-840 falls from 77.7 nm to 10.0 +/- 1.9 nm, half the fall by 14 ns and 90 % by 91 ns, still swinging 5.7 to 15.0 nm at 309 ns, so a plateau by eye and not by a test. Stage 3 holds 861 to 869 steps/s throughout while Rg falls 7.8x: the spike costs no speed, which the paired test at residue 180 (a006, job 59202145) found independently.
- [x] 7.2 Decide whether a late start should also seed the emerged residues, from an off-ribosome structure of the same protein, rather than a line. Decided no (Quyen, 2026-12-29): the starting ensemble of the emerged part is accepted as the price of starting late, so no off-ribosome seeding is planned.
- [x] 7.3 Say in the docs that a late start is an assumption about the starting ensemble, not a prediction. Done 2026-12-29: a warning box closes section 7 of the synthesis guide, naming what is absent from the starting state and saying to start from `L0 = 1` for any claim about how the chain reached that length.

## 8. Documentation

- [x] 8.1 Record the format, the organism dependence and the failure modes in the synthesis usage guide, and note the removal in the changelog. Done 2026-12-29: section 7 of `continuous_synthesis.md`, the `cold_start_pdb` and `L0` rows in `synthesis_control.rst`, and two changelog entries under Unreleased, one of them marked BREAKING for the abort.
