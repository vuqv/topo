# Tasks

> **Status: design settled with Quyen on 2026-12-29; not yet implemented.** All three open questions are answered below. Implementation waits until Quyen has looked at the L1grow trajectory the template would be cut from. The branch `feat/csp-cold-start` exists as a worktree at `src/topo-coldstart` on Roar; `main` and `feat/tis-mrna` are untouched.

> **Canonical copy.** A read-only copy for the owner lives in the chaperna vault at `openspec/changes/csp-equilibrium-cold-start/`; changes are made here.


Branch `feat/csp-cold-start`, from `dev`. Each group is one commit with the suite green at its end. Nothing here is started.

## 1. Template format and loader

- [ ] 1.1 Read a template PDB into an `(N, 3)` array in nm, N-terminus first, and parse the ribosome name and SHA-256 from its REMARK lines.
- [ ] 1.2 Validate on load: consecutive distances within 10% of the CG bond length, every bead at least a stated clearance from the nearest ribosome bead, and the ribosome checksum equal to the structure in use. Each failure raises an error naming the file and the offending residue.
- **Verify**: unit tests cover a good template, a short bond, a buried bead and a foreign ribosome; each error message names the file.

## 2. Seeding from a template

- [ ] 2.1 Place the template so its last row sits on the run's P-site target, without rotation.
- [ ] 2.2 For `L0` greater than the template, extend straight outward from its outermost two beads at the CG bond length; for `L0` smaller, take its last `L0` rows.
- [ ] 2.3 Replace the straight layout in the bead path; keep it in the cylinder runner and for `L0 = 1`.
- **Verify**: seeded structures at `L0` = 30, 60 and 900 have correct bond lengths and no bead closer to the ribosome than the floor; `L0 = 1` is byte-identical to before.

## 3. Control file

- [ ] 3.1 Resolve the template automatically beside the ribosome file, with `cold_start_pdb` as an override.
- [ ] 3.2 With an explicit ribosome and `L0 > 1` and no template, abort with a message naming both paths it looked at. No fallback.
- **Verify**: a run without a template fails before any MD; one with it starts.

## 4. Building a template

- [ ] 4.1 A tool that takes a finished synthesis output root and a length, keeps the last `N` residues of that length's final structure, and writes the template with its provenance.
- [ ] 4.2 Refuse to build from a run whose ribosome differs from the one the template is named for.
- **Verify**: a template built from the a006 `L1grow` run loads cleanly and reproduces its source coordinates.

## 5. The human 60S template

- [ ] 5.1 Build `8g61_60S_model_cg_trunc_coldstart.pdb` from `L1grow` residue 60 and commit it beside the structure.
- **Verify**: a 12-minute run at `L0 = 900` holds dt = 0.015 ps with no `[stability]` line, which the straight layout never did.

## 6. Documentation

- [ ] 6.1 Record the format, the organism dependence and the failure modes in the synthesis usage guide, and note the removal in the changelog.
