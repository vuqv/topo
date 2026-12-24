# Tasks

Specs approved by Quyen on 2026-12-24. Commits are on branch `feat/tis-mrna`.

## 1. Preparation

- [x] 1.1 Create the branch; verify that TOPO's test suite passes before any change
- [x] 1.2 (done 2026-12-24) Check every value under "Parameters" in the design against the SI tables S1 to S4 (PDF); record each difference in the design and verify that none is left unexplained
- [x] 1.3 Set up a development environment on this branch, separate from the production one on `main`

## 2. Isolated RNA chain

Tests, 2026-12-24: all 45 RNA tests pass (TOPO commit 7cfc3b3), and all 172 earlier TOPO tests pass (commit da05f19; only a test file changed since).

- [x] 2.1 Add the RNA bead types and parameter tables; verify with a test that the ribosome entries are unchanged and that U0 at 300 K matches the spec
- [x] 2.2 Build the chain and its starting coordinates from a sequence; verify the 3N + 1 bead count and the error for an unknown base
- [x] 2.3 Add bonds and angles; verify single-term energies against hand-computed values, including the factor of 2
- [x] 2.4 Add stacking; verify the N − 1 count, the energy at the minimum, dihedral periodicity and the use of the terminal phosphate
- [x] 2.5 Add AH (λ = 0), Yukawa and the 1-2 exclusion list; verify the energies in the spec and the P(i)–P(i+1) repulsion
- [x] 2.6 Support several copies and reject temperature changes; verify that two copies give twice the energy and that a quench stops with an error
- [x] 2.7 Document the model in `docs/usage/model_theory.rst`; verify that the docs build

## 3. Validation of the isolated chain

3.1, dinucleotide stacking free energies against SI Figs. S21 to S36, was dropped (Quyen, 2026-12-24).

- [x] 3.2 (2026-12-24, see "Validation" in the design) rU30 and rA30 with the paper's reduced charge, no Mg²⁺, 100 mM salt: compare Rg with the paper (26.29 and 25.40 Å) and experiment (26.8 ± 0.6 and 24.5 ± 0.3 Å); verify by a report with block errors
- [x] 3.3 (2026-12-24, see "Validation" in the design) Repeat 3.2 with charge −1; verify that the shift in Rg is reported
- [x] 3.4 (rU30, 2026-12-24: 15 fs is fine) Test 15 fs, then 10–12 fs if needed; verify stable runs and energy conservation without a thermostat
- [x] 3.5 (2026-12-24: go on to group 4, charge −1) Quyen reviews the results and decides whether to go on to group 4

## 4. RNA with protein

Code, tests and docs written on 2026-12-24 (TOPO commits 030ada4 and 9cce38a). All 45 RNA tests, 15 mixed-system tests and the 172 earlier TOPO tests pass, and the docs build. The stored energy snapshot was not regenerated.

Revised 2026-12-24: AH written in R (91f737d) and one Rmin/2 per RNA bead (86f40e8); all 232 tests pass and the run of 4.4 was repeated.

- [x] 4.1 Add the two AH groups, limit the 12-10-6 to folded–folded pairs and merge the exclusion lists; verify against an independent pair-by-pair calculation for folded, mixed and fully disordered proteins
- [x] 4.2 Create AH for a fully folded protein when RNA is present; verify that no RNA pair is evaluated by the 12-10-6
- [x] 4.3 Verify that all earlier tests and the stored energy snapshot pass unchanged without RNA
- [x] 4.4 (2026-12-24, P0CX28 with rU30) Run a short simulation of a mixed protein with RNA; verify that it is stable and that no beads overlap
- [ ] 4.5 (documentation done; the spec `intrinsically-disordered-regions` still describes the older `idr_scale` form and waits for its open change `idr-lambda-form` to be archived) Document the pair table and force groups, and update the spec `intrinsically-disordered-regions`; verify with `openspec validate --strict`
- [x] 4.6 (2026-12-24, TOPO ea861b2) Read a protein–RNA complex from `pdb_file` without `rna_sequence`; verify bead positions, unchanged energies, errors for unusable files and a run from PDB 5EN1
- [x] 4.7 (2026-12-24) Add tutorials A.8 (RNA alone) and A.9 (protein with RNA); verify by running them
