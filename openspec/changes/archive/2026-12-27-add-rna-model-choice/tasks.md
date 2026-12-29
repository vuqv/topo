# Tasks

Design approved by Quyen, 2026-12-26. Tests and simulations run in `bioenv` on a compute node, never in `topo-prod` or `src/topo-main`.

## 1. TIS in the new structure

- [x] 1.1 (2026-12-27) Store reference energies and forces of the present code: rU30, a mixed 30-nt sequence, and folded, mixed and disordered P0CX28 with RNA; verify that the file is committed before any code change
- [x] 1.2 (2026-12-27) Rename `rna_parameters.py` to `rna_tis.py`, move the TIS chain into its own class with the interface of D10, and take exclusions from the class and λ from `data/rna/tis.yaml`; update the two test files and two docs pages that name the old file; verify that 1.1 and all earlier tests pass with no other change
- [x] 1.3 (2026-12-27) Add `rna_model` to `md.ini` and the builders, with the check of `pairs_with` and the errors; verify each error, the default, and that `bt` runs without the key give the energies of 1.1
- [x] 1.4 (2026-12-27) Write the RNA model and the source of the cross term to the log and `<outname>_rna.json`

## 2. CALVADOS RNA chain

- [x] 2.1 Write `data/rna/calvados2.yaml` with the generator script, and add the parameters and the chain from a sequence; verify the entries against the spec, 2N beads and a start without overlaps
- [x] 2.2 Add bonds, angle, stacking and the exclusion list; verify each term against an independent calculation
- [x] 2.3 Verify the total energy against the CALVADOS package at the same coordinates with its electrostatics
- [x] 2.4 Run the chain in TOPO with published electrostatics at 100 and 400 mM; compare Rg with the published 28.8 and 23.8 Å and report the difference to Quyen
- [x] 2.5 Run with TOPO's electrostatics; record Rg
- [x] 2.6 Quyen reviews the chain results

## 3. CALVADOS RNA with protein

- [x] 3.1 Use `data/rna/calvados2.yaml` for the protein–RNA λ, for `calvados2` and for a protein without disordered residues; verify against a pair-by-pair sum for folded, mixed and disordered P0CX28
- [x] 3.2 Read the RNA from `pdb_file`; verify the bead positions with PDB 5EN1, and that the errors for unusable files still work
- [x] 3.3 Short run of protein with RNA; verify that it is stable and that no beads overlap

## 4. HPS RNA

- [x] 4.1 Write `data/rna/hps_urry.yaml` with the generator script; verify the entries against the values in the spec, and that the files in `data/idr/` are unchanged
- [x] 4.2 Add the parameters, chain and bond from `cosmo`; verify every energy term against `cosmo` at the same coordinates and electrostatics
- [x] 4.3 Run rU30 and rA30 in TOPO at 100 mM with the settings of `cosmo`; compare Rg with the published 27.0 and 27.5 Å and report the difference to Quyen; repeat with TOPO's electrostatics
- [x] 4.4 Add the protein–RNA λ and reading from `pdb_file`; verify as in 3.1 to 3.3

## 5. Documentation

- [x] 5.1 Document `rna_model`, the pairing table and the limits, including that the HPS pair is not validated
- [x] 5.2 Extend tutorials A.8 and A.9 with the two new models; verify by running them
- [x] 5.3 CHANGELOG entry, marked BREAKING for `calvados2` and `hps_urry` with RNA
- [x] 5.4 Update the Purpose sections of `rna-chain-model` and `rna-interactions` when archiving, including the new name of the TIS parameter file
- [x] 5.5 Quyen reviews; then archive this change (reviewed 2026-12-27)

## 6. Fixes from the review of dc71b8b (Quyen, 2026-12-27)

- [x] 6.1 Write `<pdb_prefix>_CA.pdb` from the input structure; verify for each RNA model, the protein alone and a restart
- [x] 6.2 Measure `rna_distance` over the periodic images; verify a long RNA, an impossible distance, and that a short RNA is placed as before
- [x] 6.3 Refuse a `tis` restart at another temperature; verify that no output is appended
- [x] 6.4 Refuse `tcoupl = no` when the control file is read
- [x] 6.5 Make `restart = yes` without a checkpoint a complete fresh run
- [x] 6.6 Correct the native-contact fractions of tutorial A.9 and explain the starting contact, the errors and the choice of model

## 7. One parameter file (Quyen, 2026-12-27)

- [x] 7.1 Merge `rna_tis.py`, `rna_calvados2.py` and `rna_hps_urry.py` into `topo/parameters/rna.py`, in kJ/mol and nm; verify that every force parameter, starting chain and stored energy is unchanged

## 8. Fixes from the follow-up review of 74f1bf7 (2026-12-27)

- [x] 8.1 Record the coordinates that the run starts from, also with `init_position`; verify the context, the saved PDB and the JSON for one and for several copies
- [x] 8.2 Check both limits of `rna_distance`, with and without a box; verify that the a004 starts are unchanged
