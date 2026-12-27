# RNA Model Selection Specification

## Purpose

Defines the `rna_model` option: the three RNA models, the IDR model that each goes with, the source of
the protein–RNA λ, and the errors for pairs that do not match.

The implementation is in `topo/core/rna.py`, `topo/core/models.py` and
`topo/parameters/rna.py`, with λ and ε in `topo/parameters/data/rna/<rna_model>.yaml`. The user
documentation is the "Unstructured RNA" section of `docs/usage/model_theory.rst`; tutorials A.8
and A.9 show how to run it. The reasons for each choice, the parameters and the validation are in
`openspec/changes/archive/2026-12-27-add-rna-model-choice/`.

## Requirements
### Requirement: RNA model key
`md.ini` SHALL accept the key `rna_model` with the values `tis`, `calvados2` and `hps_urry`. The default SHALL be `tis`. The builders SHALL accept the same names.

#### Scenario: Default
- **WHEN** a run has RNA and does not set `rna_model`
- **THEN** the TIS chain is built

#### Scenario: Unknown name
- **WHEN** `rna_model` has any other value
- **THEN** the run stops before the build with an error that lists the three names

#### Scenario: Key without RNA
- **WHEN** `rna_model` is set and the run has no RNA
- **THEN** the run stops with an error that says that `rna_model` needs an RNA

### Requirement: One RNA model for each IDR model
A system with disordered residues and RNA SHALL use one of these pairs: `bt` with `tis`, `calvados2` with `calvados2`, `hps_urry` with `hps_urry`. Any other pair SHALL be an error.

#### Scenario: Matching pair
- **WHEN** `domain.yaml` has `model: calvados2` and `md.ini` has `rna_model = calvados2`
- **THEN** the system is built

#### Scenario: Other pair
- **WHEN** `domain.yaml` has `model: calvados2` and the RNA model is `tis`, set or by default
- **THEN** the run stops before the build with the message `disordered: model: calvados2 needs rna_model = calvados2 (found tis).`

#### Scenario: Protein without disordered residues
- **WHEN** the protein has no disordered residue
- **THEN** each of the three RNA models is accepted

### Requirement: Protein–RNA lambda from the paired models
The λ of a protein–RNA pair SHALL be 0 for `tis` and (λ_residue + λ_bead)/2 for the other two. λ_residue SHALL come from CALVADOS 2 for `calvados2` and from HPS-Urry for `hps_urry`, by residue type, for folded and disordered residues alike. λ_bead SHALL be the RNA model's published value. No value SHALL be rescaled.

#### Scenario: CALVADOS example
- **WHEN** a tryptophan meets a CALVADOS base (λ = 1.18)
- **THEN** λ is 1.0847, to within 0.0001

#### Scenario: HPS example
- **WHEN** an arginine meets an HPS uridine (λ = −0.027)
- **THEN** λ is 0.2259, to within 0.0001

#### Scenario: Folded and disordered residues alike
- **WHEN** a folded and a disordered residue of the same type meet the same RNA bead
- **THEN** both pairs have the same λ

#### Scenario: Source of the cross term is recorded
- **WHEN** a protein is built with an RNA
- **THEN** the log and `<outname>_rna.json` name the RNA model and the source of the residue λ, and for `hps_urry` say that the pair is not validated

### Requirement: One lambda file for each RNA model
Every RNA model SHALL have one shipped file in `topo/parameters/data/rna/` with its name, the IDR model it pairs with, ε, a source, the protein–RNA λ for the 20 amino acids and every bead type, and the symmetric RNA–RNA λ. The file SHALL NOT define sizes, charges or masses. The protein files in `topo/parameters/data/idr/` SHALL NOT change.

#### Scenario: TIS file
- **WHEN** `tis.yaml` is loaded
- **THEN** it covers the beads P, S, A, C, G, U and PT, every λ is 0, and its source says that the zeros are intended

#### Scenario: Entries of the HPS file
- **WHEN** `hps_urry.yaml` is loaded
- **THEN** ARG–U is 0.2259, GLU–G is −0.1345, TRP–A is 0.4330 and G–G is −0.1890

#### Scenario: Entries of the CALVADOS file
- **WHEN** `calvados2.yaml` is loaded
- **THEN** TRP–base is 1.0847, base–base is 1.18, base–backbone is 0.59 and backbone–backbone is 0

#### Scenario: Incomplete file
- **WHEN** a residue or bead is missing from a file, or the RNA–RNA block is not symmetric
- **THEN** loading stops with an error that names what is wrong

#### Scenario: Pairing is read from the file
- **WHEN** a system with disordered residues and RNA is built
- **THEN** the IDR model is compared with `pairs_with` of the RNA file, and a difference is an error

#### Scenario: Files match their source
- **WHEN** the shipped files are compared with the output of the generator script
- **THEN** every entry is equal

### Requirement: Options that belong to one RNA model
`rna_phosphate_charge` and `rna_terminal_charge` SHALL be accepted with `tis` only.

#### Scenario: Charge option with another model
- **WHEN** `rna_phosphate_charge` is set with `rna_model = calvados2` or `hps_urry`
- **THEN** the run stops with an error that says that the key applies to `tis` only

### Requirement: Existing inputs keep their energies
Protein-only systems, and TIS RNA alone, with a `bt` protein or with a fully folded protein, SHALL give the same forces and energies as before this change, without new keys.

#### Scenario: Regression
- **WHEN** the stored reference energies are compared with a build from the same inputs
- **THEN** they agree to a relative difference of 1e-9

### Requirement: The builder does not test model names
Code that builds a system SHALL obtain beads, forces, exclusions and λ from the RNA model object. Adding an RNA model SHALL NOT require a change in the system builder or in the code that makes independent copies, as long as the model uses force types that code already handles.

#### Scenario: Two copies
- **WHEN** a chain of any RNA model is replicated twice with identical coordinates in each copy
- **THEN** every energy term is twice the single-copy value

