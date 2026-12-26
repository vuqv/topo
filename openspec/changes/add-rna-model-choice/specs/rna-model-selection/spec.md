## ADDED Requirements

### Requirement: RNA model key
`md.ini` SHALL accept the key `rna_model` with the values `tis`, `calvados2` and `hps`. The default SHALL be `tis`. The builders SHALL accept the same names.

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
A system with disordered residues and RNA SHALL use one of these pairs: `bt` with `tis`, `calvados2` with `calvados2`, `hps_urry` with `hps`. Any other pair SHALL be an error.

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
The λ of a protein–RNA pair SHALL be 0 for `tis` and (λ_residue + λ_bead)/2 for the other two. λ_residue SHALL come from CALVADOS 2 for `calvados2` and from HPS-Urry for `hps`, by residue type, for folded and disordered residues alike. λ_bead SHALL be the RNA model's published value. No value SHALL be rescaled.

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
- **THEN** the log and `<outname>_rna.json` name the RNA model and the source of the residue λ, and for `hps` say that the pair is not validated

### Requirement: One lambda table for each model family
The shipped λ table of `hps_urry` SHALL cover the 20 amino acids and the four nucleotides (24 × 24), and that of `calvados2` the 20 amino acids, the RNA backbone and the RNA base (22 × 22). Each entry SHALL be the mean of the two bead values, rounded to 4 decimals. The amino-acid block SHALL be the same as before this change.

#### Scenario: Entries of the HPS table
- **WHEN** the `hps_urry` table is loaded
- **THEN** ARG–U is 0.2259, GLU–G is −0.1345, TRP–A is 0.4330 and G–G is −0.1890

#### Scenario: Entries of the CALVADOS table
- **WHEN** the `calvados2` table is loaded
- **THEN** base–base is 1.18, base–backbone is 0.59 and backbone–backbone is 0

#### Scenario: Protein values unchanged
- **WHEN** the amino-acid block of either table is compared with the table shipped before this change
- **THEN** all 400 entries are equal

### Requirement: Options that belong to one RNA model
`rna_phosphate_charge` and `rna_terminal_charge` SHALL be accepted with `tis` only.

#### Scenario: Charge option with another model
- **WHEN** `rna_phosphate_charge` is set with `rna_model = calvados2` or `hps`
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
