# RNA Interactions Specification

## Purpose

Defines how RNA beads interact with each other and with folded and disordered protein residues, which
force owns each pair, and how the RNA is placed next to a protein. It covers all RNA models.

The implementation is in `topo/core/rna.py`, `topo/core/models.py` and
`topo/parameters/rna.py`, with λ and ε in `topo/parameters/data/rna/<rna_model>.yaml`. The user
documentation is the "Unstructured RNA" section of `docs/usage/model_theory.rst`; tutorials A.8
and A.9 show how to run it. The reasons for each choice, the parameters and the validation are in
`openspec/changes/archive/2026-12-24-add-rna-model/` (`tis`) and
`openspec/changes/archive/2026-12-27-add-rna-model-choice/` (the other two models).

## Requirements
### Requirement: One short-range force per pair
Every nonbonded pair SHALL be evaluated by exactly one short-range force: 12-10-6 for folded–folded pairs, and Ashbaugh–Hatch (AH) for every pair with a disordered residue or an RNA bead.

| Pair | Short-range force | λ |
|---|---|---|
| folded–folded | 12-10-6 | not used |
| IDR–IDR, IDR–folded | AH | from the selected IDR model |
| RNA–RNA | AH | from the RNA model (0 for `tis`) |
| RNA–IDR, RNA–folded | AH | from the RNA model (0 for `tis`) |

#### Scenario: Mixed protein with RNA
- **WHEN** a protein with folded and disordered residues is built with an RNA
- **THEN** each non-excluded pair is counted by one short-range force, and none is missed or counted twice

#### Scenario: Fully folded protein with RNA
- **WHEN** a protein with no disordered residue is built with an RNA
- **THEN** the AH force is still created for the RNA pairs, and the 12-10-6 force acts on folded–folded pairs only

### Requirement: RNA excluded volume
With `rna_model = tis`, every pair with an RNA bead SHALL interact through AH with λ = 0 and ε = 0.2 kcal/mol (0.8368 kJ/mol): purely repulsive below the contact distance R and zero beyond it.

#### Scenario: At and beyond contact
- **WHEN** the pair distance is R or larger
- **THEN** the short-range energy is zero

#### Scenario: Core
- **WHEN** the pair distance is R / 2^(1/6)
- **THEN** the short-range energy is 0.8368 kJ/mol

### Requirement: One bead size
Each RNA bead SHALL have one Rmin/2, used for every partner. With `rna_model = tis` the values SHALL be: P 1.89, S 2.61, A 2.52, G 2.70, C 2.43 and U 2.43 Å, the radii printed in SI Table S3 of Zhang, Maity and Nguyen, *Biophys. J.* 125, 3456 (2026).

#### Scenario: Same size for every partner
- **WHEN** a `tis` phosphate meets another phosphate or a protein residue
- **THEN** it contributes 1.89 Å to the contact distance in both cases

### Requirement: RNA–RNA contact distances
The contact distance SHALL be the sum of the two Rmin/2 values, with one exception: 3.2 Å for any base–base pair with `rna_model = tis`.

#### Scenario: Examples
- **WHEN** the contact distances are read from a system built with `rna_model = tis`
- **THEN** P–P is 3.78 Å, S–S is 5.22 Å, G–S is 5.31 Å and A–U is 3.20 Å

### Requirement: RNA–protein contact distances
The contact distance between an RNA bead and a protein residue SHALL be the sum of their Rmin/2 values.

#### Scenario: Disordered residue
- **WHEN** a disordered lysine (Rmin/2 = 3.572 Å) meets a phosphate
- **THEN** the contact distance is 5.462 Å

#### Scenario: Folded residue
- **WHEN** a folded residue meets an RNA bead
- **THEN** the residue's own structure-derived Rmin/2 is used, the same value it has against disordered residues

### Requirement: Electrostatics
Charged RNA beads SHALL interact with all charged beads through TOPO's existing Yukawa term, with the same Debye length (1 nm), dielectric constant (78.5) and cutoff (2 nm) for every RNA model. With `rna_model = tis`, phosphates SHALL carry charge −1, sugar and base beads SHALL be neutral, and the terminal phosphate SHALL be neutral by default with a charge that is adjustable at build time.

#### Scenario: Terminal phosphate
- **WHEN** a `tis` RNA is built without setting the terminal charge
- **THEN** the terminal phosphate has charge 0, and the chain's total charge is −N for N nucleotides

#### Scenario: Two phosphates
- **WHEN** two phosphates are 1 nm apart
- **THEN** their Yukawa energy is +0.651 kJ/mol

#### Scenario: Folded and disordered residues alike
- **WHEN** a phosphate is at the same distance from a folded and a disordered lysine
- **THEN** both feel the same attraction

### Requirement: No specific protein–RNA attraction
With `rna_model = tis`, electrostatics SHALL be the only source of attraction between protein and RNA. The rule applies equally to folded and disordered residues.

#### Scenario: Neutral residue
- **WHEN** a neutral residue approaches any bead of a `tis` RNA
- **THEN** the interaction energy is never negative

### Requirement: Starting position next to a protein
When an RNA is built with a protein, the RNA SHALL be placed outside the protein with a random orientation and direction set by the seed, with its closest bead at a chosen distance from the protein. With a periodic box, the distance SHALL be the shortest one over all periodic images, and a distance that cannot be reached SHALL stop the run with an error. The protein coordinates SHALL be those of its input structure.

#### Scenario: Default distance
- **WHEN** a protein and an RNA are built without setting the distance
- **THEN** the smallest protein–RNA bead distance is between 1.0 and 1.1 nm

#### Scenario: Long RNA in a periodic box
- **WHEN** the first placement brings the RNA closer to a periodic image of the protein than the chosen distance
- **THEN** another orientation and direction are used, and the shortest distance over all images is within 0.1 nm of the chosen one

#### Scenario: Recorded distances
- **WHEN** a run of a protein with RNA starts
- **THEN** `<outname>_rna.json` holds the requested distance, the generated one and the one after minimization

#### Scenario: RNA slides past the protein
- **WHEN** the RNA passes the protein without reaching the chosen distance
- **THEN** another orientation and direction are used, so that the distance is never more than 0.1 nm too large

#### Scenario: Supplied start
- **WHEN** a run starts from `init_position`
- **THEN** `<outname>_start.pdb` and `distance_start_nm` describe the supplied coordinates, for every copy

### Requirement: Starting from a protein–RNA complex
When the structure file contains one RNA chain, TOPO SHALL read the RNA sequence and starting coordinates from it, and no RNA sequence is given. The file SHALL set the starting coordinates only: the force field is that of the same protein and sequence given separately.

#### Scenario: Complex without a sequence
- **WHEN** `pdb_file` contains a protein and an RNA chain, and `rna_sequence` is not set
- **THEN** the RNA starts from its position in the file, with each bead placed by the mapping of the chosen RNA model (for `tis`, the center of mass of its atoms)

#### Scenario: Both inputs
- **WHEN** `pdb_file` contains RNA and `rna_sequence` is also set
- **THEN** the run stops with an error

#### Scenario: Unusable RNA
- **WHEN** the file has several RNA chains, a chain break, a missing atom or a modified nucleotide
- **THEN** the run stops with an error that names the problem

### Requirement: Separate exclusion rules in a mixed system
In a mixed system, 1-2 and 1-3 pairs SHALL be excluded in the protein and the pairs listed by the RNA model in the RNA (for `tis`, 1-2 pairs only). No protein–RNA pair SHALL be excluded.

#### Scenario: Mixed exclusion list
- **WHEN** a protein is built with an RNA
- **THEN** the excluded pairs are exactly those of the protein alone plus those of the RNA alone, in every nonbonded force

### Requirement: Protein-only results unchanged
A system without RNA SHALL give the same forces and energies as before this change.

#### Scenario: Regression
- **WHEN** TOPO's existing tests and its stored energy snapshot are run on systems without RNA
- **THEN** they pass without regenerating the snapshot

