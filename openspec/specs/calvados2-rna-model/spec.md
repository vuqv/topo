# CALVADOS RNA Model Specification

## Purpose

Defines the CALVADOS RNA chain (`rna_model = calvados2`): two beads per nucleotide, with bonds, one
angle and stacking, from the authors' code.

The implementation is in `topo/core/rna.py`, `topo/core/models.py` and
`topo/parameters/rna.py`, with λ and ε in `topo/parameters/data/rna/<rna_model>.yaml`. The user
documentation is the "Unstructured RNA" section of `docs/usage/model_theory.rst`; tutorials A.8
and A.9 show how to run it. The reasons for each choice, the parameters and the validation are in
`openspec/changes/archive/2026-12-27-add-rna-model-choice/`.

## Requirements
### Requirement: Two beads per nucleotide
With `rna_model = calvados2`, each nucleotide SHALL have a backbone bead (mass 194.1 Da, charge −1, σ = 0.6954 nm, λ = 0) and a base bead (mass 126.3 Da, charge 0, σ = 0.6238 nm, λ = 1.18). Rmin/2 SHALL be 2^(1/6) σ/2. All four bases SHALL use the same base bead.

#### Scenario: Bead count and charge
- **WHEN** an RNA of N nucleotides is built
- **THEN** it has 2N beads, no terminal bead, and a total charge of −N

#### Scenario: Sequence has no effect
- **WHEN** rU30 and rA30 are evaluated at the same coordinates
- **THEN** every energy term is the same

### Requirement: CALVADOS bonds and angle
The chain SHALL have harmonic bonds, ½k(r − r0)², between consecutive backbone beads (r0 = 0.59 nm, k = 1400 kJ/mol/nm²) and between backbone and base of a nucleotide (r0 = 0.54 nm, k = 2200 kJ/mol/nm²), and a harmonic angle, ½k(θ − π)², for three consecutive backbone beads (k = 4.2 kJ/mol/rad²).

#### Scenario: Number of terms
- **WHEN** an RNA of N nucleotides is built
- **THEN** it has 2N − 1 bonds and N − 2 angles

#### Scenario: Energy convention
- **WHEN** a backbone bond is stretched by 0.01 nm
- **THEN** its energy is 0.07 kJ/mol

### Requirement: CALVADOS stacking
Neighbouring bases SHALL interact through the Ashbaugh–Hatch form with σ = 0.4 nm and λ = 1.18, multiplied by 15. No other pair SHALL use this term.

#### Scenario: Minimum
- **WHEN** two neighbouring bases are 0.449 nm apart (2^(1/6) σ)
- **THEN** the stacking energy is −14.81 kJ/mol, to within 0.01

### Requirement: CALVADOS exclusions
The nonbonded forces SHALL skip P(i)–P(i+1), P(i)–B(i), P(i)–P(i+2) and B(i)–B(i+1), and no other pair of the chain.

#### Scenario: Pairs that are kept
- **WHEN** the exclusion list is read
- **THEN** P(i)–B(i+1) and B(i)–P(i+1) are not in it

### Requirement: CALVADOS beads from a structure
When the RNA is read from `pdb_file`, the backbone bead SHALL be at atom P and the base bead at N9 (A, G) or N1 (C, U). A first nucleotide without P SHALL use its O5′ position.

#### Scenario: Complex from a file
- **WHEN** PDB 5EN1 is read with `rna_model = calvados2`
- **THEN** each bead is at the position of its atom

### Requirement: Agreement with the reference implementation
With the published electrostatics, the chain SHALL reproduce the energies of the CALVADOS package and the published chain size.

#### Scenario: Chain size
- **WHEN** a 30-nucleotide chain is simulated at 293 K and 100 mM salt with a 4 nm electrostatic cutoff
- **THEN** the mean Rg is within about 2% of the published 28.8 Å; a larger difference is reported and explained

