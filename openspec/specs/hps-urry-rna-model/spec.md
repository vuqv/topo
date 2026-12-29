# HPS RNA Model Specification

## Purpose

Defines the HPS RNA chain (`rna_model = hps_urry`): one bead per nucleotide with HPS-KR values, joined
by harmonic bonds. The option has the name of the protein model it is used with.

The implementation is in `topo/core/rna.py`, `topo/core/models.py` and
`topo/parameters/rna.py`, with λ and ε in `topo/parameters/data/rna/<rna_model>.yaml`. The user
documentation is the "Unstructured RNA" section of `docs/usage/model_theory.rst`; tutorials A.8
and A.9 show how to run it. The reasons for each choice, the parameters and the validation are in
`openspec/changes/archive/2026-12-27-add-rna-model-choice/`.

## Requirements
### Requirement: One bead per nucleotide
With `rna_model = hps_urry`, each nucleotide SHALL be one bead of charge −1, with the values of `hps_kr` in the `cosmo` package, which are those of Regy et al. 2020 (Table 1):

| Nucleotide | Mass (Da) | σ (nm) | λ |
|---|---|---|---|
| A | 329.2 | 0.844 | −0.054 |
| C | 305.2 | 0.822 | −0.027 |
| G | 345.2 | 0.851 | −0.189 |
| U | 306.2 | 0.817 | −0.027 |

Rmin/2 SHALL be 2^(1/6) σ/2. λ of an RNA–RNA pair SHALL be the mean of the two values.

#### Scenario: Bead count and charge
- **WHEN** an RNA of N nucleotides is built
- **THEN** it has N beads and a total charge of −N

#### Scenario: RNA–RNA pairs repel
- **WHEN** any two nucleotides approach each other
- **THEN** their short-range energy is never negative

### Requirement: HPS bonds
Consecutive nucleotides SHALL be joined by a harmonic bond, ½k(r − r0)², with r0 = 0.50 nm and k = 8368 kJ/mol/nm², the values of the `cosmo` package. The chain SHALL have no angle and no stacking term.

#### Scenario: Energy convention
- **WHEN** a bond is stretched by 0.01 nm
- **THEN** its energy is 0.4184 kJ/mol

### Requirement: HPS exclusions
The nonbonded forces SHALL skip directly bonded nucleotides only.

#### Scenario: Next neighbours repel
- **WHEN** nucleotides i and i+2 are within the cutoff
- **THEN** they interact through both the short-range and the electrostatic force

### Requirement: HPS beads from a structure
When the RNA is read from `pdb_file`, the bead SHALL be at atom P. A first nucleotide without P SHALL use its O5′ position.

#### Scenario: Complex from a file
- **WHEN** PDB 5EN1 is read with `rna_model = hps_urry`
- **THEN** each bead is at the position of its P atom, or O5′ for a first nucleotide without P

### Requirement: Agreement with cosmo
With the electrostatic settings of `cosmo`, the chain SHALL reproduce the energies of the `cosmo` package.

#### Scenario: Same coordinates
- **WHEN** a 30-nucleotide chain is evaluated in both codes at the same coordinates, with every nonbonded pair inside the switching distance
- **THEN** the bond, short-range and electrostatic energies agree to a relative difference of 1e-5

