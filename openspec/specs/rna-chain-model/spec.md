# RNA Chain Model Specification

## Purpose

Defines the mobile, unstructured RNA chain in TOPO. Requirements that name `tis` describe its three-bead
chain: beads, bonded terms, base stacking, chain ends and exclusions. The chains of the other two
models are in `calvados2-rna-model` and `hps-urry-rna-model`.

The implementation is in `topo/core/rna.py`, `topo/core/models.py` and
`topo/parameters/rna.py`, with λ and ε in `topo/parameters/data/rna/<rna_model>.yaml`. The user
documentation is the "Unstructured RNA" section of `docs/usage/model_theory.rst`; tutorials A.8
and A.9 show how to run it. The reasons for each choice, the parameters and the validation are in
`openspec/changes/archive/2026-12-24-add-rna-model/` (`tis`) and
`openspec/changes/archive/2026-12-27-add-rna-model-choice/` (the other two models).

## Requirements
### Requirement: Three beads per nucleotide
With `rna_model = tis`, each nucleotide SHALL be represented by one phosphate, one sugar and one base bead (A, C, G or U). The RNA bead types SHALL be distinct from the ribosome's RNA bead types, which keep their own radii.

#### Scenario: Bead count
- **WHEN** an RNA of N nucleotides is built with `rna_model = tis`
- **THEN** it has 3N beads plus one terminal phosphate after the last nucleotide, 3N + 1 in total

#### Scenario: Ribosome beads unaffected
- **WHEN** the RNA bead types are added to the parameter set
- **THEN** the mass, radius and charge of the ribosome beads `P`, `R` and `BR` are unchanged

#### Scenario: Unknown base
- **WHEN** the sequence contains a letter other than A, C, G, U or T
- **THEN** the build stops with an error that names the letter and its position

#### Scenario: DNA letters
- **WHEN** the sequence contains T
- **THEN** each T is read as U and a message says so

### Requirement: Building from a sequence
With every RNA model, an RNA SHALL be built from its sequence alone. TOPO SHALL generate an extended starting chain without overlapping beads, whose shape is set by a random seed that is reported with the run. The user SHALL be able to supply starting bead coordinates instead.

#### Scenario: Reproducible start
- **WHEN** the same sequence and seed are used twice
- **THEN** the starting coordinates are identical, and a different seed gives a different shape

#### Scenario: No overlaps
- **WHEN** starting coordinates are generated
- **THEN** no non-excluded pair is closer than its contact distance

#### Scenario: User coordinates
- **WHEN** a coordinate file with the number of beads of the chosen RNA model is given
- **THEN** the run starts from it, and a file with another bead count stops with an error

### Requirement: Harmonic bonds
With `rna_model = tis`, consecutive RNA beads SHALL be joined by harmonic bonds with energy k(r − r0)². P(i)–S(i) SHALL use k = 23 kcal/mol/Å² and r0 = 4.601 Å; S(i)–P(i+1) SHALL use k = 64 and r0 = 3.8157 Å; S–base bonds SHALL use k = 10 with a base-specific r0.

#### Scenario: Correction to the published table
- **WHEN** the backbone bond lengths are read from the built system
- **THEN** P(i)–S(i) is 4.601 Å and S(i)–P(i+1) is 3.8157 Å, the reverse of SI Table S1, which has them swapped

#### Scenario: Energy convention
- **WHEN** a P(i)–S(i) bond is stretched by 0.1 Å from r0
- **THEN** its energy is 0.23 kcal/mol, not 0.115

### Requirement: Harmonic angles
With `rna_model = tis`, the RNA bond angles SHALL use harmonic energy k(θ − θ0)², with k = 20 kcal/mol/rad² for backbone angles and 5 kcal/mol/rad² for angles that include a base. Protein angles SHALL keep their current form.

#### Scenario: Backbone angle
- **WHEN** a P–S–P angle is displaced by 0.1 rad from θ0
- **THEN** its energy is 0.2 kcal/mol

### Requirement: Stacking between consecutive bases
With `rna_model = tis`, bases i and i+1 SHALL stack through U = U0 / [1 + kr(r − r0)² + kφ(φ1 − φ1,0)² + kφ(φ2 − φ2,0)²], where r is the base–base distance, φ1 = P(i)–S(i)–P(i+1)–S(i+1) and φ2 = P(i+2)–S(i+1)–P(i+1)–S(i). Dihedral differences SHALL be periodic.

#### Scenario: Number of stacks
- **WHEN** an RNA of N nucleotides is built
- **THEN** it has N − 1 stacking terms, and the last one uses the terminal phosphate as P(i+2)

#### Scenario: Minimum
- **WHEN** r, φ1 and φ2 are all at their equilibrium values
- **THEN** the stacking energy is U0

#### Scenario: No other stacking
- **WHEN** two bases that are not consecutive come close
- **THEN** no stacking energy is added

### Requirement: Stacking depth depends on temperature and sequence
With `rna_model = tis`, the stacking depth SHALL be U0 = −h + kB(T − Tm)s, with h, s and Tm taken from the 16 ordered base pairs (5′ to 3′) and T equal to the simulation temperature in kelvin.

#### Scenario: Values at 300 K
- **WHEN** the simulation temperature is 300 K
- **THEN** U0 is −4.439 kcal/mol for UU, −4.981 for AA and −7.163 for GG, to within 0.001

#### Scenario: Order matters
- **WHEN** the step is 5′-AG-3′ rather than 5′-GA-3′
- **THEN** the parameters of AG are used, not those of GA

### Requirement: Changing temperature with RNA
A run with `rna_model = tis` that changes temperature during the simulation SHALL be rejected, because the stacking depth is defined for one temperature. This includes a restart at another temperature. The parameters of `calvados2` and `hps_urry` do not depend on temperature, so this rule does not apply to them.

#### Scenario: Quench requested
- **WHEN** a run with `rna_model = tis` has annealing switched on
- **THEN** it stops before the first step, with an error that gives the reason

#### Scenario: Restart at another temperature
- **WHEN** a `tis` run is restarted with a `ref_t` that differs from the temperature of the checkpoint
- **THEN** the run stops with an error that names both temperatures, before any output is appended

### Requirement: Exclusions within the RNA
The RNA model SHALL supply the list of excluded RNA pairs. With `rna_model = tis`, nonbonded forces SHALL skip RNA pairs that are directly bonded (1-2) and SHALL keep pairs two bonds apart (1-3). Protein chains SHALL keep excluding both 1-2 and 1-3 pairs.

#### Scenario: Neighbouring phosphates
- **WHEN** P(i) and P(i+1) of a `tis` chain, a 1-3 pair, are within the cutoff
- **THEN** they repel each other through both excluded volume and electrostatics

#### Scenario: Protein rule unchanged
- **WHEN** a protein is built in the same system as an RNA
- **THEN** the protein's excluded pairs are the same as in a protein-only system

### Requirement: Flexible RNA with a rigid-bond protein
The RNA bonds SHALL stay harmonic when the protein bonds are constrained.

#### Scenario: Default protein setting
- **WHEN** the protein uses its default rigid bonds
- **THEN** no constraint is added to any RNA bond

### Requirement: Independent copies
A simulation of several non-interacting copies SHALL reproduce every RNA term in each copy.

#### Scenario: Two copies
- **WHEN** a chain is replicated twice with identical coordinates in each copy
- **THEN** every energy term is twice the single-copy value, and no term couples the copies

