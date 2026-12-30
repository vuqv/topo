---
title: "Spec delta: bead registry"
project: chaperna
tags: [project/chaperna, openspec, topo, force-field, spec]
date: 2026-12-31
---

# Bead registry

> **Status: draft for review by Quyen. Nothing is implemented.** Branch `feat/unified-nonbonded`, from `dev` (`6173292`), worktree `src/topo-unified` on Roar.

> **Canonical copy** in the TOPO repo, `openspec/changes/unified-nonbonded/`. The copy in the chaperna vault has the same text. The scripts and output behind the numbers are in `evidence/` of the TOPO copy.

## ADDED Requirements

### Requirement: Unique bead names
Each bead type SHALL have a unique name and its own mass, charge and Rmin/2. RNA bead names SHALL carry the model as prefix (`TIS_`, `CAL_`, `HPS_`, `OB_`). Types of the same chemical group in different models SHALL be able to coexist in one system.

#### Scenario: Two phosphates in one system
- **WHEN** a `tis` RNA is present together with a ribosome
- **THEN** the RNA phosphate (`TIS_P`, 1.89 Å) and the ribosome phosphate (`OB_P`, 6.45 Å) keep their own radii
- **AND** they interact through AH with R = 8.34 Å, λ = 0 and the soft ε

#### Scenario: Duplicate name
- **WHEN** a bead file defines a name that exists already
- **THEN** the build stops with an error that names the bead and both files

### Requirement: Kind of a particle
Each particle SHALL have a kind: `folded`, `idr`, `rna`, `ribosome` or `other`. A residue SHALL have the same name in every kind.

#### Scenario: Same residue in three roles
- **WHEN** a system has a folded, a disordered and a ribosomal alanine
- **THEN** all three have the name `ALA`, and only their kind and, for the folded one, the radius differ

#### Scenario: Output files
- **WHEN** a structure file is written
- **THEN** it holds the same atom and residue names as in the previous version

### Requirement: Adding a bead without code
A bead type SHALL be added with a YAML file named in the control file (`bead_files`), giving mass (Da), charge (e), Rmin/2 (nm) and, optionally, its kind (default `other`).

#### Scenario: Minimal bead
- **WHEN** a new bead X is defined without any pair entry
- **THEN** X interacts with every other bead through excluded volume and its charge

#### Scenario: No effect on other systems
- **WHEN** a bead file is loaded and the system contains none of its beads
- **THEN** all energies are unchanged

#### Scenario: Missing value
- **WHEN** mass, charge or Rmin/2 is missing
- **THEN** the build stops with an error that names the bead and the value

### Requirement: Pair parameters
R, ε and λ of a pair SHALL each be taken from the first source that gives it: an explicit pair entry, the table by kind of bead (which may refer to the λ table of the chosen model), the default (R = sum of the two Rmin/2, ε = 0.8368 kJ/mol, λ = 0).

#### Scenario: Partial entry
- **WHEN** a pair entry gives only λ
- **THEN** R and ε of that pair are the defaults

#### Scenario: New bead near the ribosome
- **WHEN** a new bead without pair entries meets a ribosome bead
- **THEN** the pair uses the soft ε, as every ribosome pair does

#### Scenario: Unknown bead in a pair entry
- **WHEN** a pair entry names a bead that does not exist
- **THEN** the build stops with an error

### Requirement: Radius of a single particle
A particle SHALL be able to override the Rmin/2 of its type.

#### Scenario: Folded residues
- **WHEN** two folded alanines have different structure-derived radii
- **THEN** each pair uses the radii of its own two particles

### Requirement: Report of the parameters used
The build SHALL write R, ε and λ for each pair of types and kinds present, with the source of each value. For types with a radius for each particle, it SHALL give the range of R.

#### Scenario: Default used
- **WHEN** a pair uses the default λ
- **THEN** the report marks it as default

### Requirement: Cutoff check
The build SHALL stop with an error if R of any pair present is larger than the cutoff.

#### Scenario: Large bead
- **WHEN** a bead with Rmin/2 = 1.5 nm is present twice
- **THEN** the build stops and names the pair, R and the cutoff
