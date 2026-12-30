---
title: "Spec delta: nonbonded interactions"
project: chaperna
tags: [project/chaperna, openspec, topo, force-field, spec]
date: 2026-12-31
---

# Nonbonded interactions

> **Status: approved by Quyen on 2026-12-31 and implemented the same day; validation is running.** Branch `feat/unified-nonbonded`, from `dev` (`6173292`), worktree `src/topo-unified` on Roar.

> **Canonical copy** in the TOPO repo, `openspec/changes/unified-nonbonded/`. The copy in the chaperna vault has the same text. The scripts and output behind the numbers are in `evidence/` of the TOPO copy.

This delta replaces "One short-range force per pair" in `openspec/specs/rna-interactions/`.

## ADDED Requirements

### Requirement: One Ashbaugh–Hatch force for all non-native pairs
Every nonbonded pair that is neither excluded nor a native contact SHALL be evaluated by one Ashbaugh–Hatch (AH) force, whatever the kinds of its two beads: folded, disordered, RNA or ribosome. Pairs of two fixed ribosome beads SHALL NOT be evaluated.

#### Scenario: Every pair counted once
- **WHEN** a system with folded and disordered residues, RNA and a ribosome is built
- **THEN** each pair that is not excluded and has at least one mobile bead is evaluated by exactly one short-range term

#### Scenario: Excluded volume only
- **WHEN** a pair has λ = 0
- **THEN** its energy is ε[(R/r)^6 − 1]² for r < R and zero for r ≥ R

#### Scenario: Folded non-native pair
- **WHEN** two folded residues are not in contact in the input structure
- **THEN** their λ is 0, whatever the IDR model

### Requirement: Native contacts replace AH
A pair of folded residues in contact in the input structure SHALL interact through the 12-10-6 potential, with R equal to the native Cα–Cα distance and ε from the hydrogen-bond, backbone–sidechain and `nscale`-scaled sidechain terms. The pair SHALL NOT be evaluated by AH.

#### Scenario: Same native energy as before
- **WHEN** the native energy is computed for the same coordinates and domain file with the previous version and with this one
- **THEN** the two values are equal within numerical precision

#### Scenario: Contact with a disordered residue
- **WHEN** a contact in the input structure involves a disordered residue
- **THEN** it is not a native contact, and the pair is evaluated by AH

### Requirement: Native pairs keep their electrostatics
The screened electrostatic energy of a native pair SHALL be the same as for any other pair with the same charges and distance.

#### Scenario: Native salt bridge
- **WHEN** a lysine and a glutamate form a native contact
- **THEN** their energy is the 12-10-6 plus the Yukawa energy, each counted once

### Requirement: Energy scale of AH pairs
An AH pair SHALL use ε = 0.8368 kJ/mol (0.2 kcal/mol), except folded–folded pairs and pairs of a ribosome bead with any mobile bead, which SHALL use ε = 0.00387 kJ/mol (0.00092 kcal/mol). An explicit pair entry overrides both.

#### Scenario: Folded and disordered residue
- **WHEN** a folded and a disordered residue interact
- **THEN** ε is 0.8368 kJ/mol and λ comes from the IDR model

#### Scenario: Core size kept
- **WHEN** a folded non-native pair or a ribosome pair is compared with the previous version at the same R
- **THEN** the distances at which the energy is 0.1, 1 and 10 kT agree within 3%

### Requirement: Radii are kept
The Rmin/2 of every bead SHALL equal its value in the previous version: structure-derived for folded residues, from the table for all others.

#### Scenario: Ribosome phosphate
- **WHEN** a ribosome is loaded
- **THEN** each phosphate has Rmin/2 = 6.45 Å

### Requirement: Unchanged energies without folded residues
For a system with no folded residue and no ribosome, all energies SHALL equal those of the previous version.

#### Scenario: Disordered protein with RNA
- **WHEN** a fully disordered protein is built with an RNA of its matching model
- **THEN** energies and forces equal those of the previous version within numerical precision

### Requirement: Copies and periodic boxes
Independent copies SHALL NOT interact, and a periodic box SHALL apply to the native term as to the nonbonded forces.

#### Scenario: Several copies
- **WHEN** a system is replicated
- **THEN** its energy is the energy of one copy times the number of copies, for the same coordinates
