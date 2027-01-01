---
title: "Spec: neighbour list for topo-csp"
project: chaperna
tags: [project/chaperna, openspec, topo, csp, performance, spec]
date: 2026-12-31
---

# Ribosome synthesis: nonbonded method

> **Status: implemented on 2026-12-31, approved by Quyen and merged into `dev` on 2027-01-01, not into `main`.** Branch `feat/csp-neighbour-list`, from `dev` (`cf71a6a`).

> **Canonical copy** in the TOPO repo, `openspec/changes/csp-neighbour-list/`. The copy in the chaperna vault has the same text.

## ADDED Requirements

### Requirement: Choice of the method
`topo-csp` SHALL read `nonbonded_method` with the values `auto`, `groups` and `list`; the default SHALL be `auto`. With `auto` it SHALL use `list` at a length with 600 or more mobile beads and `groups` below.

#### Scenario: Growing chain
- **WHEN** a synthesis with `auto` goes from 599 to 600 mobile beads
- **THEN** the stages of the new length use `list`
- **AND** the coordinates continue as at any other length

#### Scenario: Unknown value
- **WHEN** the key has another value
- **THEN** the run stops before any system is built and names the allowed values

### Requirement: Order of the ribosome beads
With `list`, the fixed beads of the ribosome SHALL form one molecule for OpenMM, so that their order is that of the structure file. The force that does this SHALL have no energy.

#### Scenario: Neighbour list with a ribosome
- **WHEN** a system is built with `list`
- **THEN** OpenMM reports all ribosome beads as one molecule
- **AND** energies and forces equal those of `groups`

### Requirement: Same physics
Both methods SHALL give the same total energy, the same energy of each term and the same forces on mobile beads, within rounding. The energy between fixed ribosome beads SHALL NOT appear in any reported energy.

#### Scenario: Comparison
- **WHEN** one conformation is evaluated in double precision with both methods
- **THEN** energies agree within 10⁻⁶ kJ/mol and forces within 10⁻⁶ kJ/mol/nm

### Requirement: Flexible ribosomal loop
A run with a flexible ribosomal loop SHALL use `groups`.

#### Scenario: List requested with a loop
- **WHEN** `nonbonded_method = list` and a flexible loop are both set
- **THEN** the run stops and names both keys

### Requirement: Record and restart
The run SHALL record the method of every stage. A restart from a checkpoint SHALL use the method with which the checkpoint was written.

#### Scenario: Restart of the release phase
- **WHEN** the release phase is restarted from its checkpoint
- **THEN** the recorded method is used, whatever `auto` would choose
