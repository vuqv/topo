---
title: "Spec: neighbour list for topo-csp"
project: chaperna
tags: [project/chaperna, openspec, topo, csp, performance, spec]
date: 2026-12-31
---

# Ribosome synthesis: nonbonded method

> **Status: implemented on the branch at Quyen's request (2026-12-31), before the review of this spec. Not merged, not pushed; the review may still change it.** Branch `feat/csp-neighbour-list`, from `dev` (`cf71a6a`), worktree `src/topo-nlist` on Roar.

> **Canonical copy** in the TOPO repo, `openspec/changes/csp-neighbour-list/`. The copy in the chaperna vault has the same text.

## ADDED Requirements

### Requirement: Choice of the method
`topo-csp` SHALL read `nonbonded_method` with the values `auto`, `groups` and `list`; the default SHALL be `auto`. With `auto` it SHALL use `list` at a length with 800 or more mobile beads and `groups` below.

#### Scenario: Growing chain
- **WHEN** a synthesis with `auto` goes from 799 to 800 mobile beads
- **THEN** the stages of the new length use `list`
- **AND** the coordinates continue as at any other length

#### Scenario: Unknown value
- **WHEN** the key has another value
- **THEN** the run stops before any system is built and names the allowed values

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
