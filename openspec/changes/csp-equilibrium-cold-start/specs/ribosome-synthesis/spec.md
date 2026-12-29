# Ribosome synthesis — cold start

> **Status: design settled with Quyen on 2026-12-29; not yet implemented.** All three open questions are answered below. Implementation waits until Quyen has looked at the L1grow trajectory the template would be cut from. The branch `feat/csp-cold-start` exists as a worktree at `src/topo-coldstart` on Roar; `main` and `feat/tis-mrna` are untouched.

> **Canonical copy.** A read-only copy for the owner lives in the chaperna vault at `openspec/changes/csp-equilibrium-cold-start/`; changes are made here.


## ADDED Requirements

### Requirement: Cold start with an explicit ribosome

When a synthesis with an explicit ribosome begins at a nascent length greater than one, the initial conformation SHALL be read from an equilibrated template and SHALL NOT be generated as a straight line. The template SHALL be resolved as `cold_start_pdb` when that key is set, and otherwise as `<ribosome stem>_coldstart.pdb` beside the ribosome structure. When neither exists the run SHALL abort before any system is built, with a message naming both paths. A run beginning at length one SHALL be unchanged: its single residue is placed at the P-site target.

#### Scenario: No template for a late start
- **WHEN** a run supplies a ribosome PDB and `L0 > 1` and no template can be resolved
- **THEN** the run SHALL abort naming the override key and the path it looked beside the ribosome
- **AND** no OpenMM system SHALL have been built

#### Scenario: Growth from the first residue is untouched
- **WHEN** a run supplies a ribosome PDB and `L0 = 1`
- **THEN** the seeded coordinates SHALL equal those of the present code

### Requirement: Templates are bound to one ribosome structure

A template SHALL record, in REMARK lines, the file name and SHA-256 of the ribosome structure it was equilibrated against, the synthesis run and nascent length it was cut from, and its residue count. A run SHALL compare that checksum with the structure in use, because tunnel geometry is organism-specific. What a mismatch means SHALL follow from how the template was found, with no key of its own: a template resolved automatically beside the ribosome SHALL be refused, since there the two shipped together and disagree; a template named by `cold_start_pdb` SHALL be reported and used, since naming it states deliberately that another template is wanted (Quyen, 2026-12-29).

#### Scenario: A template from another organism
- **WHEN** a template found automatically has a recorded checksum differing from the ribosome structure of the run
- **THEN** the run SHALL abort, naming both the template's ribosome and the run's
- **WHEN** a template named by `cold_start_pdb` has a recorded checksum differing from it, or records none
- **THEN** the run SHALL print what differs and continue

### Requirement: Placement of a template

A template SHALL be interpreted in the ribosome structure's own frame, N-terminus first, its last row being the C-terminal residue. It SHALL be translated so that last row coincides with the run's P-site restraint target, and SHALL NOT be rotated. For `L0` at most the template's residue count, the last `L0` rows SHALL be used. For `L0` greater than that count, every template row SHALL be used and residues 1 to `L0 − N` SHALL be placed outward along the direction of the template's two outermost rows, one CG bond apart.

#### Scenario: A start longer than the template
- **WHEN** `L0` exceeds the template's residue count
- **THEN** consecutive distances across the join SHALL equal the CG bond length within tolerance
- **AND** the extrapolated residues SHALL lie beyond the tunnel exit

### Requirement: Validation before dynamics

A seeded structure SHALL be checked before minimization: consecutive CA distances within 10% of the CG bond length, and every bead no closer to a ribosome bead than a stated floor. A failure SHALL raise an error naming the file and residue, and SHALL NOT be repaired silently.

#### Scenario: A buried bead
- **WHEN** any seeded bead lies closer to the ribosome than the floor
- **THEN** the run SHALL abort naming that residue and its clearance

### Requirement: Building a template

A tool SHALL write a template from the output of a finished synthesis, given its output root, a nascent length and a residue count, by keeping the last residues of that length's final structure. It SHALL fail if the source run used a ribosome structure other than the one the template records.
