## MODIFIED Requirements

### Requirement: Configuration validation and coupled options

The parser SHALL enforce the physical dependencies between options:

- Pressure coupling (`pcoupl = yes`) SHALL require periodic boundary conditions
  (`pbc = yes` with a valid box).
- `tcoupl = no` SHALL be rejected with an error that asks for `tcoupl = yes`,
  because every run uses Langevin dynamics.
- Energy minimization SHALL be off when a checkpoint is loaded (`restart = yes`
  and the checkpoint exists), regardless of the `minimize` setting.
- `pbc = yes` with a missing or unparseable `box_dimension` SHALL disable PBC
  (keeping the flag consistent with the absent box) rather than proceed with an
  undefined box.

#### Scenario: Pressure coupling without a box

- **WHEN** `pcoupl = yes` but `pbc` is off
- **THEN** configuration fails with an assertion error

#### Scenario: Restart disables minimization

- **WHEN** `restart = yes`, `minimize = yes` and the checkpoint exists
- **THEN** minimization is forced off (the loaded state, not the input geometry,
  is simulated)

#### Scenario: Invalid box turns PBC off

- **WHEN** `pbc = yes` but `box_dimension` is empty or unparseable
- **THEN** PBC is disabled and the run proceeds without a periodic box

#### Scenario: Thermostat switched off

- **WHEN** `tcoupl = no`
- **THEN** reading the control file fails with an error that names the key

### Requirement: Build-time structure sanity checks

On a fresh build (no checkpoint is loaded) the system object SHALL be validated: bond
distances SHALL always be checked, and an initial-energy / large-force check
SHALL run on the input structure. On restart the large-force / initial-energy
check SHALL be skipped, because the loaded checkpoint state — not the input
geometry — is what is simulated.

#### Scenario: Fresh build checks input structure

- **WHEN** a fresh run builds the model
- **THEN** bond distances and initial large forces are checked

#### Scenario: Restart skips the initial-energy check

- **WHEN** `restart = yes` and the checkpoint exists
- **THEN** the build skips the large-force / initial-energy check on the input
  structure

### Requirement: Topology and native-reference dumps

The build SHALL write the single-chain topology as `<outname>.psf` and the input
structure coarse-grained to Cα resolution as `<pdbstem>_CA.pdb` (named from the
input structure, as an alignment reference for the trajectory). The Cα file SHALL hold
the coordinates of the input structure, also when the model is minimized or restarted.

#### Scenario: Reference artifacts written

- **WHEN** the model is built from `P0CX28_clean.pdb`
- **THEN** `<outname>.psf` and `P0CX28_clean_CA.pdb` are written to the output
  directory

#### Scenario: Reference does not depend on minimization

- **WHEN** the model is built with `minimize = yes`, with any RNA model, or after a restart
- **THEN** `P0CX28_clean_CA.pdb` holds the Cα coordinates of `P0CX28_clean.pdb`

### Requirement: Fresh-run velocities and minimization

For a fresh run, velocities SHALL be drawn from the Boltzmann distribution at
`ref_t`. Energy minimization of the input structure SHALL run when `minimize` is
on (the default for a fresh run) and SHALL be skipped when a checkpoint is loaded.

#### Scenario: Boltzmann velocities

- **WHEN** a fresh run starts
- **THEN** initial velocities are assigned from the Boltzmann distribution at
  `ref_t`

### Requirement: Restart from checkpoint

When `restart = yes` and the checkpoint file exists, positions AND velocities
SHALL be loaded from the checkpoint and the step count resumed from the saved
state; the loaded-state potential energy SHALL be reported. When `restart = yes`
but the checkpoint is missing, the runner SHALL warn and start fresh (coordinates
from `init_position` or `pdb_file`, Boltzmann velocities at `ref_t`). That fresh run
SHALL minimize and write all its output files as with `restart = no`.

#### Scenario: Restart with checkpoint present

- **WHEN** `restart = yes` and the checkpoint exists
- **THEN** positions, velocities, and step count are restored from it

#### Scenario: Restart with checkpoint missing

- **WHEN** `restart = yes` but the checkpoint file is absent
- **THEN** the runner warns and starts a fresh run
