## ADDED Requirements

### Requirement: Models Compared with the Same Bead Sizes
A published comparison of the shipped IDR models SHALL use runs that share one per-residue `Rmin/2` table and one set of simulation settings.

#### Scenario: Benchmark in the documentation
- **WHEN** the documentation compares the radius of gyration of `bt`, `hps_urry` and `calvados2` with experiment
- **THEN** the three sets of runs used the same `Rmin/2` table, time step and electrostatics
