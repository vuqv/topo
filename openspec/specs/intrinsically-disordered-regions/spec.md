# Intrinsically Disordered Regions Specification

## Purpose

Enable structure-based Gō-like modeling of intrinsically disordered regions (IDRs)
alongside folded domains in the same protein. IDRs are sequence-specific but
structurally undefined; their energetics must decouple excluded-volume (repulsive)
from attraction (sequence-specific) and use transferable per-residue radii instead
of structure-derived ones.

The implementation lives in three files: config parsing and energy model
(`topo.utils.nonbonded`), native-contact analysis masking (`topo.analysis.native_contacts`),
and optimizer scoring (`topo.optimize.optimize`). The user-facing interface is
a `disordered:` YAML section in the domain definition file, specifying which
residues are disordered and selecting the parameter set (`model:`). The pair force
used for disordered residues also evaluates every pair with an RNA bead when a system
contains RNA; those pairs are specified in `rna-interactions`.

Scope notes and known limitations:

- IDR pairs always use `nscale = 1.0` and are **not part** of the folding-stability
  ladder; they are governed by the selected parameter set.
  See Relationship to nscale-Optimization.
- Disordered residues marked in the YAML override any declared domain membership
  (if a residue appears in both, disorder wins; see the overlap scenario).
- Single-chain only: the `disordered:` section contains residue IDs only, with
  no chain qualifier. Multi-chain disorder requires separate sections per chain
  (not yet implemented).
- IDR↔folded cross-attraction (`cross_scale`/O'Brien `interact_scale`) is
  deliberately omitted; it is documented as an extension point only.
## Requirements
### Requirement: YAML Configuration Parsing

The domain-definition YAML file SHALL accept an optional top-level `disordered:`
section containing residue IDs and an optional `model:` key. This section SHALL be
parsed by `read_yaml_config()` in `topo.utils.nonbonded`.

#### Scenario: disordered section with residue list only

- **WHEN** the YAML contains a `disordered:` section giving only residue IDs (1-indexed)
- **THEN** those residues are marked disordered
- **AND** the model defaults to `bt`

#### Scenario: disordered section with explicit parameters

- **WHEN** the YAML contains `disordered: { residues: [42, 43, ...], model: hps_urry }`
- **THEN** those residues are marked disordered and the named model is used

#### Scenario: Missing disordered section

- **WHEN** the YAML omits `disordered:` entirely
- **THEN** no residues are marked disordered
- **AND** apply_disorder() is not called (energy model is unaffected)
- **AND** build_native_contacts() is called without a `disorder` argument (analysis unaffected)

#### Scenario: Empty disordered section

- **WHEN** the YAML contains `disordered: []` or `disordered: { residues: [] }`
- **THEN** the disordered state is empty (no residues marked)
- **AND** apply_disorder() and analysis masking proceed as normal (no-op case)

#### Scenario: Invalid parameter types

- **WHEN** the YAML gives a `model:` that is not a supported model name, or any of the
  removed keys `idr_scale`, `eps_ev_kj`, or a non-zero `eps_gen_kj`
- **THEN** `read_yaml_config()` SHALL raise ValueError with a clear message

### Requirement: Three Pair Classes in the Energy Model

Residue pairs SHALL be partitioned across **two** `CustomNonbondedForce` objects
with **disjoint** interaction groups:

- **folded–folded** (neither residue disordered) — the existing Karanicolas–Brooks
  12-10-6, restricted to `{folded} × {folded}`. Native contacts, energies and radii
  SHALL be unchanged from a build with no `disordered:` section.
- **IDR–IDR** and **IDR–folded** — a second force using the Ashbaugh–Hatch potential
  on a plain 12-6, on groups `{idr} × {idr}` and `{idr} × {folded}`.

The IDR force SHALL implement the λ form, with `σ_ij = 2^(−1/6)·R_ij`:

```
r ≤ R_ij :  U = 4ε[(σ_ij/r)¹² − (σ_ij/r)⁶] + (1 − λ_ij)·ε
r >  R_ij :  U = λ_ij · 4ε[(σ_ij/r)¹² − (σ_ij/r)⁶]
```

The force SHALL take a per-pair λ table, the per-pair well-position matrix `R_ij`
(nm) and a scalar ε (kJ/mol), and SHALL contain no knowledge of how λ was derived.

`λ_ij` SHALL be the selected model's table value for the two residue types, for
**every** IDR-involving pair — IDR–IDR and IDR–folded alike. The folded/disordered
status of the partner SHALL NOT enter it. ε SHALL be the selected model's ε.

A model with **no** `disordered:` section SHALL build only the 12-10-6 force, with
no interaction group, taking the pre-existing code path unchanged.

#### Scenario: Folded–folded pairs unchanged
- **WHEN** a model is built with a `disordered:` section
- **THEN** every folded–folded well depth SHALL equal that from an otherwise identical
  build without that section, to floating-point equality
- **AND** every folded residue's `Rmin/2` SHALL be computed from the folded residues
  alone (disordered residues are not candidates for the nearest non-contact partner),
  so it is greater than or equal to its folded-only value
- **AND** every folded–folded well position not involving a residue whose `Rmin/2`
  changed SHALL equal its folded-only value

#### Scenario: The two forces partition the pairs
- **WHEN** a model with disordered residues is built
- **THEN** no residue pair SHALL appear in the interaction groups of both forces
- **AND** the 12-10-6 force's groups SHALL contain no disordered bead

#### Scenario: IDR–IDR pairs with attraction
- **WHEN** both residues in a pair are marked disordered
- **THEN** the pair's λ SHALL equal the model's table value for the two residue types
- **AND** the well SHALL be positioned at the sum of the two residues' per-AA `Rmin/2`

#### Scenario: IDR–folded pairs
- **WHEN** a pair has exactly one disordered residue
- **THEN** its λ SHALL be the model's table value for the two residue types
- **AND** SHALL equal the λ an IDR–IDR pair of the same two residue types receives

#### Scenario: Minimum and depth
- **WHEN** a single pair is evaluated with `λ > 0`
- **THEN** the minimum SHALL lie at `r = R_ij` with `U = −λε`, and U SHALL be C¹ there

#### Scenario: Zero attraction is a clean excluded-volume bead
- **WHEN** a pair has `λ_ij = 0`
- **THEN** the IDR force SHALL be exactly zero for `r > R_ij`
- **AND** SHALL remain repulsive for `r < R_ij`

#### Scenario: Non-positive lambda has no well
- **WHEN** a single pair is evaluated with `λ ≤ 0`
- **THEN** `U` SHALL be non-negative and non-increasing in `r` everywhere

#### Scenario: The core is set by epsilon alone
- **WHEN** `λ_ij·ε` varies from 0 to 2 kJ/mol at the model's fixed ε
- **THEN** the radius at which `U = kT` SHALL change by less than 5 %

#### Scenario: Independent oracle agreement
- **WHEN** the IDR force energy is computed by OpenMM for the A.7 test system
- **THEN** it SHALL equal a numpy evaluation of the formula above from the λ and R
  matrices, to relative 1e-9

### Requirement: Radii: Structural vs. Transferable

Disordered residues SHALL take the transferable per-amino-acid `Rmin/2` from the
parameter table directly. Folded residues SHALL keep their structure-derived
Karanicolas–Brooks `Rmin/2`. Both populations therefore carry the **same quantity**,
and every pair SHALL combine by the plain sum rule
`R_ij = Rmin/2_i + Rmin/2_j`, including IDR–folded cross pairs.

No σ-conversion (division by `2^(1/6)`) SHALL be applied when populating the
per-residue radius array. The conversion belongs inside the IDR force's own
expression, where `σ = 2^(−1/6)·R_ij` recovers the van der Waals sum.

#### Scenario: IDR radii override
- **WHEN** a residue is marked disordered
- **THEN** its `Rmin/2` SHALL equal the parameter-table value for its residue type
- **AND** SHALL NOT be divided by `2^(1/6)`

#### Scenario: CSP ribosome excluded-volume consistency
- **WHEN** CSP passes the overridden per-residue radius array to the ribosome–NC
  excluded-volume layer
- **THEN** that layer SHALL see the same IDR radii as the intra-chain model

#### Scenario: No disordered residues → radii unchanged
- **WHEN** the `disordered:` section is absent or empty
- **THEN** all residues SHALL keep their original radii

#### Scenario: Sigma matches published HPS values
- **WHEN** `σ = (Rmin/2_i + Rmin/2_j)/2^(1/6)` is computed for `i = j`
- **THEN** it SHALL agree with the published HPS per-residue σ to within 2 % for all
  20 amino acids

### Requirement: Native Contact Masking in the Energy Path

The energy path (`build_nonbonded_interaction()` → `apply_disorder()`) SHALL
drop all native-contact entries for pairs involving a disordered residue.
IDR–IDR and IDR–folded pairs are rebuilt from the selected model's λ table, and
their native contacts are permanently removed.

#### Scenario: Native contacts dropped for IDR-involving pairs

- **WHEN** `apply_disorder()` is called
- **THEN** every `eps_ij[i, j]` entry where `i` or `j` is in `dis_idx` is overwritten
  with `λ_ij · ε` from the selected model, by the two residue types
- **AND** the same rule applies whether one or both residues are disordered
- **AND** the folded–folded block is byte-identical to a folded-only run

#### Scenario: Apply disorder is called last

- **WHEN** the full non-bonded build is complete (HB, BS, SS all summed;
  domain scaling applied)
- **THEN** `apply_disorder()` is invoked, overwriting only IDR-involving pairs
- **AND** no subsequent build step modifies those entries

### Requirement: Native Contact Masking in the Analysis Path

The analysis path (`build_native_contacts()` in `topo.analysis.native_contacts`)
SHALL mask IDR-involving pairs from the native-contact count and Q metric,
separate from the energy masking. This ensures that Q values and stability
measures correctly exclude interactions that the simulation does not form
(disordered residues do not have native conformations).

**Design rationale:** The Q metric counts native contacts that remain in the
trajectory, compared to the reference structure. IDR residues have no reference
native state in the input structure; their contacts (if any) are coincidental
and do not reflect the disorder model. Including them inflates Q (denominator
is too small) and can make the folded core appear more unstable than it is.

#### Scenario: Disorder masking in Q calculation

- **WHEN** `build_native_contacts()` is called with `disorder=np.array([42, 43, ...])`
- **THEN** pairs involving any residue in the disorder array are excluded from
  the native-contact list
- **AND** the Q numerator (observed native contacts) and denominator (total native
  contacts) both exclude IDR-involving pairs
- **AND** effective domain membership becomes `declared_domain - disordered_residues`

#### Scenario: Optimizer threads disorder into Q calculation

- **WHEN** the optimizer runs with an active `disordered:` section
- **THEN** it passes the disorder array to `build_native_contacts(..., disorder=...)`
- **AND** Q values reflect folded-domain stability only

#### Scenario: No disorder → masking disabled

- **WHEN** no `disordered:` section is present in the domain definition
- **THEN** `build_native_contacts()` is called with `disorder=None` (default)
- **AND** all native contacts are included (no masking)

---

### Requirement: Relationship to nscale-Optimization

IDR pairs SHALL never be scaled by `nscale` and are **never part** of the
folding-stability ladder. The optimizer (`topo.optimize`) SHALL NOT tune IDR
energetics: they are fixed by the selected model.

**Design rationale:** `nscale` tunes folded-domain stability. IDR residues have
no folded reference; the ladder assumption (raising nscale → more stable) is
invalid. IDR energetics come from a calibrated parameter set instead.

#### Scenario: IDR pairs use raw (unscaled) SS energy

- **WHEN** `apply_disorder()` fills IDR-involving well depths
- **THEN** each is `λ_ij · ε` from the model's residue-pair table
- **AND** it is **not** multiplied by any domain `nscale` factor
- **AND** for the `bt` model the table derives from the raw BT energy, not from the
  domain-scaled sidechain–sidechain energy

#### Scenario: Optimizer must see disorder active

- **WHEN** the optimizer calibrates `nscale` values
- **THEN** it must run with the `disordered:` section active (energy via
  `apply_disorder()` applied, Q via masked `build_native_contacts()`)
- **AND** if the optimizer is run on a folded-only version (disorder removed),
  it will calibrate `nscale` values that are too low, leading to under-stability
  at production (when disorder is re-added)
- **AND** if Q masking is omitted (Q counts IDR contacts), the optimizer will
  calibrate nscale values that are too high, over-stabilizing the folded core

**Recommendation:** Always optimize with `disordered:` active. If domain
boundaries must be refined, do so in the folded model first, then re-optimize
with disorder.

#### Scenario: Domain X and disordered residues coexist

- **WHEN** the domain definition declares domains for a subset, leaving some
  unassigned AND some residues are marked disordered
- **THEN** unassigned residues form domain X (pinned at nscale 1.0)
- **AND** disordered residues are separate (not part of X, governed by the model)
- **AND** both paths (energy + analysis) respect both sets (see nscale-optimization
  spec for domain X details)

### Requirement: Fully-Disordered Short-Circuit

When a protein is fully disordered (every residue is marked disordered, or zero
SS native contacts would result), the system SHALL recognize this and handle it
gracefully.

#### Scenario: Fully disordered input to optimizer

- **WHEN** all residues are marked disordered (or every SS contact is masked)
- **THEN** the optimizer detects zero native SS contacts to optimize
- **AND** it exits cleanly without searching (no ladder stages)
- **AND** it reports in the log that there was nothing to optimize
- **AND** the domain definition is left unchanged

#### Scenario: Fully disordered MD simulation

- **WHEN** the protein is fully disordered and MD is run (no optimization)
- **THEN** the simulation executes normally with IDR–IDR energies only
- **AND** the trajectory shows only disorder dynamics (no folded-domain motion)

---

### Requirement: Overlapping Domains and Disorder

If a residue is listed in both a declared domain and the `disordered:` section,
the disorder marking SHALL take precedence.

**Design rationale:** Disorder is a modeling choice that overrides structural
classification. A residue can be listed as part of a domain (e.g., from an
earlier fold prediction) but then marked disordered (e.g., from NMR or AlphaFold
confidence scores) in the same YAML.

#### Scenario: Residue in domain AND disordered

- **WHEN** residue 42 appears in `intra_domains: { D1: [40, 41, 42, ...] }`
  AND in `disordered: [42, 43, ...]`
- **THEN** residue 42 is treated as disordered
- **AND** in the energy path, residue 42 participates only in IDR–IDR and
  IDR–folded pairs
- **AND** in the analysis path, residue 42 is excluded from domain D1's native
  contacts (effective domain membership is D1 − {42})
- **AND** an info-level log line is emitted: "Residue 42 in both domain D1 and
  disordered; disorder takes precedence"

---

### Requirement: CSP Ribosome Integration

When the CSP (continuous synthesis pathway) is used with disordered residues,
the ribosome–nascent-chain excluded volume SHALL use the same per-residue radii
as the energy model. This ensures that a disordered nascent chain interacts
consistently with the ribosome.

**Design rationale:** The `rmin_2_nm` array is the single source of per-residue
radii. By overriding it in place, both energy and CSP consumers see the same
radii without duplicating the logic.

#### Scenario: Disordered nascent chain in CSP

- **WHEN** CSP calls `precompute_contacts()` with an active `disordered:` section
- **THEN** the `rmin_2_nm` array passed to `setParticlesRadii()` has already been
  overridden by `apply_disorder()`
- **AND** nascent-chain–ribosome excluded-volume interactions use the per-AA
  transferable radii for disordered residues
- **AND** the L24 free-loop (if used) is unaffected (it has no `disordered:` section)

---

### Requirement: Behavioral Signatures in Simulation Trajectories

Simulations of mixed folded–IDR proteins SHALL exhibit characteristic RMSF
(root-mean-square fluctuation) and Rg (radius of gyration) signatures that
distinguish the folded and disordered regions.

#### Scenario: Mixed folded–IDR dynamics

- **WHEN** a protein is simulated with a folded core and disordered termini
- **THEN** the folded-core residues show RMSF ~0.7 Å (low fluctuation, stable)
- **AND** the IDR residues show RMSF ~17–26 Å (high fluctuation, diffusive)
- **AND** the overall Rg fluctuates around a mean that depends on the selected model

**Note:** This is an observation-based requirement, not a hard constraint. It is
validated by comparing to experimental SAXS or NMR data.

### Requirement: Interaction-Group Ownership

A force's interaction groups SHALL be set exactly once, by the code that creates the
force. No other code SHALL add interaction groups to a force it did not create.

OpenMM takes the **union** of interaction groups, so a later broader assertion
silently re-admits pairs the force no longer owns and causes them to be evaluated by
two forces at once, with no error raised.

Code that must restrict a force it did not create SHALL do so **only when that force
has no interaction groups**, i.e. only when no other component has claimed ownership.

#### Scenario: Ribosome append does not widen the contact force
- **WHEN** a ribosome is appended to a nascent model that has disordered residues
- **THEN** the 12-10-6 force's interaction groups SHALL still contain no disordered bead
- **AND** no pair SHALL be present in both nascent-side forces

#### Scenario: Ribosome append still restricts an unclaimed force
- **WHEN** a ribosome is appended to a model with no disordered residues
- **THEN** the 12-10-6 force SHALL be restricted to `{nascent} × {nascent}`

#### Scenario: Replication preserves the partition
- **WHEN** a model with disordered residues is replicated into N non-interacting copies
- **THEN** each force's template groups SHALL be reproduced per copy with an index offset
- **AND** no pair SHALL be present in both forces
- **AND** no interaction group SHALL span two copies

#### Scenario: Replicated energy is exactly N times one copy
- **WHEN** a model is replicated into N non-interacting copies
- **THEN** the potential energy SHALL equal N × the single-copy energy to within
  floating-point tolerance

### Requirement: Continuous Synthesis with a Disordered Nascent Chain

The CSP path SHALL support a `disordered:` section in the nascent chain's domain
definition. The disorder mask SHALL be sliced to the emerged chain at each length,
using the existing correspondence that particle `i` (`0..L-1`) is native residue
`i+1` and the contact subset is the top-left `L × L` block.

The nascent↔ribosome interaction SHALL remain a 12-10-6 with `RIBO_NC_EPS_KJ` for
**every** nascent bead, disordered or not. It is a separate force and SHALL NOT be
switched by disorder.

#### Scenario: Fully disordered emerged chain
- **WHEN** the emerged chain length is within the disordered prefix
- **THEN** the 12-10-6 force's interaction group SHALL be empty and contribute zero
- **AND** the build SHALL succeed and produce finite energies

#### Scenario: Mixed chain
- **WHEN** the emerged chain contains both folded and disordered residues
- **THEN** the IDR force SHALL carry both `{idr}×{idr}` and `{idr}×{folded}` groups

#### Scenario: Every force sees every particle
- **WHEN** the ribosome is appended
- **THEN** every `CustomNonbondedForce` SHALL hold one parameter entry per system
  particle, and all SHALL have identical exclusion lists

### Requirement: Model Selection
The `disordered:` section SHALL accept an optional `model:` key naming the parameter set
that supplies λ and ε. The supported models SHALL be `bt`, `hps_urry` and `calvados2`; `bt` SHALL be
the default. The selected model SHALL fill λ for every IDR-involving pair by the two
residue types; folded–folded entries SHALL NOT be touched.

#### Scenario: Default model is BT
- **WHEN** a `disordered:` section has no `model:` key
- **THEN** the build SHALL use the `bt` model

#### Scenario: Cross pairs use the same table
- **WHEN** a pair has exactly one disordered residue
- **THEN** its λ SHALL be the model's table value for the two residue types
- **AND** SHALL equal the λ an IDR–IDR pair of the same two residue types receives

#### Scenario: Unknown model
- **WHEN** `model:` is none of `bt`, `hps_urry` and `calvados2`
- **THEN** the build SHALL fail with an error listing the supported models

### Requirement: Shipped Pair-Table Parameter Sets
Every supported model SHALL be a shipped data file declaring a symmetric residue-pair
table `λ_ij` for the 20 standard amino acids, rounded to 4 decimals, together with its ε
(kJ/mol) and a citation. A model file SHALL NOT define bead sizes.

- `bt`: `λ_ij = 0.10·ε_BT,ij / ε` with `ε = 0.8368 kJ/mol`, where `ε_BT,ij` is the shifted
  Betancourt–Thirumalai energy topo already uses.
- `hps_urry`: `λ_ij = (λ_i + λ_j)/2` from the published per-residue λ (Regy et al.
  2021), with `ε = 0.8368 kJ/mol`. Published non-positive values SHALL be kept.
- `calvados2`: `λ_ij = (λ_i + λ_j)/2` from the published CALVADOS 2 per-residue λ
  (Tesei & Lindorff-Larsen 2022), with `ε = 0.8368 kJ/mol`. Only λ SHALL be taken from
  CALVADOS 2; its σ, charges and bond length SHALL NOT be used.

#### Scenario: Complete, symmetric coverage
- **WHEN** a model file is loaded
- **THEN** it SHALL define `λ_ij` for all 20×20 standard residue pairs with
  `λ_ij = λ_ji`, or the load SHALL fail naming what is missing

#### Scenario: BT table matches its source
- **WHEN** the shipped `bt` table is compared with `0.10·ε_BT,ij / 0.8368` recomputed
  from the shipped BT potential
- **THEN** every entry SHALL agree after rounding to 4 decimals

#### Scenario: HPS-Urry table matches the publication
- **WHEN** the shipped `hps_urry` table is loaded
- **THEN** selected entries SHALL equal `(λ_i + λ_j)/2` computed by hand from the cited
  per-residue values (pinned in a test)

#### Scenario: CALVADOS 2 table matches the publication
- **WHEN** the shipped `calvados2` table is loaded
- **THEN** selected entries SHALL equal `(λ_i + λ_j)/2` computed by hand from the cited
  per-residue values (pinned in a test)
- **AND** every entry SHALL be positive, the smallest being GLU–GLU

### Requirement: Model-Independent Bead Sizes
Bead sizes SHALL NOT depend on `model:`. An IDR residue's `Rmin/2` SHALL be its
per-residue value from the model parameters, a folded residue's SHALL be its
structure-derived Karanicolas–Brooks value, and every IDR-involving pair SHALL use
`R_ij = Rmin/2_i + Rmin/2_j`, `σ_ij = R_ij / 2^(1/6)`.

The per-residue table value SHALL be `rvdw·2^(1/6)`, where `rvdw` is the transferable
van der Waals radius of the residue type.

#### Scenario: Radii are the same under every model
- **WHEN** the same structure and `disordered:` residues are built with each supported
  model
- **THEN** the per-residue `Rmin/2` array and the well-position matrix SHALL be identical

#### Scenario: Self-pair sigma is twice the van der Waals radius
- **WHEN** `σ = (Rmin/2_i + Rmin/2_i)/2^(1/6)` is computed for a disordered residue
- **THEN** it SHALL equal `2·rvdw` of that residue type

### Requirement: Removed Tuning Keys
`idr_scale` and `eps_ev_kj` SHALL NOT be accepted in the `disordered:` section. Their
values are fixed by the selected model.

#### Scenario: idr_scale is rejected
- **WHEN** a `disordered:` section contains `idr_scale`
- **THEN** the build SHALL fail with an error naming `idr_scale` and pointing to `model:`

#### Scenario: eps_ev_kj is rejected
- **WHEN** a `disordered:` section contains `eps_ev_kj`
- **THEN** the build SHALL fail with an error naming `eps_ev_kj` and pointing to `model:`

### Requirement: Co-Translational Consistency
In continuous synthesis (ribosome present), the λ matrix SHALL be built once for the
full chain and sliced per nascent length exactly as the well-position matrix is. The
IDR force SHALL NOT evaluate any pair involving a ribosome bead, and NC↔ribosome
interactions SHALL remain the O'Brien excluded-volume and Yukawa terms for every
`model:`.

#### Scenario: Refactor leaves CSP energies unchanged
- **WHEN** the λ-form refactor is applied with λ computed at full precision
- **THEN** every force energy (including NC↔ribosome excluded volume and Yukawa) at each
  pinned nascent length SHALL match the pre-change snapshot

#### Scenario: Ribosome beads are outside the IDR force
- **WHEN** ribosome bead positions are changed while nascent positions are fixed
- **THEN** the IDR force energy SHALL be unchanged

#### Scenario: NC-ribosome radii do not depend on the model
- **WHEN** a co-translational system is built with each supported model
- **THEN** the radii passed to the NC↔ribosome force SHALL be identical

## Scenarios for Testing

These scenarios correspond to test cases in `tests/test_idr.py`:

| Test ID | Scenario | Coverage |
|---------|----------|----------|
| 1 | Baseline: folded-only, no disordered section | No-op guarantee |
| 2 | Single IDR residue; IDR–IDR and IDR–folded pairs | Pair class masking |
| 3 | Multiple IDR regions; cross-domain interference | Overlaps + masking |
| 4 | Behavioral MD with mixed folded–IDR | Trajectory dynamics (manual) |
| 5 | Fully disordered input; short-circuit check | Edge case: zero SS contacts |
| 6 | Shipped models `bt`, `hps_urry`, `calvados2` | Model selection and tables |
| 7 | `idr_scale`, `eps_ev_kj`, non-zero `eps_gen_kj` | Removed keys are rejected |
| 8 | Disorder + domain X coexistence | Multiple unassigned classes |
| 9 | Q masking: effective domain membership | Analysis path correctness |
| 10 | CSP integration: radii consistency | Ribosome excluded volume |
| 11 | Optimizer with disorder active vs. folded-only | Ladder calibration difference |

---

## Configuration Examples

### Minimal: disordered residue list only

```yaml
n_residues: 100
intra_domains:
  A: {residues: [21-100], nscale: 1.5}
disordered:
  residues: [1-20]
```

Uses the default model, `bt`.

### Explicit model

```yaml
n_residues: 100
intra_domains:
  A: {residues: [21-100], nscale: 1.5}
disordered:
  residues: [1-20]
  model: calvados2      # bt (default) | hps_urry | calvados2
```

### Edge case: fully disordered

```yaml
n_residues: 100
disordered:
  residues: [1-100]
```

No `intra_domains` declared; every residue is disordered. The optimizer exits without
searching; MD simulates the disordered chain only.

---

## References

- Implementation: `topo/utils/nonbonded.py` (config parsing, `apply_disorder()`)
- Analysis: `topo/analysis/native_contacts.py` (disorder masking in Q)
- Optimizer: `topo/optimize/optimize.py` (Scorer threads disorder)
- Tests: `tests/test_idr.py`, `tests/test_idr_baseline.py`
- User guide: `docs/usage/disordered_regions.rst`
- Design record: `review/DISORDER_IDR_SPEC.md` (closed design questions)
- CSP integration: `topo/csp/core.py` (ribosome excluded volume)

---

## Related Specifications

- **nscale-Optimization**: IDR pairs always use `nscale = 1.0` and do not climb
  the folding ladder. The optimizer must see disorder active to calibrate folded
  `nscale` correctly. See "Relationship to nscale-Optimization" above.
- **Isolated-Protein-Simulation**: The energy-model build (including disorder
  masking) is a dependency of the MD runner. See the runner's "Dependency:
  non-bonded force field" requirement.
