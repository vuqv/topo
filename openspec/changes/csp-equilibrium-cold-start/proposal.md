# Proposal

> **Status: design settled with Quyen on 2026-12-29; not yet implemented.** All three open questions are answered below. Implementation waits until Quyen has looked at the L1grow trajectory the template would be cut from. The branch `feat/csp-cold-start` exists as a worktree at `src/topo-coldstart` on Roar; `main` and `feat/tis-mrna` are untouched.

> **Canonical copy.** A read-only copy for the owner lives in the chaperna vault at `openspec/changes/csp-equilibrium-cold-start/`; changes are made here.


## Why

TOPO starts a synthesis at nascent length `L0` by laying residues 1 to `L0` in a straight line along the tunnel axis from the P-site, one CG bond apart, with a 0.03 nm zig-zag to keep the bond angles finite (`cold_start_positions`, `topo/csp/core.py`).

That line is not inside the tunnel. Measured against TOPO's own truncated human 60S, excluding the two tRNAs, the straight axis comes within **0.8 Å** of a ribosome bead somewhere between the PTC and the exit, while a clearance-maximising path keeps **5.3 Å** and drifts up to 14.9 Å off axis. TOPO seeds a residue using 5 Å as the nascent radius, since the largest amino acid's own radius is 3.82 Å, so a bead 0.8 Å from a ribosome bead starts deep inside the stiff 12-10-6 wall.

The consequence was measured in chaperna step a006 on 2026-12-28, at five nascent lengths with the human 60S:

- Every length diverged with `Particle position is NaN` and was re-run by the stability guard at a halved time step, 0.0075 ps at lengths 200, 972 and 1,682 and 0.001875 ps at 1,165 and 1,540.
- Throughput was 300 to 900 steps per second, against **7,000 to 17,400** for the same model and ribosome when the chain was instead grown from residue 1, where no line is ever laid down.
- The projected cost of one JMJD3 translation fell from 221 days to about 11 days per copy once the start was sound, so the straight layout, not the bead model, was the obstacle.

Quyen's judgement (2026-12-28): the straight line was a convenience, it does not work for most cases, and it should not continue to exist.

## What Changes

- With an explicit ribosome and `L0 > 1`, the initial coordinates come from an **equilibrated template**: real positions taken from a finished synthesis that grew from `L0 = 1`, in which the tunnel filled by itself.
- A template is **tied to one ribosome structure**. The tunnel's shape differs between organisms, so a template records the ribosome file and its checksum, and a run refuses a template built against a different structure.
- A new tool builds a template from a finished run's output, carrying its provenance.
- The template is validated when it is loaded: residue count, bond lengths, clearance from the ribosome, and the starting interaction energy. A failure is an error, never a silent repair.
- The straight layout is **removed from the bead path**. It stays only where it is correct: the cylinder runner, whose bore is analytic and on-axis, and the single residue of `L0 = 1`.

## Impact

- `topo/csp/core.py`: `cold_start_positions` is replaced for the bead path; `run_length` gains the template as its seed for `L == L0`.
- `topo/csp/protocol.py`: one new control-file key, and an error when `L0 > 1` without a template.
- `topo/csp/cylinder.py`: unchanged behaviour, straight layout retained.
- New: a template builder and per-organism template files under `assets/csp/prepare_ribosome/structures/<organism>/`.
- Runs with `L0 = 1` are unaffected, so the validated tutorials and Quyen's FRQ runs keep their behaviour.
