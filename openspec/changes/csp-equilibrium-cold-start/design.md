# Design

> **Status: awaiting Quyen's approval, written 2026-12-28.** Nothing is implemented. The branch `feat/csp-cold-start` exists as a worktree at `src/topo-coldstart` on Roar; `main` and `feat/tis-mrna` are untouched.

> **Canonical copy.** A read-only copy for the owner lives in the chaperna vault at `openspec/changes/csp-equilibrium-cold-start/`; changes are made here.


## What a template is

A template is a list of CA positions in the ribosome structure's own frame, N-terminus first, the last row being the C-terminal residue that sits at the PTC. It is cut from the final structure of a synthesis that grew from `L0 = 1` with the same ribosome, so every bead in it has already been equilibrated against the real wall rather than placed by a rule.

The source for the human 60S is in hand: `chaperna_data/a006_nascent_no_utr/speed/L1grow/r001/synth_out/L_060/traj_final.pdb`, 60 residues of JMJD3, in which residue 60 sits at the PTC (x = 6.7 Å) and residue 1 has reached the exit vestibule (x = 88.7 Å).

## Decisions

**The template is organism-dependent (Quyen, 2026-12-28).** The bore of the 60S differs between organisms, so coordinates equilibrated in one do not belong in another. A template therefore carries the ribosome's file name and SHA-256, and a run that supplies a different structure is refused rather than warned. Templates live beside the ribosome they belong to, as `<ribosome stem>_coldstart.pdb`.

**Translation, not fitting.** Template and run share one frame, so the template is moved rigidly until its last row sits on the run's P-site target, and never rotated. The P-site target is solved at run time by `optimal_ptc_targets`, so the shift is small but not zero.

**Beyond the template, straight is right.** A template covers the residues that occupy the tunnel, about 25 at full extension and more when the chain is compact. For `L0` larger than the template, the extra residues continue straight outward along the direction of its outermost two beads: past the exit there is nothing to collide with, which is Quyen's point and the one case where a line is sound.

**Geometry transfers, chemistry does not.** The positions come from another protein's residues, so only the path is reused; the bead radii of the run's own sequence apply. The seeded structure is minimized and then runs for one codon's dwell before the next residue arrives, as any cold start does.

## Open questions for Quyen

1. **Interface.** Look for `<ribosome stem>_coldstart.pdb` automatically and let `cold_start_pdb` override it, or require the key always? Automatic with an override is proposed.
2. **Checksum mismatch.** Refuse outright, or allow an explicit `cold_start_check = no` for the case where you know two structures are equivalent? Refusal with that escape hatch is proposed.
3. **One template or several.** Copies seeded from the same template share a conformation, so an ensemble started late is correlated by construction. Generating several templates, from different lengths of the same run or from independent runs, removes that at the cost of bookkeeping. Proposed: allow a directory of templates and pick one per copy, but implement the single-file case first.

## Risks

- **The emerged part is still a line.** For a late start only the in-tunnel residues are equilibrated; everything outside the exit is laid straight and has to collapse during the run. That is an assumption about the starting ensemble and belongs in any report that uses a late start, not a prediction of the model.
- **A template fixes one conformation of the tunnel occupant.** See open question 3.
- **Templates age with the asset.** If a ribosome structure is ever regenerated, its templates must be rebuilt; the checksum makes that failure loud instead of silent.
