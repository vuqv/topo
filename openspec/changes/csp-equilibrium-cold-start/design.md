# Design

> **Status: design settled with Quyen on 2026-12-29; not yet implemented.** All three open questions are answered below. Implementation waits until Quyen has looked at the L1grow trajectory the template would be cut from. The branch `feat/csp-cold-start` exists as a worktree at `src/topo-coldstart` on Roar; `main` and `feat/tis-mrna` are untouched.

> **Canonical copy.** A read-only copy for the owner lives in the chaperna vault at `openspec/changes/csp-equilibrium-cold-start/`; changes are made here.


## What a template is

A template is a list of CA positions in the ribosome structure's own frame, N-terminus first, the last row being the C-terminal residue that sits at the PTC. It is cut from the final structure of a synthesis that grew from `L0 = 1` with the same ribosome, so every bead in it has already been equilibrated against the real wall rather than placed by a rule.

The source for the human 60S is in hand: `chaperna_data/a006_nascent_no_utr/speed/L1grow/r001/synth_out/L_060/traj_final.pdb`, 60 residues of JMJD3, in which residue 60 sits at the PTC (x = 6.7 Å) and residue 1 has reached the exit vestibule (x = 88.7 Å).

## Decisions

**The template is organism-dependent (Quyen, 2026-12-28).** The bore of the 60S differs between organisms, so coordinates equilibrated in one do not belong in another. A template therefore carries the ribosome's file name and SHA-256, and a run whose automatically found template was built against a different structure is refused rather than warned. Templates live beside the ribosome they belong to, as `<ribosome stem>_coldstart.pdb`.

**Translation, not fitting.** Template and run share one frame, so the template is moved rigidly until its last row sits on the run's P-site target, and never rotated. The P-site target is solved at run time by `optimal_ptc_targets`, so the shift is small but not zero.

**Beyond the template, straight is right.** A template covers the residues that occupy the tunnel, about 25 at full extension and more when the chain is compact. For `L0` larger than the template, the extra residues continue straight outward along the direction of its outermost two beads: past the exit there is nothing to collide with, which is Quyen's point and the one case where a line is sound.

**Geometry transfers, chemistry does not.** The positions come from another protein's residues, so only the path is reused; the bead radii of the run's own sequence apply. The seeded structure is minimized and then runs for one codon's dwell before the next residue arrives, as any cold start does.

## Settled with Quyen, 2026-12-29

1. **Interface: automatic, with an override.** The template is looked for as `<ribosome stem>_coldstart.pdb` beside the ribosome structure, and `cold_start_pdb` overrides that when it is set.
2. **A checksum mismatch is refused** for the template found beside the ribosome, since tunnel geometry is organism-specific. Naming one with `cold_start_pdb` makes the mismatch advisory instead: the override and the escape are the same act, so there is no second key (Quyen, 2026-12-29). `cold_start_check` was dropped for that reason.
3. **One template first.** A directory of templates, one per copy, is the eventual goal; the single-file case is implemented first.

## Risks

- **The emerged part is still a line.** For a late start only the in-tunnel residues are equilibrated; everything outside the exit is laid straight and has to collapse during the run. That is an assumption about the starting ensemble and belongs in any report that uses a late start, not a prediction of the model.
- **A template fixes one conformation of the tunnel occupant.** Under decision 3 the single-file case comes first, so until several templates exist, every copy of a late-started ensemble begins from the same in-tunnel conformation and the copies are correlated by construction. Any report of such an ensemble has to say so.
- **Templates age with the asset.** If a ribosome structure is ever regenerated, its templates must be rebuilt; the checksum makes that failure loud instead of silent.
