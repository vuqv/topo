# Tutorial A.7: A protein with intrinsically disordered regions (IDRs)

**Goal:** simulate a protein that is part folded, part disordered, and see the
disordered regions behave as flexible, non-folding chains while the folded core
keeps its structure. This is the only new ingredient beyond Tutorial A.2: a
`disordered:` section in `domain.yaml`.

**Time:** ~2 minutes on a CPU for the 100 000-step demo (365 residues).

**Prerequisite:** do [Tutorial A.1](A1_single_domain.md) and
[Tutorial A.2](A2_multidomain.md) first. This tutorial reuses the same runner and
the same `domain.yaml` file, adding one section.

![P28566 at 300 K: the tail and the loop move, the core does not](img/process.gif)

*P28566 at 300 K (1.5 ns), aligned on the folded core. Grey: folded core. Orange: disordered N-terminal tail. Blue: disordered intracellular loop.*

---

## The system

`P28566` (5-HT<sub>1E</sub> receptor, 365 residues) modelled from its AlphaFold
structure. We treat it as one folded domain plus two intrinsically disordered
regions (IDRs):

- folded core: most of the chain (domain `A`), held together by native contacts;
- N-terminal tail (residues 1–18): disordered;
- long intracellular loop (residues 218–281): disordered.

An IDR is not a fold, so its equilibrium shape is set by the *potential*, not by the
AlphaFold coordinates: TOPO removes the native contacts of the disordered residues
and replaces them with a weak, non-specific attraction, so those regions relax into
a flexible ensemble while the core stays folded.

## Files in this folder

| File | Role |
|------|------|
| `P28566.pdb` | Input structure (AlphaFold model; TOPO keeps only the CA atoms). |
| `domain.yaml` | Folded domain `A` plus a `disordered:` section marking the IDRs. |
| `md.ini` | Simulation configuration (steps, temperature, I/O, hardware). |
| `P28566_stride.dat` | Precomputed STRIDE H-bonds (so the run does not call STRIDE). |

## The one new thing: the `disordered:` section

Open `domain.yaml`. Compared with a normal folded `domain.yaml`, the only addition
is the `disordered:` block:

```yaml
n_residues: 365
intra_domains:
  A:
    residues: [18-164, 177-219, 279-363]
    nscale: 2.5044
disordered:
  residues: [1-18, 218-281]     # N-terminal tail + long intracellular loop
  model: bt                     # IDR parameter set: bt (default) | hps_urry | calvados2
```

- `residues`: the residues to treat as disordered. Their native contacts
  (H-bond, backbone–sidechain, and sidechain–sidechain) are removed.
- `model`: the IDR parameter set (optional, default `bt`). A model is a shipped
  20×20 residue-pair table λ<sub>ij</sub> plus an energy scale ε = 0.8368 kJ/mol
  (0.2 kcal/mol). Every pair that involves a disordered residue interacts through
  an Ashbaugh–Hatch 12-6 potential whose well depth is λ<sub>ij</sub>·ε. The
  repulsive core is set by ε alone, so bead size does not depend on the well
  depth.
  - `bt`: λ<sub>ij</sub>·ε = 0.10 × the Betancourt–Thirumalai sidechain energy of
    the two residue types. The factor 0.10 was calibrated against SAXS radii of
    gyration for 18 disordered proteins.
  - `hps_urry`: λ<sub>ij</sub> is the mean of the two residues' HPS-Urry
    hydropathy values (Regy *et al.*, Protein Sci. 2021). Only λ is taken from
    HPS-Urry. Bead sizes, bonds, angles, torsions, exclusions, electrostatics and
    the cutoff remain TOPO's, so this is not the published HPS-Urry force field.
    In TOPO's SAXS benchmark it gives chains that are about 15% too compact.
  - `calvados2`: λ<sub>ij</sub> is the mean of the two residues' CALVADOS 2
    stickiness values (Tesei & Lindorff-Larsen, Open Res. Europe 2022). As with
    `hps_urry`, only λ is taken; everything else remains TOPO's, so this is not
    the published CALVADOS 2 force field. In TOPO's SAXS benchmark it is as
    accurate as `bt` overall.

  The well depths and ε are fixed by the model. The former `idr_scale` and
  `eps_ev_kj` keys were removed; a `domain.yaml` that still contains either one
  stops with an error.

  Disordered↔folded pairs take the same depth rule as disordered↔disordered
  pairs (the interaction depends on the two residue types, not on which region each
  one is in) so an IDR can transiently associate with the domain surface. What it
  never regains is a native (fold-encoding) contact. Note `bt` was calibrated
  on fully-disordered chains, so the cross-pair depth is an extrapolation.

> You choose the disordered residues. TOPO applies exactly the set you list.
> It does not detect disorder. Sources to inform the choice include
> [MobiDB](https://mobidb.org/) and the AlphaFold pLDDT < 70 proxy (read from
> the B-factor column). See the full write-up:
> [Disordered / IDR regions](../usage/disordered_regions.rst).

> Overlap is allowed: disorder wins. Here domain `A` and the IDR ranges touch
> at a few residues (18, 218–219, 279–281). The run prints an info line
> (`IDR overlap: residues [...] are in both a domain and 'disordered:'; treating as
> disordered.`) and those residues are treated as disordered. This is a feature:
> you can define a domain broadly and carve a disordered loop out of it.

## Run it

```bash
topo-mdrun -f md.ini            # == python -m topo.mdrun -f md.ini
```

Early in the build you will see the overlap info line and the contact count. With
the IDRs masked, `P28566` has 823 native contacts (the disordered residues
contribute none). Outputs land in `traj/` exactly as in Tutorial A.1.

> The disordered regions start off the model's energy minimum (their native
> contacts are gone), so they carry some force at step 0 and relax over the first
> steps. This is expected: discard the initial relaxation in analysis, as for any
> MD run. (`minimize = no`; see the note in `md.ini`.)

## What to look for

The folded core keeps its shape while the tail and loop swing freely. Aligning each
frame on the folded core and measuring the per-residue fluctuation (RMSF) over the
100-frame demo makes this quantitative:

| Region | mean RMSF |
|--------|-----------|
| Folded core (19–164) | ~0.9 Å |
| N-terminal IDR (1–18) | ~18 Å |
| Intracellular-loop IDR (218–281) | ~21 Å |

(Means of five runs; the loop varied from 20 to 24 Å between runs.)

![Overlay of 15 frames, and RMSF of each residue](img/ensemble_rmsf.png)

*One run. Left: 15 frames on top of each other, aligned on the core. Right: RMSF of each residue over the 100 frames; shading marks the residues listed under `disordered:`.*

i.e. the disordered regions are ~20–25× more mobile than the core: flexible,
but still attached and (at the default attraction) compact rather than fully
extended. Watch it in VMD:

```bash
vmd traj/traj.psf traj/traj.dcd
```

## Try next

- Compare the parameter sets. Set `model: calvados2` or `model: hps_urry` in `domain.yaml` and
  rerun into a different output directory. Compare the radius of gyration and the
  RMSF of each disordered region against the `bt` run. The difference shows how
  sensitive the result is to the choice of λ table. It does not tell you which run
  is closer to experiment for this protein: the benchmark covers fully disordered
  chains, not tails attached to a folded domain.
- A fully disordered protein. Drop `intra_domains` and list every residue under
  `disordered:` for a whole-IDP run (see the *fully-IDP* note in the
  [Disordered / IDR regions](../usage/disordered_regions.rst) page).
- Calibrate the core. The `nscale = 2.5044` here is a placeholder; use the
  optimizer ([Tutorial A.5](A5_opt_nscal.md)) to calibrate it with the
  `disordered:` section active, so the folded core is tuned under the real
  (IDR-reduced) energy.
- Longer sampling. The demo is short; a converged IDR ensemble needs far more
  steps (the validation run used `md_steps = 1_000_000`) and is best on a GPU
  (`device = GPU`).

> Full theory and the exact energy/well-position rules for each pair class
> (folded–folded, IDR–IDR, IDR–folded) are in
> [Disordered / IDR regions](../usage/disordered_regions.rst).
