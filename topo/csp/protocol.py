"""Continuous Synthesis Protocol (O'Brien), ported to topo (``topo.csp``).

This is the **full O'Brien continuous-synthesis protocol** -- the per-codon, 3-stage
elongation cycle of ``continuous_synthesis_v6.py`` -- expressed in topo style. It is
the kinetic upgrade of :mod:`topo.csp.core`: that driver grows the chain
one residue per step at a *fixed* ``n_steps`` (collapsing the elongation cycle into a
single MD segment); **this** driver times every residue from its codon and splits it
into three sub-stages, exactly as O'Brien do.

What is reused vs. new:

- **Reused wholesale** from :mod:`topo.csp.core`: the per-length MD
  machinery -- :func:`run_length` (build-once-subset contacts, coordinate seeding,
  rigid-ribosome scenery, tunnel wall, minimize/run/finalize),
  :func:`precompute_contacts`, and :class:`RunParams` for all the MD/ribosome
  knobs. Nothing about the force field or the OpenMM plumbing is re-implemented here.
- **New** (this module): the O'Brien *kinetics* (:mod:`topo.csp.kinetics`) and the
  outer loop that calls :func:`run_length` **three times per residue**, switching the
  C-terminus restraint target A->P to reproduce translocation.

The 3-stage mapping onto :func:`run_length` (``L`` = nascent length):

==========  =====================================  ==========================
stage       biology                                restraint target / seed
==========  =====================================  ==========================
1           peptidyl transfer / A-site delivery    A-anchor; new residue placed
2           translocation begins                   A-anchor; continue stage 1
3           translocation to P-site / wait         P-anchor; continue stage 2
==========  =====================================  ==========================

Stage 3's final structure seeds the next residue's stage 1. The cold-start segment
(``L == L0``) is laid down the tunnel from the P-anchor (no A-site delivery yet).
The C-terminus restraint follows one of two paths, selected by ``trna_tether`` (from
the INI): the **position restraint** to the A/P target *point* (default; the target
switches a->a->p over the three stages) or O'Brien's full **tRNA tether** (bond +
orienting angles + improper; ``trna_tether = yes``), whose A<->P switch is by tether
*site* (A-site stages 1-2, P-site stage 3). Either way the supplied ribosome is always
rigid scenery and the tunnel wall + excluded volume + electrostatics are on.

Drive it with an INI control file (see :func:`read_csp_config`)::

    topo-csp -f csp.ini
    python -m topo.csp -f csp.ini

**Units:** OpenMM defaults -- length nm, time ps, energy kJ/mol, temperature K,
force constants kJ/mol/nm^2. In-vivo dwell times in the kinetics are **seconds**.
"""
from __future__ import annotations

import argparse
import random
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional

import numpy as np
import openmm as mm

from topo.csp.core import (COLD_START_ANGLE_DEG, RunParams,
                                       precompute_contacts,
                                       run_length, optimal_ptc_targets,
                                       warn_old_force_constant)
from topo.csp.ribosome import (load_ribosome, anchor_coord)
from topo.utils.config import read_ini, strtobool
from topo.csp import kinetics
from topo.csp import resume as resume_mod
from topo.csp import synth_mrna



# --------------------------------------------------------------------------
# The continuous-synthesis loop
# --------------------------------------------------------------------------
def run_continuous_synthesis(full_pdb: str, ribosome_pdb: str, *,
                             L0: int = 1, L_max: Optional[int] = None,
                             out_root: str = "synth_out",
                             mrna: Optional[str] = None,
                             codon_time_table_path: Optional[str] = None,
                             domain_def: Optional[str] = None,
                             stride_output_file: Optional[str] = None,
                             params: Optional[RunParams] = None) -> None:
    """Run the full O'Brien continuous synthesis ``L = L0 .. L_max``.

    Parameters
    ----------
    full_pdb : str
        Full native PDB of the target protein (the nascent chain at full length).
    ribosome_pdb : str
        Truncated CG ribosome PDB -- source of the P-/A-anchors and the rigid
        (mass-0) scenery (always loaded; providing it is the signal to use it).
    L0 : int, optional
        First nascent length to synthesize (default ``1`` -- start from a single residue).
    L_max : int or None, optional
        Final nascent length (default ``None`` -> the full residue count of the protein).
    out_root : str
        Root output directory; each residue writes one ``L_<L>/`` folder (shared
        ``traj.psf`` / ``native_1_L.pdb``, per-stage ``traj_s{1,2,3}.dcd``, one
        ``traj_final.pdb`` and folded ``traj_runinfo.log``).
    mrna : str, optional
        mRNA sequence file (one codon per residue) -- the codon-resolved kinetics.
        Required for per-codon timing; not needed for uniform timing
        (``params.uniform_codon_time`` set).
    codon_time_table_path : str
        Per-codon mean-time table (required for per-codon timing; pick one under
        ``assets/csp/codon_dwell_times/``). There is no bundled default.
    domain_def : str
        Domain-definition file (``domain.yaml``) defining the protein's **native-contact
        nscales** -- per-domain and per-interface Gō well-depth scaling factors (the
        structure-based analog of O'Brien's ``nscal``). Required via the INI.
    stride_output_file : str, optional
        Precomputed STRIDE file for the contact build (skips re-running STRIDE).
    params : RunParams, optional
        Run parameters (defaults to the dataclass defaults).

    Returns
    -------
    None
        Side-effecting: writes per-residue trajectories under
        ``out_root/L_<L>/`` (per-stage ``traj_s{1,2,3}.dcd``), the immutable schedule + PTC-geometry table
        ``dwell_times.dat``, an append-only ``progress.log`` (resume status), and (if
        requested) an ``ejection/`` phase. If ``params.resume`` is
        ``auto``/``yes`` and an interrupted run is present under ``out_root``, continues
        from the last completed residue instead of restarting (see :mod:`topo.csp.resume`).

    Raises
    ------
    ValueError
        If the length schedule is invalid (``1 <= L0 <= L_max <= N_full`` fails), or
        if non-uniform kinetics are requested without ``mrna`` / ``codon_time_table_path``
        (propagated from :func:`topo.csp.kinetics.build_codon_time_lists`).
    """
    if params is None:
        params = RunParams()
    ep = params
    # Two C-terminus restraint paths (selected by ep.trna_tether, set from the INI):
    #  - position restraint (default): a moving harmonic spring to the A/P target POINT,
    #    switched a->a->p over the 3 stages;
    #  - O'Brien tRNA tether (trna_tether = yes): a bond + orienting angles + improper to
    #    the A-site tRNA beads (stages 1-2) then the P-site tRNA beads (stage 3), which
    #    reproduces O'Brien's orientation control. The A<->P switch is by tether site
    #    (tether_segid below), so the tether supports translocation too.
    if ep.trna_tether:
        print("C-terminus restraint: O'Brien tRNA tether (bond + 2 angles + improper; "
              "A-site stages 1-2, P-site stage 3).")
    else:
        print("C-terminus restraint: position restraint to the A/P target point "
              "(a->a->p migration).")

    out_path = Path(out_root)
    out_path.mkdir(parents=True, exist_ok=True)

    # --- rigid ribosome (always: the supplied file is rigid scenery) --------
    # Loaded once; identical at every length. A topo CG ribosome PDB (e.g. from
    # assets/csp/prepare_ribosome/); radii/charge from model_parameters.
    # Loaded before the anchors/targets because both are derived from its beads.
    ribo = load_ribosome(ribosome_pdb, model="topo")
    print(f"Rigid ribosome: {ribo.n} beads from {ribosome_pdb} "
          f"(mass-0 scenery; ribosome<->nascent forces on).")

    # --- anchors (fixed points from the truncated ribosome) -----------------
    # NOTE (tRNA presence/naming): the P-/A-anchors and optimal_ptc_targets (the PTC
    # optimization is always on) assume the ribosome carries tRNA beads under fixed
    # names (segids "PtR"/"AtR", resid 76, beads "R"/"P"/"BR2"). A ribosome PDB with no
    # tRNA, or with differently-named tRNA segments, makes anchor_coord raise a generic
    # "expected exactly one bead" error here. TODO: detect this up front and either raise
    # an actionable error naming the expected segids/resid/beads or make them configurable.
    # See review/TODO.md ("tRNA presence / naming").
    p_anchor = anchor_coord(ribo, "PtR", resid=76, bead="R")
    a_anchor = anchor_coord(ribo, "AtR", resid=76, bead="R")
    print(f"P-anchor (PtR 76 R): {p_anchor} nm")
    print(f"A-anchor (AtR 76 R): {a_anchor} nm")

    # The PTC-geometry restraint targets (a_target/p_target) and the tunnel-wall plane
    # are set below, in the fresh/resume branch: on a fresh start they are solved once
    # (optimal_ptc_targets, SLSQP) and written into the schedule-file header; on resume
    # they are re-read from that header so the restraint geometry is pinned identical to
    # the residues already on disk (see topo.csp.resume).

    # --- build-once-subset contacts on the full native structure ------------
    R_full, eps_full, rmin_2_full, idr_full = precompute_contacts(
        full_pdb, domain_def, stride_output_file)
    # Nascent side of the NC<->ribosome excluded volume: per-residue Karanicolas-Brooks
    # Rmin/2 (Option A, "kb", default) or the per-AA fallback in append_ribosome (Option B,
    # "per_aa" -> pass None). See RunParams.nascent_ev_radii.
    nascent_rmin_2_arg = rmin_2_full if ep.nascent_ev_radii == "kb" else None
    print(f"NC<->ribosome nascent excluded-volume radii: "
          f"{'per-residue Karanicolas-Brooks (Option A)' if ep.nascent_ev_radii == 'kb' else 'per-AA SA..SY (Option B)'}.")
    N_full = R_full.shape[0]
    if L_max is None:
        L_max = N_full
    if not (1 <= L0 <= L_max <= N_full):
        raise ValueError(f"require 1 <= L0 <= L_max <= N_full; got L0={L0}, "
                         f"L_max={L_max}, N_full={N_full}.")

    dwell_log = out_path / "dwell_times.dat"

    # --- decide fresh vs. resume --------------------------------------------
    # The schedule (per-residue step counts) and the PTC restraint geometry are the
    # immutable plan: drawn/solved once at a fresh start, persisted to dwell_times.dat,
    # then re-read verbatim on resume (no RNG, no SLSQP) so an interrupted run continues
    # with a kinetic schedule + restraint geometry identical to the uninterrupted run.
    # See topo.csp.resume.
    if ep.resume not in ("auto", "yes", "no"):
        raise ValueError(f"resume must be 'auto', 'yes' or 'no'; got {ep.resume!r}.")
    if ep.resume == "yes":
        if not resume_mod.progress_exists(out_path):
            raise SystemExit(
                f"[resume] resume = yes but no {resume_mod.PROGRESS_FILENAME} in "
                f"{out_path}/ (nothing to resume). Use resume = no to start fresh, or "
                f"point at the interrupted output directory.")
        do_resume = True
    elif ep.resume == "auto":
        do_resume = resume_mod.progress_exists(out_path) and dwell_log.is_file()
    else:   # "no"
        do_resume = False

    prog = None
    resume_L = L0
    prev_final: Optional[np.ndarray] = None
    if do_resume:
        # Re-read the immutable plan; recover progress; drop the <=1 in-flight unit.
        schedule, a_target, p_target, wall_x = resume_mod.read_schedule(dwell_log)
        resume_mod.schedule_covers(schedule, L0, L_max)
        prog = resume_mod.read_progress(out_path)
        resume_mod.verify_completed_units(out_path, prog, L0)
        dropped = resume_mod.drop_running_units(out_path, prog)
        resume_L = max(prog.last_done_residue + 1, L0)
        if prog.last_done_residue >= L0:
            prev_final = resume_mod.load_final_pdb(
                resume_mod.residue_final_path(out_path, prog.last_done_residue))
        print(f"[resume] {prog.last_done_residue} length(s) complete on disk"
              + (f"; dropped in-flight {dropped}" if dropped else "")
              + f"; continuing from L={resume_L}.")
    else:
        # Fresh start: solve the PTC geometry once, draw the full schedule from the
        # seeded RNG, then persist both (schedule rows + PTC header) and open progress.
        # Need intrinsic[L_max] valid -> at least L_max + 1 codons.
        a_target, p_target = optimal_ptc_targets(ribo)
        wall_x = float(min(a_target[0], p_target[0])) if ep.tunnel_wall else None
        intrinsic, real, codons = kinetics.build_codon_time_lists(
            L_max + 1, uniform_codon_time=params.uniform_codon_time,
            mrna_path=mrna, codon_time_table_path=codon_time_table_path,
            ribosome_traffic=params.ribosome_traffic,
            initiation_rate=params.initiation_rate)
        rng = random.Random(params.random_seed)
        schedule = []
        for L in range(L0, L_max + 1):
            (s1, s2, s3), (t1, t2, t3) = kinetics.stage_steps(
                L, intrinsic, real, time_stage_1=params.time_stage_1,
                time_stage_2=params.time_stage_2, scale_factor=params.scale_factor,
                dt_ps=ep.dt_ps, rng=rng,
                max_steps_per_stage=params.max_steps_per_stage,
                min_steps_per_stage=params.min_steps_per_stage)
            codon = codons[L - 1] if codons is not None else "uniform"
            schedule.append(resume_mod.SchedRow(
                L=L, codon=codon, t_total=intrinsic[L],
                times=(t1, t2, t3), steps=(s1, s2, s3)))
        resume_mod.write_schedule(dwell_log, schedule, params, a_target, p_target, wall_x)
        resume_mod.write_progress_header(out_path)

    seed_point = a_target

    # --- PTC restraint targets + tunnel wall (from whichever branch above) --
    print(f"Optimal PTC restraint targets "
          f"(|A-P| = {np.linalg.norm(a_target - p_target):.4f} nm; fixed points, not bonds):")
    print(f"  A-site target (new AA seed + stage-1/2 restraint): {a_target} nm")
    print(f"  P-site target (prev AA / stage-3 restraint)      : {p_target} nm")
    if ep.tunnel_wall:
        ep.tunnel_wall_x0_nm = wall_x
        print(f"Tunnel wall plane: x >= {ep.tunnel_wall_x0_nm:.4f} nm "
              f"(auto: lower C-terminus hold plane).")

    # --- cold start: a late start is seeded from an equilibrated template -----
    # The straight layout of cold_start_positions does not fit a real tunnel, so it is
    # reached only at L0 = 1, where the one residue sits at the P-site. See topo.csp.coldstart.
    cold_start_coords = None
    if L0 > 1:
        # Imported here, not at module scope: topo.csp's __init__ imports this module,
        # so a top-level import would pull the template builder into every `import topo.csp`
        # and make `python -m topo.csp.coldstart` warn that it was already in sys.modules.
        from topo.csp import coldstart
        tmpl = coldstart.template_path(ribosome_pdb, ep.cold_start_pdb)
        if not tmpl.is_file():
            raise SystemExit(
                f"[cold start] L0 = {L0} needs an equilibrated template, and none is at "
                f"{tmpl}. Point cold_start_pdb at one, or build it from a run that grew from "
                f"L0 = 1 with this ribosome:\n"
                f"    python -m topo.csp.coldstart -o <synth_out> -L <length> "
                f"--ribosome {ribosome_pdb}")
        # Strict for the template found beside the ribosome; advisory for one the ini
        # names, which says deliberately that another template is wanted.
        tmpl_xyz = coldstart.read_template(tmpl, ribosome_pdb,
                                           strict=ep.cold_start_pdb is None)
        cold_start_coords = coldstart.seed_positions(tmpl_xyz, L0, p_target)
        gap = coldstart.validate(cold_start_coords, coldstart.read_beads(ribosome_pdb),
                                 what=f"cold start at L0 = {L0}")
        extended = L0 - len(tmpl_xyz)
        print(f"Cold start: {min(L0, len(tmpl_xyz))} residues from {tmpl.name}"
              + (f", {extended} extended past the exit as a "
                 f"{COLD_START_ANGLE_DEG:.0f} degree zig-zag" if extended > 0 else "")
              + f"; closest approach to the ribosome {gap:.3f} nm.")

    print()
    print("=" * 66)
    print("[ O'Brien continuous synthesis -- kinetic schedule ]")
    print("=" * 66)
    print(f"  timing mode: {'uniform' if params.uniform_codon_time is not None else 'per-codon (mRNA)'}; "
          f"scale_factor={params.scale_factor:g}; dt={ep.dt_ps} ps")
    print(f"  stage means (s): peptidyl-transfer={params.time_stage_1:g}, "
          f"translocation={params.time_stage_2:g}, tRNA-binding=remainder")
    if params.max_steps_per_stage is not None:
        print(f"  TEST CLAMP: <= {params.max_steps_per_stage} steps/stage "
              f"(~{3 * params.max_steps_per_stage} steps/residue). Remove for production.")

    # --- up-front cost report: exact step total, nominal wall-time ----------
    total_steps = (sum(sum(r.steps) for r in schedule)
                   + max(params.stall_steps, 0) + max(params.ejection_steps, 0))
    print(f"[schedule] {L_max - L0 + 1} residues, {total_steps:,} planned MD steps"
          f"{resume_mod.est_walltime(total_steps, params)}")
    print(f"Per-residue dwell-time table: {dwell_log}")
    print(f"Synthesizing {full_pdb}: L = {L0} .. {L_max} (N_full = {N_full}).")

    # --- main loop: one residue = three sub-stages --------------------------
    for L in range(resume_L, L_max + 1):
        (s1, s2, s3) = schedule[L - L0].steps
        codon = schedule[L - L0].codon
        # One concise, column-aligned line per residue; each stage adds its own
        # aligned summary line via run_length. TOPO_CSP_VERBOSE=1 restores the
        # full per-stage banners.
        print(f"L={L:>3d}  {codon:>5s}  dwell {schedule[L - L0].t_total:>9.4g} s  "
              f"steps {s1:>4d}/{s2:>4d}/{s3:>4d}")

        # Mark the residue in flight (crash-safe: the DONE below is the commit point).
        resume_mod.append_progress(out_path, f"L_{L:03d}", "RUNNING")

        ldir = f"L_{L:03d}"
        # Per-stage tRNA-tether site (used only when ep.trna_tether): the new residue is
        # held at the A-site in stages 1-2 and translocated to the P-site in stage 3. At
        # cold start (no previous residue) the first residue is held at the P-site. In
        # stage 1 the previous residue (L-1) is additionally tethered to the P-site
        # (feature 3) so both ends of the new peptide bond sit at the equilibrium PTC.
        cold = prev_final is None
        stage1_segid = "PtR" if cold else "AtR"
        stage1_prev_segid = None if cold else "PtR"

        # Stage 1: deliver the new residue at the A-site (cold-start lays the
        # initial segment from the P-anchor instead) and restrain there.
        stage1_anchor = p_target if cold else a_target
        # Consolidated layout (§3.5): all three stages share one L_<L>/ directory --
        # shared traj.psf + native_1_L.pdb (functions of L only), per-stage
        # traj_s{1,2,3}.dcd, one folded traj_runinfo.log, and a single traj_final.pdb
        # (stage 3 only; stages 1/2 hand their final off in memory via f1/f2).
        f1 = run_length(L, full_pdb=full_pdb, R_full=R_full, eps_full=eps_full,
                        p_anchor=stage1_anchor, a_anchor=a_anchor,
                        prev_final=prev_final, out_root=out_path, params=ep,
                        ribo=ribo, restrain=True, cold_start_coords=cold_start_coords,
                        out_subdir=ldir, outname="traj_s1", persist_final=False,
                        n_steps_override=s1,
                        seed_point=seed_point, tether_segid=stage1_segid,
                        tether_prev_segid=stage1_prev_segid, nascent_rmin_2=nascent_rmin_2_arg,
                        idr_full=idr_full,
                        label="stage 1 peptidyl-transfer")

        # Stage 2: continue from stage 1, still held at the A-site.
        f2 = run_length(L, full_pdb=full_pdb, R_full=R_full, eps_full=eps_full,
                        p_anchor=stage1_anchor, a_anchor=a_anchor,
                        prev_final=None, seed_override=f1, out_root=out_path,
                        params=ep, ribo=ribo, restrain=True,
                        out_subdir=ldir, outname="traj_s2", persist_final=False,
                        n_steps_override=s2,
                        tether_segid=stage1_segid, nascent_rmin_2=nascent_rmin_2_arg,
                        idr_full=idr_full,
                        # Stage 2 continues from stage 1's relaxed final at the SAME (A-site)
                        # restraint target, so the seeded structure is already minimized ->
                        # skip the redundant minimization (low-risk speedup).
                        minimize_override=False,
                        label="stage 2 translocation")

        # Stage 3: translocate A->P (restrain the C-terminus to the P-anchor). Its final
        # is the one persisted traj_final.pdb -- the seed for L+1 and the resume target.
        f3 = run_length(L, full_pdb=full_pdb, R_full=R_full, eps_full=eps_full,
                        p_anchor=p_target, a_anchor=a_anchor,
                        prev_final=None, seed_override=f2, out_root=out_path,
                        params=ep, ribo=ribo, restrain=True,
                        out_subdir=ldir, outname="traj_s3", persist_final=True,
                        n_steps_override=s3,
                        tether_segid="PtR", nascent_rmin_2=nascent_rmin_2_arg,
                        idr_full=idr_full,
                        label="stage 3 tRNA-binding")
        prev_final = f3
        # The DONE line is the commit point: all three stages of L are on disk.
        resume_mod.append_progress(out_path, f"L_{L:03d}", "DONE")

    print()
    print(f"Done. Synthesized {L0} -> {L_max}. Per-residue outputs under {out_path}/L_<L>/")
    print(f"Per-residue dwell-time table: {dwell_log}")

    # --- post-synthesis: stall (held at the PTC, restraint ON) --------------
    # Ribosome stalling: keep the finished chain at the P-site with the C-terminus
    # restraint / tRNA tether still ON (whatever mode the run uses), before ejection
    # releases it. Its own progress unit (skipped on resume if already done); its
    # final structure seeds the ejection phase.
    if params.stall_steps > 0:
        if do_resume and prog.is_done("stall"):
            prev_final = resume_mod.load_final_pdb(
                resume_mod.phase_final_path(out_path, "stall"))
            print("[resume] stall already complete; skipping.")
        else:
            print()
            print(f"=== Stall (L = {L_max}, {params.stall_steps} steps, "
                  f"held at PTC / restraint ON) -> {out_path / 'stall'}/ ===")
            resume_mod.append_progress(out_path, "stall", "RUNNING")
            prev_final = run_length(
                L_max, full_pdb=full_pdb, R_full=R_full, eps_full=eps_full,
                p_anchor=p_target, a_anchor=a_anchor, prev_final=None,
                seed_override=prev_final, out_root=out_path, params=ep, ribo=ribo,
                restrain=True, out_subdir="stall", tether_segid="PtR",
                n_steps_override=params.stall_steps, nascent_rmin_2=nascent_rmin_2_arg,
                idr_full=idr_full,
                label="stalling")
            resume_mod.append_progress(out_path, "stall", "DONE")

    # --- post-synthesis: ejection (free run) --------------------------------
    # The ejection phase is its own progress unit; on resume a completed phase is
    # skipped (see topo.csp.resume).
    if params.ejection_steps > 0:
        # ejection_steps is the CUMULATIVE free-run length. Continuing a prior ejection from
        # its checkpoint is now an explicit opt-in (`restart = yes`), not implied by simply
        # raising ejection_steps:
        #   - restart=yes + a prior checkpoint on a resumed run -> continue from the
        #     checkpoint (positions + velocities + step count) and append only the steps
        #     needed to reach the cumulative ejection_steps target. If the checkpoint
        #     already reached it, setup_simulation finds 0 remaining steps and run_length
        #     reports "already met" and steps nothing.
        #   - restart=no (default), or no checkpoint yet -> a fresh full run from step 0 to
        #     ejection_steps (any prior ejection output is overwritten).
        # `do_resume` is kept in the gate so a stale checkpoint from a since-overwritten
        # synthesis can never be continued after a fresh start. Inspect ejection/traj_final.pdb
        # yourself and raise ejection_steps (with restart=yes) until the chain has left the ribosome.
        if do_resume and prog.is_done("ejection") and not params.ejection_restart:
            # Plain resume of an already-complete ejection: skip it (like the stall phase).
            # `restart = yes` is the escape hatch to continue/extend a completed ejection.
            prev_final = resume_mod.load_final_pdb(
                resume_mod.phase_final_path(out_path, "ejection"))
            print()
            print("[resume] ejection already complete; skipping "
                  "(set restart = yes to continue/extend it).")
        else:
            restart = (params.ejection_restart and do_resume
                       and resume_mod.phase_checkpoint_path(out_path, "ejection").is_file())
            print()
            if restart:
                print(f"=== Ejection (L = {L_max}, restraint OFF; restart from checkpoint toward "
                      f"cumulative {params.ejection_steps} steps) -> {out_path / 'ejection'}/ ===")
            else:
                print(f"=== Ejection (L = {L_max}, {params.ejection_steps} steps, "
                      f"restraint OFF) -> {out_path / 'ejection'}/ ===")
            resume_mod.append_progress(out_path, "ejection", "RUNNING")
            prev_final = run_length(
                L_max, full_pdb=full_pdb, R_full=R_full, eps_full=eps_full,
                p_anchor=p_target, a_anchor=a_anchor, prev_final=None,
                seed_override=prev_final, out_root=out_path, params=ep, ribo=ribo,
                restrain=False, out_subdir="ejection",
                n_steps_override=params.ejection_steps, nascent_rmin_2=nascent_rmin_2_arg,
                idr_full=idr_full,
                checkpoint=True, restart=restart, append=restart,
                label="ejection")
            resume_mod.append_progress(out_path, "ejection", "DONE")


# --------------------------------------------------------------------------
# INI control file
# --------------------------------------------------------------------------
@dataclass
class CSPConfig:
    """Parsed contents of a CSP control file (``csp.ini``).

    Bundles the run inputs (structures, the ``L0..L_max`` schedule, output directory,
    one-time-precompute options) with the kinetic + MD :class:`RunParams`. Produced
    by :func:`read_csp_config` and consumed by :func:`csp` / passed straight to
    :func:`run_continuous_synthesis`.

    Attributes
    ----------
    pdb_file : str
        Full native PDB of the target protein (the nascent chain at full length).
    ribosome : str
        Truncated CG ribosome PDB (P-/A-anchors; always rigid scenery).
    L0 : int
        Starting nascent-chain length (default ``1``).
    L_max : int or None
        Final length (``None`` -> the full residue count).
    outdir : str
        Root output directory (default ``"synth_out"``).
    mrna, codon_time_table_path : str or None
        mRNA sequence file and per-codon time table (required for per-codon timing,
        i.e. unless ``params.uniform_codon_time`` is set).
    domain_def : str
        Domain-definition file (contact-nscale scaling); required via the INI.
    stride_output_file : str or None
        Precomputed STRIDE file for the one-time contact build (optional).
    params : RunParams
        The kinetic + MD/ribosome run parameters.
    config_file : str or None
        Path of the INI file this config was parsed from (provenance).
    """
    pdb_file: str
    ribosome: str
    L0: int = 1
    L_max: Optional[int] = None
    outdir: str = "synth_out"
    mrna: Optional[str] = None
    codon_time_table_path: Optional[str] = None
    domain_def: Optional[str] = None
    stride_output_file: Optional[str] = None
    params: RunParams = field(default_factory=RunParams)
    config_file: Optional[str] = None


def read_csp_config(config_file: str, verbose: bool = True) -> CSPConfig:
    """Parse a CSP control file (INI) into a :class:`CSPConfig`.

    The structure / MD / ribosome keys configure the shared
    :class:`topo.csp.core.RunParams` machinery; the O'Brien **kinetic keys**
    are added on top. Required: ``pdb_file``, ``ribosome``, ``domain_def`` (the protein's
    domain/contact-nscale definition). ``L0`` (default ``1``) and ``L_max`` (default =
    full residue count) are optional. Per-codon timing additionally requires ``mrna``
    (``codon_times`` is optional).

    Kinetic keys
    ------------
    - ``mrna`` -- mRNA sequence file (raw nucleotides, wrapped ok); one codon per
      residue + 1 stop. Required for per-codon timing (it is protein-specific). May also
      be the keyword ``fastest`` / ``slowest`` / ``median`` to auto-build a
      synonymous-codon mRNA (each residue's fastest/slowest/median-dwell-time codon per
      the ``codon_times`` table, written next to the PDB); a real filename must not be
      ``fastest``/``slowest``/``median``.
    - ``codon_times`` -- the codon-timing key. Either a **path** to a per-codon
      mean-time table (``CODON  seconds``; per-codon timing) **or** a **positive number
      of seconds** (uniform codon time for every codon, no ``mrna`` needed). Required for
      per-codon timing -- there is no bundled default (pick a table under
      ``assets/csp/codon_dwell_times/``). A table filename must not be a bare number. See
      :func:`topo.csp.kinetics.parse_codon_times`.
    - ``scale_factor`` -- in-vivo seconds -> in-silico ns compressor.
    - ``time_stage_1`` / ``time_stage_2`` -- mean peptidyl-transfer / translocation
      dwell (s); stage 3 = codon total minus these.
    - ``random_seed`` -- seed for the FPT sampler (reproducible schedules).
    - ``max_steps_per_stage`` -- cap each stage's step count (the tutorial uses a
      small value for a ~2000-steps/residue test; blank = uncapped production).
    - ``min_steps_per_stage`` -- floor each stage's step count (default 1).
    - ``stall_steps`` -- post-synthesis hold at the PTC with the C-terminus restraint /
      tRNA tether still ON (ribosome stalling), before ejection (0 = skip).
    - ``ejection_steps`` -- post-synthesis free run; restraint released (0 = skip).
    - ``resume`` -- resume policy: ``auto`` (default; resume iff an interrupted run is
      present under ``outdir``), ``yes`` (require a resumable run, else error) or ``no``
      (always start fresh). See :mod:`topo.csp.resume`.
    - ``restart`` -- ``yes`` / ``no`` (default ``no``): whether to *continue* the ejection
      free run from its checkpoint. ``yes`` + a larger ``ejection_steps`` on a resumed run
      extends the ejection from where it stopped (appending only the extra steps); if the
      checkpoint already reached ``ejection_steps`` it reports "already met" and runs
      nothing. ``no`` re-runs the whole ejection fresh (0 -> ``ejection_steps``).

    MD / ribosome keys: ``dt``, ``ref_t``, ``tau_t``, ``nstout``, ``device``, ``ppn``,
    ``constraints`` (default ``None``, flexible bonds), ``restraint_k``, ``minimize``,
    ``tunnel_wall``. (The supplied ribosome is always rigid scenery -- there is no
    ``rigid_ribosome`` key -- and output is always nascent-only, so there is no
    ``nascent_only_output`` key either. The wall plane ``tunnel_wall_x0`` and stiffness
    ``tunnel_wall_k`` are **not** keys -- the plane is auto-derived from the ribosome
    structure at run time and the stiffness is a fixed model constant.)

    Parameters
    ----------
    config_file : str
        Path to the INI control file: a flat ``key = value`` list.
    verbose : bool, optional
        If True (default), echo the parsed configuration to stdout.

    Returns
    -------
    CSPConfig
        The parsed configuration (inputs, schedule and a populated
        :class:`RunParams`), ready to pass to :func:`run_continuous_synthesis`.

    Raises
    ------
    FileNotFoundError
        If ``config_file`` cannot be read.
    ValueError
        If the file holds no settings, a required key (``pdb_file``,
        ``ribosome``, ``domain_def``) is absent/blank, or per-codon timing is requested
        without ``mrna``.
    """
    def log(msg: str) -> None:
        """Print a status message, but only when ``verbose`` is set.

        Parameters
        ----------
        msg : str
            The message to print to stdout.
        """
        if verbose:
            print(msg)

    try:
        cp = read_ini(config_file)
    except FileNotFoundError:
        raise FileNotFoundError(f"could not read CSP config file: {config_file!r}") from None
    if not cp["OPTIONS"]:
        raise ValueError(f"{config_file}: no settings found (no key = value lines).")
    o = cp["OPTIONS"]

    def opt(key: str) -> Optional[str]:
        """Return an optional setting, or ``None`` if absent/blank.

        Parameters
        ----------
        key : str
            The option name to look up in the ``[OPTIONS]`` section.

        Returns
        -------
        str or None
            The stripped value, or ``None`` if the key is missing or its value
            is the empty string.
        """
        v = o.get(key, None)
        if v is None:
            return None
        v = v.strip()
        return v if v != "" else None

    def req(key: str) -> str:
        """Return a required setting, raising if it is missing.

        Parameters
        ----------
        key : str
            The option name to look up in the ``[OPTIONS]`` section.

        Returns
        -------
        str
            The non-blank option value.

        Raises
        ------
        ValueError
            If the option is missing or blank.
        """
        v = opt(key)
        if v is None:
            raise ValueError(f"{config_file}: required option '{key}' is missing or blank.")
        return v

    def as_int(s: str) -> int:
        """Parse an integer string, tolerating ``_`` digit-group separators.

        Parameters
        ----------
        s : str
            The integer literal, optionally containing underscores (e.g.
            ``"200_000"``).

        Returns
        -------
        int
            The parsed integer value.
        """
        return int(str(s).replace("_", ""))

    log(f"Reading CSP parameters from {config_file} ...")

    pdb_file = req("pdb_file")
    ribosome = req("ribosome")
    L0 = int(opt("L0")) if opt("L0") is not None else 1   # optional; default = 1
    L_max = opt("L_max")
    L_max = int(L_max) if L_max is not None else None      # optional; default = full length
    outdir = opt("outdir") or "synth_out"
    mrna = opt("mrna")
    # codon_times: a table path (per-codon timing) OR a positive number of seconds
    # (uniform codon time). Resolved here; applied to `p` in the kinetics section below.
    _uniform_codon_time, codon_time_table_path = kinetics.parse_codon_times(opt("codon_times"))
    # mrna = "fastest"/"slowest"/"median": one-shot prep -- write the synonymous-codon
    # mRNA next to the PDB and hand that file to the normal per-codon path. Reserved
    # keywords, so a real mRNA filename must not be "fastest"/"slowest"/"median".
    if mrna is not None and mrna.strip().lower() in synth_mrna.SYNTHETIC_MRNA_MODES:
        _mode = mrna.strip().lower()
        if _uniform_codon_time is not None:
            raise ValueError(
                f"{config_file}: mrna={_mode} is incompatible with a uniform "
                f"'codon_times' (a number, {_uniform_codon_time:g} s): {_mode} "
                f"picks a per-amino-acid synonymous codon, which needs a codon-time "
                f"*table* (e.g. one under assets/csp/codon_dwell_times/), not a single "
                f"uniform time.")
        if codon_time_table_path is None:
            raise ValueError(
                f"{config_file}: mrna={_mode} needs a 'codon_times' table path -- it "
                f"defines which synonymous codon is {_mode}.")
        mrna = synth_mrna.write_synthetic_mrna(pdb_file, codon_time_table_path, _mode)
        log(f"  mrna={_mode}: wrote synonymous-codon mRNA -> {mrna}")
    domain_def = req("domain_def")   # required: defines the protein's contact nscales
    stride_output_file = opt("stride_output_file")

    # --- MD / ribosome knobs (reused RunParams) ----------------------
    p = RunParams()
    if opt("dt") is not None:
        p.dt_ps = float(opt("dt"))
    if opt("ref_t") is not None:
        p.ref_t = float(opt("ref_t"))
    if opt("tau_t") is not None:
        p.tau_t = float(opt("tau_t"))
    if opt("nstout") is not None:
        p.nstout = int(opt("nstout"))
    if opt("device") is not None:
        p.device = opt("device")
    if opt("ppn") is not None:
        p.ppn = int(opt("ppn"))
    cons = opt("constraints")
    if cons is not None:   # absent -> keep the RunParams default (None, flexible)
        p.constraints = None if cons.lower() == "none" else cons
    if opt("restraint_k") is not None:
        p.restraint_k = float(opt("restraint_k"))
        warn_old_force_constant("restraint_k", p.restraint_k, 83680.0)
    # Nascent excluded-volume radii for the NC<->ribosome force: "kb" (per-residue
    # Karanicolas-Brooks, Option A, DEFAULT) or "per_aa" (per-AA SA..SY, Option B).
    if opt("nascent_ev_radii") is not None:
        mode = opt("nascent_ev_radii").strip().lower()
        if mode not in ("kb", "per_aa"):
            raise ValueError(f"{config_file}: nascent_ev_radii must be 'kb' or 'per_aa', "
                             f"got {mode!r}.")
        p.nascent_ev_radii = mode
    # C-terminus restraint mode. Default OFF = the validated position-restraint path.
    # `trna_tether = yes` switches to O'Brien's full tRNA tether (bond + 2 angles +
    # improper, A-site stages 1-2 / P-site stage 3).
    p.trna_tether = (bool(strtobool(opt("trna_tether")))
                      if opt("trna_tether") is not None else False)
    if opt("minimize") is not None:
        p.minimize = bool(strtobool(opt("minimize")))
    # rigid_ribosome is intentionally NOT read: a ribosome PDB is required, and supplying
    # it *is* the signal to treat it as rigid scenery -- there is no separate flag.
    if opt("tunnel_wall") is not None:
        p.tunnel_wall = bool(strtobool(opt("tunnel_wall")))
    # Flexible ribosomal-protein loop: `ribo_free_mask = SEG : lo - hi` frees that
    # residue range (inclusive) of one ribosomal protein as a topo-style Go loop
    # (E. coli SEG=L24, eukaryotes SEG=L26). Requires `ribo_free_pdb` = an all-atom
    # PDB of that chain (native-contact source; carve with
    # assets/csp/prepare_ribosome/helpers/carve_flexible_protein.py). Absent -> whole
    # ribosome frozen (default).
    free_mask = opt("ribo_free_mask")
    if free_mask is not None:
        try:
            seg_part, res_part = free_mask.split(":")
            lo_s, hi_s = res_part.split("-")
            seg, lo, hi = seg_part.strip(), int(lo_s), int(hi_s)
        except ValueError:
            raise ValueError(
                f"{config_file}: ribo_free_mask must look like 'L24 : 42 - 59' "
                f"(SEG : lo - hi), got {free_mask!r}.")
        if lo > hi:
            raise ValueError(f"{config_file}: ribo_free_mask {free_mask!r} has lo > hi.")
        free_pdb = opt("ribo_free_pdb")
        if free_pdb is None or not Path(free_pdb).is_file():
            raise ValueError(
                f"{config_file}: ribo_free_mask is set ({free_mask!r}) but ribo_free_pdb "
                f"{'is missing' if free_pdb is None else f'does not exist: {free_pdb!r}'}. "
                f"Provide an all-atom PDB of the flexible protein chain (carve it with "
                f"assets/csp/prepare_ribosome/helpers/carve_flexible_protein.py).")
        p.ribo_free_seg, p.ribo_free_lo, p.ribo_free_hi = seg, lo, hi
        p.ribo_free_pdb = free_pdb
        log(f"  flexible ribosome loop: {seg}:{lo}-{hi} (native contacts from {free_pdb})")
    # Neither tunnel_wall_x0 nor tunnel_wall_k is read from the INI: the wall plane is
    # auto-derived from the ribosome structure (see run_continuous_synthesis), and the
    # stiffness is a fixed model constant (O'Brien's 20 kcal/mol/A^2 of K x^2; k = 2 K = 16736 kJ/mol/nm^2,
    # RunParams.tunnel_wall_k). Only the `tunnel_wall` on/off toggle is exposed.
    # nascent_only_output is not a key: with a ribosome present (always, for CSP) the
    # output is always nascent-only -- it is the default CSP behavior, not a toggle.

    # --- O'Brien kinetic knobs ---------------------------------------------
    if opt("scale_factor") is not None:
        p.scale_factor = float(opt("scale_factor"))
    if opt("time_stage_1") is not None:
        p.time_stage_1 = float(opt("time_stage_1"))
    if opt("time_stage_2") is not None:
        p.time_stage_2 = float(opt("time_stage_2"))
    p.uniform_codon_time = _uniform_codon_time
    # Retired keys -> point users at the single codon_times key.
    for _legacy in ("trans_times", "uniform_ta", "uniform_mfpt"):
        if opt(_legacy) is not None:
            raise ValueError(
                f"{config_file}: '{_legacy}' has been replaced by the single "
                f"'codon_times' key -- set it to a codon-time table path (per-codon "
                f"timing) or to a positive number of seconds (uniform codon time).")
    if opt("ribosome_traffic") is not None:
        p.ribosome_traffic = bool(strtobool(opt("ribosome_traffic")))
    if opt("initiation_rate") is not None:
        p.initiation_rate = float(opt("initiation_rate"))
    if opt("random_seed") is not None:
        p.random_seed = as_int(opt("random_seed"))
    if opt("max_steps_per_stage") is not None:
        p.max_steps_per_stage = as_int(opt("max_steps_per_stage"))
    if opt("min_steps_per_stage") is not None:
        p.min_steps_per_stage = as_int(opt("min_steps_per_stage"))
    if opt("stall_steps") is not None:
        p.stall_steps = as_int(opt("stall_steps"))
    if opt("ejection_steps") is not None:
        p.ejection_steps = as_int(opt("ejection_steps"))
    # Resume policy: auto (default; resume iff an interrupted run is present), yes
    # (require a resumable run), no (always fresh). See topo.csp.resume.
    if opt("resume") is not None:
        r = opt("resume").strip().lower()
        if r not in ("auto", "yes", "no"):
            raise ValueError(f"{config_file}: resume must be 'auto', 'yes' or 'no', "
                             f"got {opt('resume')!r}.")
        p.resume = r
    # Ejection restart policy: yes -> continue the ejection free run from its checkpoint
    # (extend it); no (default) -> re-run the ejection fresh. See RunParams.ejection_restart.
    if opt("restart") is not None:
        p.ejection_restart = bool(strtobool(opt("restart")))

    if opt("cold_start_pdb") is not None:
        p.cold_start_pdb = opt("cold_start_pdb")

    # Validation: per-codon timing needs both the (protein-specific) mRNA and an explicit
    # codon-time table -- there is no bundled default (pick one under
    # assets/csp/codon_dwell_times/).
    if p.uniform_codon_time is None and (mrna is None or codon_time_table_path is None):
        raise ValueError(f"{config_file}: per-codon timing needs both an 'mrna' file and "
                         f"a 'codon_times' table path (e.g. one under "
                         f"assets/csp/codon_dwell_times/), or set 'codon_times' to a "
                         f"positive number of seconds for a uniform codon time.")

    log(f"  inputs: pdb_file={pdb_file}, ribosome={ribosome}")
    log(f"  schedule: L0={L0}, L_max={L_max if L_max is not None else 'full'}")
    if p.uniform_codon_time is not None:
        log(f"  timing: uniform (codon_time={p.uniform_codon_time:g} s)")
    else:
        log(f"  timing: per-codon (mrna={mrna}, codon_times={codon_time_table_path})")
    log(f"          scale_factor={p.scale_factor:g}, time_stage_1={p.time_stage_1:g} s, "
        f"time_stage_2={p.time_stage_2:g} s")
    if p.ribosome_traffic:   # hidden/deferred feature; only mention it when enabled
        log(f"          ribosome_traffic=on (initiation_rate={p.initiation_rate:g}/s)")
    if p.max_steps_per_stage is not None:
        log(f"          TEST CLAMP max_steps_per_stage={p.max_steps_per_stage} "
            f"(~{3 * p.max_steps_per_stage} steps/residue)")
    log(f"  ribosome: rigid scenery (always, from the supplied PDB)"
        f"; tunnel wall: {'on (plane auto-derived from structure)' if p.tunnel_wall else 'off'}")
    log(f"  integrator: dt={p.dt_ps} ps, ref_t={p.ref_t} K, tau_t={p.tau_t} /ps, nstout={p.nstout}")
    if p.stall_steps:
        log(f"  post-synthesis: stall={p.stall_steps} steps (held at PTC, restraint ON)")
    if p.ejection_steps:
        log(f"  post-synthesis: ejection={p.ejection_steps} steps"
            f"{' (restart: continue from checkpoint)' if p.ejection_restart else ' (fresh run)'}")
    log(f"  hardware/output: device={p.device}, ppn={p.ppn}, outdir={outdir}")

    return CSPConfig(pdb_file=pdb_file, ribosome=ribosome, L0=L0, L_max=L_max,
                     outdir=outdir, mrna=mrna, codon_time_table_path=codon_time_table_path,
                     domain_def=domain_def, stride_output_file=stride_output_file,
                     params=p, config_file=config_file)


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def csp(argv: Optional[List[str]] = None) -> None:
    """Console entry point: ``topo-csp -f csp.ini``.

    The O'Brien continuous synthesis protocol (per-codon, 3-stage elongation),
    driven by an INI control file (see :func:`read_csp_config`). ``-o`` / ``--device``
    override the output directory / compute device for sweeps.

    Parameters
    ----------
    argv : list of str or None, optional
        Command-line arguments to parse (default ``None`` -> use ``sys.argv``). A
        bare invocation (no args) prints help and exits.

    Returns
    -------
    None
        Runs the synthesis for its side effects (see
        :func:`run_continuous_synthesis`).
    """
    # MDAnalysis emits cosmetic UserWarnings ("Unit cell dimensions not found",
    # "Found no information for attr: 'formalcharges'") every time topo slices and
    # writes a CA-only PDB -- once per synthesis stage, so they flood the console.
    # Silence all MDAnalysis warnings for the CLI run (a process-local filter that
    # only takes effect when someone actually invokes topo-csp).
    import warnings
    warnings.filterwarnings("ignore", category=Warning, module=r"MDAnalysis")

    parser = argparse.ArgumentParser(
        prog="topo-csp",
        description="O'Brien Continuous Synthesis Protocol (per-codon, 3-stage "
                    "elongation) in topo style. Times every residue from its codon, "
                    "splits it into peptidyl-transfer / translocation / tRNA-binding "
                    "sub-stages, and grows the nascent chain N->C on the ribosome. "
                    "Controlled by an INI file: topo-csp -f csp.ini",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("-input", "-f", dest="config", type=str,
                        help="CSP control file (INI).")
    parser.add_argument("-o", "--outdir", default=None,
                        help="override the output directory from the config file.")
    parser.add_argument("--device", default=None, choices=["CPU", "GPU"],
                        help="override the compute device from the config file.")
    parser.add_argument("--no-resume", "--fresh", dest="no_resume", action="store_true",
                        help="ignore any interrupted run and start fresh "
                             "(overrides resume in the config file).")

    if argv is None and len(sys.argv) == 1:
        parser.print_help()
        sys.exit(0)
    args = parser.parse_args(argv)
    if not args.config:
        parser.error("a CSP control file is required: -f csp.ini")

    print(f"OpenMM version: {mm.__version__}")

    cfg = read_csp_config(args.config)
    if args.outdir:
        cfg.outdir = args.outdir
    if args.device:
        cfg.params.device = args.device
    if args.no_resume:
        cfg.params.resume = "no"

    run_continuous_synthesis(
        cfg.pdb_file, cfg.ribosome, L0=cfg.L0, L_max=cfg.L_max, out_root=cfg.outdir,
        mrna=cfg.mrna, codon_time_table_path=cfg.codon_time_table_path, domain_def=cfg.domain_def,
        stride_output_file=cfg.stride_output_file, params=cfg.params)


if __name__ == "__main__":
    csp()
