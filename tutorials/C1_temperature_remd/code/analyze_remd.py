#!/usr/bin/env python3
"""
analyze_remd.py -- heat capacity, melting temperature and P(Q) at Tm from a
temperature-REMD run (works for both remd_scratch.py output and the
export_openmmtools.py demux of an openmmtools run).

Input folder layout (both methods):
    remd_energies.dat   '# ladder (K): T0 T1 ...' header, then rows
                        'cycle U_rep00 ... U_repNN' (kJ/mol); row k <-> DCD frame k
    remd_repNN.dcd      configurations sampled at ladder temperature NN
    remd.psf            CG topology (or pass --psf)

Method
------
1. Q per frame (fraction of native contacts, whole protein) with TOPO's definition
   (topo.analysis.native_contacts): native contacts from the all-atom reference,
   heavy-atom distance <= 4.5 Å, |i-j| > 3; formed if d_CA <= 1.2 * d_CA,native.
2. MBAR (pymbar) over all rungs: u_kn = beta_k * U_n. Free energies f_k solved once.
3. Reweighting to any temperature T on a fine grid with
       w_n(T) ∝ exp(-beta U_n) / sum_k N_k exp(f_k - beta_k U_n)
   giving <U>(T), <U^2>(T), <Q>(T), and
       Cv(T) = (<U^2> - <U>^2) / (k_B T^2)
   (configurational heat capacity; the kinetic part is a T-independent constant
   3N k_B/2 for this CG model and does not shift the peak).
4. Tm = temperature of the Cv maximum (grid refined with a parabola through the
   three points around the peak).
5. P(Q) at Tm = MBAR-weighted histogram of Q at Tm (and F(Q) = -k_B Tm ln P(Q)).
6. Convergence check: steps 2-4 repeated separately on the first and second half
   of the (post-equilibration) data.

Outputs (in --out):
    Q_repNN.npy            Q per frame for each rung (cached; reused on rerun)
    cv_curve.csv           T, Cv (kJ/mol/K and kcal/mol/K), <U>, <Q>
    PQ_at_Tm.csv           Q bin centre, P(Q), F(Q) (kJ/mol)
    summary.txt            Tm (all data, first half, second half), settings
    cv_curve.png, PQ_at_Tm.png

Usage::

    python analyze_remd.py --data out --ref ../setup/1JO8.pdb \
        --domain ../setup/1JO8_domain_topo.yaml --out analysis
"""
import argparse
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

import mdtraj as md
import pymbar

from topo.analysis.native_contacts import (load_universe, reference_residue_geometry,
                                           load_domains, build_native_contacts)

KB = 0.008314462618          # kJ/(mol K)
KJ2KCAL = 1.0 / 4.184


# --------------------------------------------------------------------------- #
# inputs
# --------------------------------------------------------------------------- #
def read_energies(path):
    """Return (ladder temperatures [K], U[frame, rung] in kJ/mol)."""
    temps = None
    with open(path) as fh:
        for line in fh:
            if line.startswith('# ladder'):
                temps = np.array([float(x) for x in line.split(':', 1)[1].split()])
                break
    if temps is None:
        raise ValueError(f"no '# ladder (K):' header in {path}")
    data = np.loadtxt(path, comments='#', ndmin=2)
    return temps, data[:, 1:]


def native_contacts(ref_pdb, domain_yaml, cutoff=4.5, local_sep=3):
    """Whole-protein native-contact pairs (0-based residue == CG bead) + d_native (Å)."""
    u_ref = load_universe(ref_pdb)
    ca_pos, resindex_to_pos = reference_residue_geometry(u_ref)
    heavy = u_ref.select_atoms("protein and not name H*")
    heavy_res = np.fromiter((resindex_to_pos[ri] for ri in heavy.resindices),
                            dtype=int, count=heavy.n_atoms)
    _, _, disorder = load_domains(domain_yaml, ca_pos.shape[0])
    pairs, dnat = build_native_contacts(None, None, heavy.positions.copy(), heavy_res,
                                        ca_pos, cutoff, local_sep, disorder=disorder)
    return pairs, dnat, ca_pos.shape[0]


def q_per_frame(dcd, psf, pairs, dnat, tol, n_res):
    """Fraction of native contacts formed in every frame of one DCD."""
    qs = []
    for chunk in md.iterload(dcd, top=psf, chunk=20000):
        if chunk.n_atoms != n_res:
            raise ValueError(f"{dcd}: {chunk.n_atoms} beads but reference has {n_res} residues")
        d = md.compute_distances(chunk, pairs) * 10.0          # nm -> Å
        qs.append((d <= tol * dnat[None, :]).mean(axis=1))
    return np.concatenate(qs)


# --------------------------------------------------------------------------- #
# MBAR reweighting
# --------------------------------------------------------------------------- #
class Reweighter:
    """MBAR solved once on the sampled rungs; reweights pooled samples to any T."""

    def __init__(self, temps, U_by_rung):
        self.N_k = np.array([len(u) for u in U_by_rung])
        self.U = np.concatenate(U_by_rung)
        self.betas = 1.0 / (KB * temps)
        u_kn = self.betas[:, None] * self.U[None, :]
        self.f_k = pymbar.MBAR(u_kn, self.N_k, verbose=False).f_k
        # log of the MBAR mixture denominator (independent of the target T)
        self.log_denom = logsumexp(np.log(self.N_k)[:, None] + self.f_k[:, None] - u_kn,
                                   axis=0)

    def weights(self, T):
        logw = -self.U / (KB * T) - self.log_denom
        return np.exp(logw - logsumexp(logw))

    def cv_curve(self, tgrid, Q):
        cv, umean, qmean = [], [], []
        for T in tgrid:
            w = self.weights(T)
            m1 = np.dot(w, self.U)
            var = np.dot(w, (self.U - m1) ** 2)    # numerically stable variance
            cv.append(var / (KB * T * T))
            umean.append(m1)
            qmean.append(np.dot(w, Q))
        return np.array(cv), np.array(umean), np.array(qmean)


def peak(tgrid, cv):
    """Tm from the Cv maximum, refined by a parabola through the 3 points around it."""
    i = int(np.argmax(cv))
    if 0 < i < len(cv) - 1:
        y0, y1, y2 = cv[i - 1], cv[i], cv[i + 1]
        denom = y0 - 2 * y1 + y2
        if denom != 0:
            return tgrid[i] + 0.5 * (tgrid[1] - tgrid[0]) * (y0 - y2) / denom, i
    return tgrid[i], i


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--data', required=True, help='folder with remd_energies.dat + remd_repNN.dcd')
    p.add_argument('--psf', default=None, help='CG psf (default: <data>/remd.psf)')
    p.add_argument('--ref', required=True, help='all-atom reference PDB (native contacts)')
    p.add_argument('--domain', required=True, help='domain.yaml')
    p.add_argument('--out', default='analysis', help='output folder')
    p.add_argument('--equil-frac', type=float, default=0.1,
                   help='fraction of frames discarded as equilibration (default 0.1)')
    p.add_argument('--stride', type=int, default=1, help='use every n-th frame')
    p.add_argument('--tstep', type=float, default=0.1, help='T grid spacing (K)')
    p.add_argument('--qbins', type=int, default=50, help="target number of Q bins (each bin = integer number of contacts)")
    p.add_argument('--tolerance', type=float, default=1.2, help='Q tolerance factor')
    args = p.parse_args()

    data, out = Path(args.data), Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    psf = args.psf or str(data / 'remd.psf')

    temps, U_all = read_energies(data / 'remd_energies.dat')
    n_rung = len(temps)
    pairs, dnat, n_res = native_contacts(args.ref, args.domain)
    print(f"{n_rung} rungs {temps[0]:.1f}-{temps[-1]:.1f} K; {U_all.shape[0]} frames/rung; "
          f"{len(pairs)} native contacts", flush=True)

    # --- Q per frame (cached) ---
    Q_all = []
    for k in range(n_rung):
        cache = out / f'Q_rep{k:02d}.npy'
        q = np.load(cache) if cache.exists() else None
        if q is None or q.shape[0] != U_all.shape[0]:
            q = q_per_frame(str(data / f'remd_rep{k:02d}.dcd'), psf, pairs, dnat,
                            args.tolerance, n_res)
            np.save(cache, q)
        if q.shape[0] != U_all.shape[0]:
            raise ValueError(f"rung {k}: {q.shape[0]} DCD frames vs {U_all.shape[0]} energy rows")
        Q_all.append(q)
        print(f"  Q rung {k:2d} ({temps[k]:6.1f} K): <Q> = {q.mean():.3f}", flush=True)
    Q_all = np.array(Q_all).T            # (frame, rung)

    # --- equilibration cut + stride ---
    n0 = int(args.equil_frac * U_all.shape[0])
    sel = np.arange(n0, U_all.shape[0], args.stride)
    U, Q = U_all[sel], Q_all[sel]
    halves = {'all': np.arange(len(sel)),
              'first_half': np.arange(len(sel) // 2),
              'second_half': np.arange(len(sel) // 2, len(sel))}

    tgrid = np.arange(temps[0], temps[-1] + 1e-9, args.tstep)
    results = {}
    for name, idx in halves.items():
        rw = Reweighter(temps, [U[idx, k] for k in range(n_rung)])
        Qp = np.concatenate([Q[idx, k] for k in range(n_rung)])
        cv, um, qm = rw.cv_curve(tgrid, Qp)
        tm, i = peak(tgrid, cv)
        results[name] = dict(rw=rw, Q=Qp, cv=cv, um=um, qm=qm, tm=tm, ipk=i)
        print(f"  [{name:11s}] Tm = {tm:.2f} K  (Cv max {cv[i]:.2f} kJ/mol/K)", flush=True)

    R = results['all']
    np.savetxt(out / 'cv_curve.csv',
               np.column_stack([tgrid, R['cv'], R['cv'] * KJ2KCAL, R['um'], R['qm']]),
               delimiter=',', fmt='%.6f',
               header='T_K,Cv_kJ_mol_K,Cv_kcal_mol_K,U_mean_kJ_mol,Q_mean', comments='')

    # --- P(Q) at Tm ---
    tm = R['tm']
    w = R['rw'].weights(tm)
    # Q is discrete (k / n_contacts). Equal-width bins that do not align with
    # those values hold alternately m or m+1 values -> saw-tooth artifact. Use
    # bins of an integer number g of contacts, centred on the allowed values.
    n_c = len(pairs)
    g = max(1, int(np.ceil(n_c / args.qbins)))
    edges = (np.arange(0, n_c + g + 1, g) - 0.5) / n_c
    edges = edges[edges <= 1.0 + 0.5 / n_c + 1e-12]
    if edges[-1] < 1.0:
        edges = np.append(edges, 1.0 + 0.5 / n_c)
    hist, _ = np.histogram(R['Q'], bins=edges, weights=w)
    pq = hist / (hist.sum() * np.diff(edges))
    with np.errstate(divide='ignore'):
        fq = -KB * tm * np.log(pq)
    finite = np.isfinite(fq)
    if finite.any():
        fq -= fq[finite].min()
    centres = 0.5 * (edges[1:] + edges[:-1])
    np.savetxt(out / 'PQ_at_Tm.csv', np.column_stack([centres, pq, fq]), delimiter=',',
               fmt='%.6f', header=f'Q,P_Q_density,F_Q_kJ_mol  (T = Tm = {tm:.2f} K)',
               comments='')

    n_eff = 1.0 / np.sum(w ** 2)    # Kish effective sample size at Tm
    lines = [
        f"data: {data.resolve()}",
        f"rungs: {n_rung}  ladder (K): " + " ".join(f"{t:.2f}" for t in temps),
        f"frames/rung used: {len(sel)} (equil_frac={args.equil_frac}, stride={args.stride})",
        f"native contacts: {len(pairs)} (cutoff 4.5 A, |i-j|>3, tolerance {args.tolerance})",
        "",
        f"Tm (Cv peak, all data)    = {results['all']['tm']:.2f} K",
        f"Tm (first half)           = {results['first_half']['tm']:.2f} K",
        f"Tm (second half)          = {results['second_half']['tm']:.2f} K",
        f"Cv max                    = {R['cv'][R['ipk']]:.3f} kJ/mol/K "
        f"({R['cv'][R['ipk']] * KJ2KCAL:.3f} kcal/mol/K)",
        f"<Q> at Tm                 = {np.dot(w, R['Q']):.3f}",
        f"effective samples at Tm   = {n_eff:.0f} of {len(R['Q'])}",
        "",
        "Cv is the configurational heat capacity from potential-energy fluctuations.",
    ]
    (out / 'summary.txt').write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    # --- plots ---
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    for name, ls in (('first_half', ':'), ('second_half', '--'), ('all', '-')):
        ax.plot(tgrid, results[name]['cv'] * KJ2KCAL, ls, lw=1.8 if name == 'all' else 1.0,
                label=f"{name.replace('_', ' ')} (Tm {results[name]['tm']:.1f} K)")
    for t in temps:
        ax.axvline(t, color='0.85', lw=0.6, zorder=0)
    ax.set_xlabel('Temperature (K)')
    ax.set_ylabel(r'$C_v$ (kcal mol$^{-1}$ K$^{-1}$)')
    ax2 = ax.twinx()
    ax2.plot(tgrid, R['qm'], color='0.4', lw=1)
    ax2.set_ylabel(r'$\langle Q \rangle$', color='0.4')
    ax2.set_ylim(0, 1)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out / 'cv_curve.png', dpi=200)

    fig, ax = plt.subplots(figsize=(5, 3.8))
    ax.plot(centres, pq, '-o', ms=3)
    ax.set_xlabel('Q')
    ax.set_ylabel('P(Q)')
    ax.set_title(f'P(Q) at Tm = {tm:.1f} K')
    fig.tight_layout()
    fig.savefig(out / 'PQ_at_Tm.png', dpi=200)
    print(f"Wrote {out}/cv_curve.csv, PQ_at_Tm.csv, summary.txt, *.png")


if __name__ == '__main__':
    main()
