"""Energy of folded, non-native pairs in the native structure for three repulsive cores.

Usage: python native_strain.py <dir with one *.pdb and domain.yaml> [...]
No simulation. Energies in kcal/mol. R from TOPO's build (K-B radii) or the per-residue table.
"""
import contextlib, glob, io, os, sys
import numpy as np, MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array
from topo.utils.nonbonded import build_nonbonded_interaction, IDR_RMIN_2_NM as T, NON_NATIVE_KJ

KT = 0.0019872 * 298.15
g = lambda x: 0.000132 * (13*x**12 - 18*x**10 + 4*x**6)
ah = lambda e: (lambda x: np.where(x > 1, e*(x**6 - 1)**2, 0.0))
FORMS = {"12-10-6, 1.32e-4 (now)": g, "AH soft, 9.2e-4": ah(9.24e-4), "AH hard, 0.2": ah(0.2)}

for d in sys.argv[1:]:
    pdb = glob.glob(os.path.join(d, "*.pdb"))[0]
    dom = os.path.join(d, "domain.yaml")
    with contextlib.redirect_stdout(io.StringIO()):
        R, eps, rm, idr = build_nonbonded_interaction(pdb, dom, return_rmin_2=True, return_idr=True)
    ca = mda.Universe(pdb).select_atoms("protein and name CA")
    dist = distance_array(ca, ca) / 10
    n = len(ca); f = np.ones(n, bool)
    if idr: f[idr["idx"]] = False
    i, j = np.triu_indices(n, 3); k = f[i] & f[j]; i, j = i[k], j[k]
    nat = eps[i, j] > 2*NON_NATIVE_KJ
    q = np.array([{"LYS": 1, "ARG": 1, "ASP": -1, "GLU": -1}.get(r, 0) for r in ca.resnames])
    qq = q[i]*q[j]
    print(f"\n{d}: {n} residues, {f.sum()} folded; {nat.sum()} native pairs, "
          f"native energy {-eps[i,j][nat].sum()/4.184:.1f}; charged native pairs {(nat & (qq!=0)).sum()}")
    i, j = i[~nat], j[~nat]; dd = dist[i, j]
    rt = np.array([T[r] for r in ca.resnames])
    print(f"mean Rmin/2 of folded residues (nm): K-B {rm[f].mean():.3f} (sd {rm[f].std():.3f}, "
          f"{rm[f].min():.3f}-{rm[f].max():.3f}), table {rt[f].mean():.3f}")
    for name, rad in (("K-B", rm), ("table", rt), ("K-B x 0.709", 0.709*rm)):
        x = (rad[i] + rad[j]) / dd
        print(f" radii {name}: {(x>1).sum()} pairs closer than R, max R/r {x.max():.3f}")
        for form, U in FORMS.items():
            u = U(x)
            print(f"   {form:24s} total {u.sum():8.2f}  largest pair {u.max():7.3f}  pairs > kT {(u>KT).sum()}")
