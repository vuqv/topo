"""Does the order of the fixed ribosome beads set the speed of the neighbour list? JMJD3, TOPO dev, T4, 15 fs."""
import sys, time, io, contextlib, warnings, dataclasses; warnings.filterwarnings('ignore')
import numpy as np, openmm as mm
from openmm import unit
from scipy.spatial import cKDTree
from topo.csp import core, ribosome
from topo.csp.ribosome import load_ribosome, append_ribosome
ribosome._append_topology = lambda *a: None          # not needed here; expects file order
S='/storage/group/epo2/default/qzv5006/Research_data/chaperna_data/a005_utr_and_ribosome_setup/'
R0=S+'_submit_20270102/computational/a005_utr_and_ribosome_setup/output/structures/'
F={'60Strunc':'/storage/home/qzv5006/group/src/topo-main/assets/csp/prepare_ribosome/structures/human/8g61_60S_model_cg_trunc.pdb','60S':R0+'8g61_60S_tRNA_cg.pdb','80S':R0+'8g61_80S_cg.pdb'}
A='/storage/home/qzv5006/group/Research_data/chaperna/simulation/data/a006_synthesis_no_utr/FL/noUTR_x10/r001/'
name=sys.argv[1]; Ls=[int(v) for v in sys.argv[2].split(',')]; variants=sys.argv[3].split(',')
ribo=load_ribosome(F[name])
with contextlib.redirect_stdout(io.StringIO()):
    R,eps,rm,idr=core.precompute_contacts(A+'AF-O15054-1-F1.pdb',domain_def=A+'domain.yaml',stride_output_file=A+'AF-O15054-1-F1_stride.dat')
def pdbx(f): return np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in open(f) if l.startswith('ATOM')])/10
def blocks(x, idx, first):
    """Recursive bisection into compact blocks of 32; `first` beads fill the block shared with the protein."""
    if first:
        d=np.linalg.norm(x[idx]-x[idx[np.argmin(np.linalg.norm(x[idx],axis=1))]],axis=1); o=np.argsort(d)
        return list(idx[o[:first]])+blocks(x,idx[np.sort(o[first:])],0)
    if len(idx)<=32: return list(idx)
    ax=np.ptp(x[idx],axis=0).argmax(); o=idx[np.argsort(x[idx,ax],kind='stable')]; h=32*max(1,round(len(idx)/64)); return blocks(x,o[:h],0)+blocks(x,o[h:],0)
def permute(r,p): return dataclasses.replace(r,coords_nm=r.coords_nm[p],**{k:[getattr(r,k)[i] for i in p] for k in('Rmin_2_nm','charges','names','resnames','resids','segids')})
tree=cKDTree(ribo.coords_nm); pairs=(tree.count_neighbors(tree,2.0)-ribo.n)//2
def spread(x): n=len(x)//32*32; b=x[:n].reshape(-1,32,3); return np.linalg.norm(np.ptp(b,axis=1),axis=1).mean()
print(f'{name}: {ribo.n} beads, {pairs} fixed pairs within 2 nm; {len(set(zip(ribo.types,ribo.charges)))} kinds of bead',flush=True)
for L in Ls:
    x=pdbx(A+f'synth_out/L_{L:03d}/traj_final.pdb'); idx=np.asarray(idr['idx'],int); idx=idx[idx<L]
    for v in variants:
        method,order=v.split(':')[:2]; r=ribo
        if 'sort' in order: r=permute(ribo,np.array(blocks(ribo.coords_nm,np.arange(ribo.n),(-L)%32)))
        if 'shuffle' in order: r=permute(ribo,np.random.default_rng(1).permutation(ribo.n))
        with contextlib.redirect_stdout(io.StringIO()):
            m=core.build_length_model(A+f'synth_out/L_{L:03d}/native_1_{L}.pdb',np.ascontiguousarray(R[:L,:L]),np.ascontiguousarray(eps[:L,:L]),constraints=None,nascent_rmin_2=np.asarray(rm)[:L],idr={'idx':idx,'model':idr['model']} if idx.size else None)
            append_ribosome(m,r,method=method)
        core.add_cterm_restraint(m.system,L-1,x[L-1],16736.0)
        if 'fix' in order:       # a bond of zero energy makes the ribosome one molecule, so that OpenMM keeps the given order
            b=mm.CustomBondForce('0*r'); [b.addBond(i,i+1,[]) for i in range(L,L+r.n-1)]; m.system.addForce(b)
        c=mm.Context(m.system,mm.LangevinMiddleIntegrator(310,0.05,0.015),mm.Platform.getPlatformByName('CUDA'),{'Precision':'mixed'}); c.setPositions(np.vstack([x,r.coords_nm]))
        s=c.getState(getEnergy=True,getForces=True); e=s.getPotentialEnergy()._value; f=s.getForces(asNumpy=True)._value[:L]
        if v==variants[0]: f0=f
        mm.LocalEnergyMinimizer.minimize(c,10,0); c.setVelocitiesToTemperature(310,1); I=c.getIntegrator()
        I.step(5000); c.getState(getEnergy=True); sp=[]
        for _ in range(2):
            t=time.time(); I.step(15000); c.getState(getEnergy=True); sp.append(15000/(time.time()-t))
        print(f'{name} L {L:5d} {v:18s} steps/s {sp[0]:7.0f} {sp[1]:7.0f} | block size {spread(r.coords_nm):5.1f} nm | energy {e:.3f} | largest force difference {np.abs(f-f0).max():.1e}',flush=True); del c
