"""Share of the ribosome that acts on the chain: beads within 2 nm + margin of the chain at the start of a stage, and how often the chain leaves that region (a006, r001 and r004, stage 3, 10x schedule)."""
import numpy as np, mdtraj as md, sys
from scipy.spatial import cKDTree
A='/storage/home/qzv5006/group/Research_data/chaperna_data/a006_synthesis_no_utr/FL/noUTR_x10/'
rd=lambda f:np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in open(f) if l.startswith('ATOM')])/10
T=rd(A+'r001/8g61_60S_model_cg_trunc.pdb'); F=rd('/scratch/qzv5006/topo_unified/rib80/80S_full.pdb')
for L in (800,1000,1200,1400,1600,1680):
    for r in ('r001','r004'):
        d=f'{A}{r}/synth_out/L_{L}/'; x=md.load(d+'traj_s3.dcd',top=d+f'native_1_{L}.pdb').xyz
        o=[]
        for name,R in(('60S',T),('80S',F)):
            tr=cKDTree(R); ids=lambda y,c: np.unique(np.concatenate([np.asarray(v,int) for v in tr.query_ball_point(y,c)]))
            need=np.unique(np.concatenate([ids(f,2.0) for f in x[::max(1,len(x)//30)]]))
            for m in (1.,2.,3.):
                k=ids(x[0],2.0+m); o.append(f'{name} margin {m:.0f}: {len(k):5d} ({100*len(k)/len(R):2.0f}%) missed {len(np.setdiff1d(need,k)):4d}')
        print(r,L,len(x),'frames |',' | '.join(o),flush=True)
