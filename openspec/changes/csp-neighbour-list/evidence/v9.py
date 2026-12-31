"""V9: folding of P0CX28 after synthesis, six copies with each nonbonded method. Q and Rg over the second half of the release phase."""
import glob,sys,numpy as np, mdtraj as md
N='/scratch/qzv5006/topo_unified/nlist/v9/'
nat=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in open(N+'groups_1/P0CX28_clean.pdb') if l.startswith('ATOM') and l[12:16].strip()=='CA'])/10
d=np.linalg.norm(nat[:,None]-nat[None],axis=2); i,j=np.where((d<0.8)&(np.triu(np.ones_like(d),4)>0)); out={}
for m in('groups','list'):
    for k in range(1,7):
        p=f'{N}{m}_{k}/synth_out/'
        try:
            if 'ejection DONE' not in open(p+'progress.log').read(): continue
        except FileNotFoundError: continue
        t=md.load(p+'ejection/traj.dcd',top=p+'ejection/native_1_106.pdb'); x=t.xyz[len(t)//2:]
        q=(np.linalg.norm(x[:,i]-x[:,j],axis=2)<1.2*d[i,j]).mean(1); rg=np.sqrt(((x-x.mean(1,keepdims=True))**2).sum(2).mean(1))
        out.setdefault(m,[]).append((q.mean(),rg.mean())); print(m,k,len(t),'Q %.3f Rg %.3f nm'%(q.mean(),rg.mean()), 'stability lines',open(f'{N}{m}_{k}/run.txt').read().count('[stability]'))
    if m in out: a=np.array(out[m]); print(m,'n',len(a),'Q %.3f +- %.3f, Rg %.3f +- %.3f'%(a[:,0].mean(),a[:,0].std(ddof=1)/len(a)**.5 if len(a)>1 else 0,a[:,1].mean(),a[:,1].std(ddof=1)/len(a)**.5 if len(a)>1 else 0))
