"""Interaction groups against one neighbour list on conformations of the a006 translations (JMJD3, truncated 60S, no RNA). T4, 15 fs."""
import sys,time,io,contextlib,warnings,json,os; warnings.filterwarnings('ignore')
import numpy as np, openmm as mm
from openmm import unit
from scipy.spatial import cKDTree
from topo.csp import core
from topo.csp.ribosome import load_ribosome, append_ribosome
from topo.csp.core import precompute_contacts, build_length_model
A='/storage/home/qzv5006/group/Research_data/chaperna_data/a006_synthesis_no_utr/FL/noUTR_x10/'
rep=sys.argv[1]; Ls=[int(v) for v in sys.argv[2].split(',')]; D=A+rep+'/'; kJ=unit.kilojoule_per_mole
ribo=load_ribosome(D+'8g61_60S_model_cg_trunc.pdb')
with contextlib.redirect_stdout(io.StringIO()):
    R,eps,rm,idr=precompute_contacts(D+'AF-O15054-1-F1.pdb',domain_def=D+'domain.yaml',stride_output_file=D+'AF-O15054-1-F1_stride.dat')
F=138.935458/78.5
def e0(x,q):
    """Constant charge energy of the fixed beads, with the switch and cutoff of the force."""
    k=np.flatnonzero(np.asarray(q)); p=cKDTree(x[k]).query_pairs(2.0,output_type='ndarray'); r=np.linalg.norm(x[k][p[:,0]]-x[k][p[:,1]],axis=1); q=np.asarray(q)[k]
    t=np.clip((r-1.8)/.2,0,1); return float((F*q[p[:,0]]*q[p[:,1]]/r*np.exp(-r)*(1-t**3*(10-15*t+6*t*t))).sum()),len(p)
t0=time.time(); E0,npair=e0(ribo.coords_nm,ribo.charges); print(f'constant ribosome energy {E0:.3f} kJ/mol from {npair} charged pairs, {time.time()-t0:.2f} s; ribosome {ribo.n}',flush=True)
def copyforce(f,ribozero):
    g=mm.CustomNonbondedForce(f.getEnergyFunction())
    for i in range(f.getNumTabulatedFunctions()):
        a,b,v=f.getTabulatedFunction(i).getFunctionParameters(); v=list(v)
        if f.getTabulatedFunctionName(i)=='epsilon_table':
            for p in range(a):
                for q in range(b):
                    if ribozero[p] and ribozero[q]: v[p+a*q]=0.0
        g.addTabulatedFunction(f.getTabulatedFunctionName(i),mm.Discrete2DFunction(a,b,v))
    for i in range(f.getNumPerParticleParameters()): g.addPerParticleParameter(f.getPerParticleParameterName(i))
    for i in range(f.getNumGlobalParameters()): g.addGlobalParameter(f.getGlobalParameterName(i),f.getGlobalParameterDefaultValue(i))
    for i in range(f.getNumParticles()): g.addParticle(f.getParticleParameters(i))
    for i in range(f.getNumExclusions()): g.addExclusion(*f.getExclusionParticles(i))
    g.setNonbondedMethod(f.getNonbondedMethod()); g.setCutoffDistance(f.getCutoffDistance()); g.setUseSwitchingFunction(True); g.setSwitchingDistance(f.getSwitchingDistance()); g.setForceGroup(f.getForceGroup()); return g
def tolist(system,m):
    s=mm.XmlSerializer.deserialize(mm.XmlSerializer.serialize(system)); z=[t[1]=='ribosome' for t in m.pair_table.types]
    ks=[k for k in range(s.getNumForces()) if isinstance(s.getForce(k),mm.CustomNonbondedForce)]; new=[copyforce(s.getForce(k),z) for k in ks]
    yg=[s.getForce(k).getForceGroup() for k in ks if 'charge1' in s.getForce(k).getEnergyFunction()][0]
    for k in reversed(ks): s.removeForce(k)
    for g in new: s.addForce(g)
    c=mm.CustomExternalForce('-e0'); c.addGlobalParameter('e0',E0); c.addParticle(0,[]); c.setForceGroup(yg); s.addForce(c); return s
def pdbx(f): return np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in open(f) if l.startswith('ATOM')])/10
def go(s,X,L,mode,plat='CUDA'):
    t=time.time(); c=mm.Context(s,mm.LangevinMiddleIntegrator(310,0.05,0.015),mm.Platform.getPlatformByName(plat),{"Precision":"mixed"} if plat=='CUDA' else {}); c.setPositions(X)
    st=c.getState(getForces=True,getEnergy=True); tb=time.time()-t; f=st.getForces(asNumpy=True)._value[:L]; e=st.getPotentialEnergy()._value
    if plat!='CUDA': return e,f,0,tb,0
    t=time.time(); mm.LocalEnergyMinimizer.minimize(c,10,0); tm=time.time()-t; c.setVelocitiesToTemperature(310,1); I=c.getIntegrator()
    I.step(20000); c.getState(getEnergy=True); t=time.time(); I.step(60000); c.getState(getEnergy=True); return e,f,60000/(time.time()-t),tb,tm
for L in Ls:
    d=D+f'synth_out/L_{L:03d}/'
    x=pdbx(d+'traj_final.pdb'); idx=np.asarray(idr['idx'],int) if idr else np.array([],int); idx=idx[idx<L]
    with contextlib.redirect_stdout(io.StringIO()):
        m=build_length_model(d+f'native_1_{L}.pdb',np.ascontiguousarray(R[:L,:L]),np.ascontiguousarray(eps[:L,:L]),constraints=None,nascent_rmin_2=np.asarray(rm)[:L],idr={'idx':idx,'model':idr['model']} if idx.size else None)
        append_ribosome(m,ribo)
    X=np.vstack([x,ribo.coords_nm]); core.add_cterm_restraint(m.system,L-1,x[L-1],16736.0); s2=tolist(m.system,m)
    a=go(m.system,X,L,'groups'); b=go(s2,X,L,'list')
    print(f"{rep} L {L:5d} | steps/s groups {a[2]:6.0f} list {b[2]:6.0f} | context {a[3]:.1f} {b[3]:.1f} s, minimize {a[4]:.1f} {b[4]:.1f} s | energy {a[0]:.3f} {b[0]:.3f}, difference {b[0]-a[0]:+.4f} kJ/mol | force difference {np.abs(a[1]-b[1]).max():.1e} of {np.abs(a[1]).max():.1e}",flush=True)
    if L in (200,): 
        p=go(m.system,X,L,'g','Reference'); r=go(s2,X,L,'l','Reference'); print(f"   Reference platform (double): energy difference {r[0]-p[0]:+.2e}, force difference {np.abs(p[1]-r[1]).max():.1e}",flush=True)
