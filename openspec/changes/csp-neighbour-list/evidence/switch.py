"""Interaction groups against the neighbour list for few mobile beads; truncated 60S and full 80S."""
src=open('/scratch/qzv5006/topo_unified/rib/bench2.py').read().split("for nt in (1929")[0]; exec(src)
D='/scratch/qzv5006/topo_unified/rib80/'
for f in ('60S_trunc','80S_full'):
  for nt in (0,60,120,220):
    rng=random.Random(1); seq=''.join(rng.choice('ACGU') for _ in range(nt)); pdb=str(s.MIX/"P28566.pdb"); dom=str(s.MIX/"domain.yaml")
    with contextlib.redirect_stdout(io.StringIO()):
        m=(models.buildCoarseGrainModel(pdb,domain_def=dom,check_forces=False) if nt==0 else models.buildProteinRNAModel(pdb,seq,300.0,seed=3,rna_model="tis",domain_def=dom,rna_distance=1.0,check_forces=False))
        x=np.array([list(p) for p in m.positions.value_in_unit(unit.nanometer)]); n=len(x); ribo=load_ribosome(D+f+'.pdb'); append_ribosome(m,ribo)
    y=x-x.mean(0)+ribo.coords_nm.mean(0); t=cKDTree(ribo.coords_nm); y[:,0]+=150
    while t.query(y)[0].min()>1.0: y[:,0]-=0.1
    X=np.vstack([y,ribo.coords_nm]); tag=f"RNA {nt} nt, mobile {n}, {f} {ribo.n}"
    run(m.system,X,tag+", groups:",n); run(plain(m.system,m,n),X,tag+", list  :",n)
