"""Discrimination check on the crystallographic degrader dBET6 (6BOY; BRD4 BD1 chain C, CRBN-DDB1 chains A,B).
Question: do the framework's own filters (tether reach, rigid clash cutoff 2.6 A, explicit-linker embedding with both ends fixed, linker clash, MMFF strain)
separate the crystal CRBN placement from decoy placements, or only recover it?
  positives : the crystal placement (R=I)
  decoys    : random rigid placements of the whole CRBN-DDB1 body drawn by the SAME sampler used for the HSD17B13 designs (cone 70 deg around the exit vector,
              tether reach 1.25 A per bond), accepted if they pass the rigid clash filters; then each decoy is run through the explicit-linker test.
Reported: (i) fraction of random trials surviving the rigid filters, (ii) enrichment of the crystal neighbourhood among survivors,
          (iii) explicit-linker pass rate and strain of decoys vs the crystal placement.  usage: python decoy_discrimination.py OUT.json [ntr] [ndecoy]"""
import os,sys,json,time,zlib,numpy as np
wd=os.environ["CS_WORKDIR"]; C=os.path.join(wd,".cache")
exec(open(os.path.join(C,"design_pose.py")).read())
OUT=sys.argv[1]; NTR=int(sys.argv[2]) if len(sys.argv)>2 else 150000; NDEC=int(sys.argv[3]) if len(sys.argv)>3 else 40
SMI="Cc1sc2c(c1C)C(c1ccc(Cl)cc1)=N[C@@H](CC(=O)NCCCCCCCCNC(=O)COc1cccc3c1C(=O)N(C1CCC(=O)NC1=O)C3=O)c1nnc(C)n1-2"
at=atoms(os.path.join(C,"6BOY.cif")); Lg=[a for a in at if a["g"]=="HETATM" and a["comp"]=="RN6"]
lm,X=mol_from(Lg); q=Chem.MolFromSmiles(SMI); mt,_=gmatch(lm,SMI); xyz={qi:X[li] for qi,li in enumerate(mt)}
Xq=np.array([xyz[i] for i in range(q.GetNumAtoms())])
pm=list(q.GetSubstructMatch(Chem.MolFromSmarts("O=C1CCC(N2C(=O)c3cccc(O)c3C2=O)C(=O)N1"))); core=list(q.GetSubstructMatch(Chem.MolFromSmarts("Cc1sc2c(c1C)C(c1ccc(Cl)cc1)=NCc1nnc(C)n1-2")))
fixed_core=sorted(core); pomset=set(pm)
# attachment atom on the pomalidomide side (the ether O) and the first linker atom on the warhead side
att=[i for i in pm if any(n.GetIdx() not in pomset for n in q.GetAtomWithIdx(i).GetNeighbors())][0]
nbr_p=[n.GetIdx() for n in q.GetAtomWithIdx(att).GetNeighbors() if n.GetIdx() not in pomset][0]
ex=[(i,n.GetIdx()) for i in core for n in q.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in set(core)]
ex=[e for e in ex if q.GetAtomWithIdx(e[1]).GetAtomicNum()==6 and e[1] not in pomset][0]
E=Xq[ex[1]].copy(); ev=Xq[ex[1]]-Xq[ex[0]]; ev/=np.linalg.norm(ev)
dm_t=Chem.GetDistanceMatrix(q); nb=int(dm_t[ex[1]][att]); print("exit atom",ex,"attach atom",att,"tether bonds",nb,"reach",1.25*nb,flush=True)
N0=Xq[att]; ulink=Xq[nbr_p]-N0; ulink/=np.linalg.norm(ulink)
prot=[a for a in at if a["g"]=="ATOM"]; brd=[a for a in prot if a["ch"]=="C"]; crl=[a for a in prot if a["ch"] in ("A","B")]
Bx=np.array([a["xyz"] for a in crl]); CAx=np.array([a["xyz"] for a in crl if a["name"]=="CA"]); PomX=Xq[pm]
F=dict(N0=N0,ulink=ulink,body=Bx,mob_full=PomX,mob_coarse=PomX)
# note: the whole CRBN-DDB1 body is in F["body"]; the pomalidomide atoms are tested as the "mobile" ligand part
F["mob_coarse"]=np.vstack([PomX,CAx[::3]]); F["mob_full"]=np.vstack([PomX,CAx])
S=dict(E=E,ev=ev,tree=cKDTree(np.array([a["xyz"] for a in brd])))
dirs=[np.array([0,0,1.0])]; thrp=[1e9]       # no membrane in this test
rng=np.random.default_rng(zlib.crc32(b"decoy6BOY"))
t0=time.time(); nfine,poses=sample_poses(F,S,nb,2.6,rng,dirs,thrp,ntr=NTR,maxposes=100000)
print("random trials",NTR,"rigid survivors",nfine,"| kept with body clash filter",len(poses),"t",round(time.time()-t0),flush=True)
def pose_rmsd(R,tg): P=(PomX-N0)@R.T+tg; return float(np.sqrt(((P-PomX)**2).sum(1).mean()))
rm=np.array([pose_rmsd(R,tg) for R,tg,ok in poses])
# crystal check with the same filter: is the crystal placement itself accepted by the rigid filters?
Pc=PomX; cry_rigid=bool(not (S["tree"].query(np.vstack([Bx,Pc]),distance_upper_bound=2.6)[0]<2.6).any())
print("crystal placement passes rigid clash filter:",cry_rigid,"closest approach",round(float(S["tree"].query(np.vstack([Bx,Pc]))[0].min()),2),flush=True)
mh0=Chem.AddHs(q); heavy=[a.GetIdx() for a in mh0.GetAtoms() if a.GetAtomicNum()>1]; dm=Chem.GetDistanceMatrix(mh0)
fixed=sorted(set(core)|pomset); far=[i for i in heavy if i not in fixed and dm[i][fixed].min()>2]
mf=Chem.AddHs(q); p2=AllChem.ETKDGv3(); p2.randomSeed=7; p2.numThreads=0; AllChem.EmbedMultipleConfs(mf,300,p2)
Efree=min(e for c,e in AllChem.MMFFOptimizeMoleculeConfs(mf,numThreads=0,maxIters=5000)); print("Efree",round(Efree,1),flush=True)
def test(R,tg,nconf=30,seed=5):
    pomxyz=(PomX-N0)@R.T+tg; body=(Bx-N0)@R.T+tg; Mt=cKDTree(body); cm={}
    for i in core: cm[int(i)]=Point3D(*map(float,Xq[i]))
    for j,i in enumerate(pm): cm[int(i)]=Point3D(*map(float,pomxyz[j]))
    mh=Chem.AddHs(q); ps=AllChem.ETKDGv3(); ps.randomSeed=seed; ps.useRandomCoords=True; ps.SetCoordMap(cm); ps.maxIterations=30; ps.numThreads=0
    mh.RemoveAllConformers(); cids=list(AllChem.EmbedMultipleConfs(mh,nconf,ps)); res=dict(embedded=len(cids),clashfree=0,best=None); fx=list(cm)
    for c in cids:
        P=mh.GetConformer(c).GetPositions(); Lk=P[far]
        if (S["tree"].query(Lk,distance_upper_bound=2.6)[0]<2.6).any() or (Mt.query(Lk,distance_upper_bound=2.6)[0]<2.6).any(): continue
        Ee=mmff_fixed(mh,c,fx)
        if Ee is None: continue
        P=mh.GetConformer(c).GetPositions(); Lk=P[far]
        if (S["tree"].query(Lk,distance_upper_bound=2.6)[0]<2.6).any() or (Mt.query(Lk,distance_upper_bound=2.6)[0]<2.6).any(): continue
        res["clashfree"]+=1; s=Ee-Efree
        if res["best"] is None or s<res["best"]: res["best"]=round(float(s),1)
    return res
crystal=test(np.eye(3),N0.copy(),nconf=30); print("crystal placement, 30 conformers:",crystal,flush=True)
# decoys: random subset of the rigid survivors, stratified so that near-crystal ones are reported separately
order=list(rng.permutation(len(poses))); dec=[]; t1=time.time()
for k in order[:NDEC]:
    R,tg,ok=poses[k]; r=test(R,tg); r["pom_rmsd_to_crystal"]=round(float(rm[k]),1); dec.append(r)
    if time.time()-t1>1500: break
summary=dict(ntr=NTR,nfine=int(nfine),n_body_ok=len(poses),frac_survive=nfine/NTR,crystal_rigid_pass=cry_rigid,crystal=crystal,
    pom_rmsd_quantiles=[round(float(v),1) for v in np.percentile(rm,[0,5,25,50,75,95,100])] if len(rm) else None,
    n_within_5A=int((rm<=5).sum()),n_within_10A=int((rm<=10).sum()),decoys=dec,Efree=Efree,nb=nb)
json.dump(summary,open(OUT,"w"),indent=1); print("DONE",flush=True)
