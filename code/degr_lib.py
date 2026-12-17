import os,json,zlib,time,collections
exec(open(os.path.join(os.environ["CS_WORKDIR"],".cache","human_designs.py")).read())
OUT3=os.path.join(C,"degr_runs.json")
from Bio.PDB import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
import warnings; warnings.filterwarnings("ignore")

def lys_sasa(path,chains):
    """relative side-chain-ish SASA of each Lys of the given chains computed in the dimer context (protein only)."""
    st=MMCIFParser(QUIET=True).get_structure("x",path)[0]
    for ch in list(st):
        if ch.id not in chains: st.detach_child(ch.id)
    ShrakeRupley(probe_radius=1.4,n_points=200).compute(st,level="R")
    out={}
    for ch in st:
        for r in ch:
            if r.get_resname()=="LYS": out[f"{ch.id}{r.id[1]}"]=round(float(r.sasa),1)
    return out

def degr_poses(full,n0,xyz_by_q,poses,F,PT,nz,S0,Eref,thr=2.6,max_poses=25,nconf=60,seed=5):
    """like test_poses2 but keep, for each pose with a clash-free linker conformer and >=1 membrane-compatible direction,
    the E2 SG to NZ distance of EVERY lysine and which directions put the lysine NZ on the cytosolic side of the plane."""
    mh=Chem.AddHs(full); heavy=[a.GetIdx() for a in mh.GetAtoms() if a.GetAtomicNum()>1]
    pom=list(mh.GetSubstructMatch(POM_PAT)); wh=list(range(n0)); dm=Chem.GetDistanceMatrix(mh)
    others=[i for i in heavy if i not in wh and i not in pom]; far=[i for i in others if dm[i][wh].min()>2 and dm[i][pom].min()>2]
    D=np.array([S0["n"],S0["nA"]]+tilts(S0["n"])).T; thrp=np.array([np.percentile(S0["proj"],25),np.percentile(S0["projA"],25)]+[np.percentile(S0["proj"],25)]*6)
    rows=[]; N0=F["N0"]; ntried=0
    for (R,tg,ok) in poses[:max_poses]:
        ntried+=1; pomxyz=(F["pom_frame"]-N0)@R.T+tg
        cm={int(i):Point3D(*map(float,xyz_by_q[i])) for i in wh if i in xyz_by_q and full.GetAtomWithIdx(i).GetAtomicNum()>1}
        for j,i in enumerate(pom): cm[int(i)]=Point3D(*map(float,pomxyz[j]))
        ps=AllChem.ETKDGv3(); ps.randomSeed=seed; ps.useRandomCoords=True; ps.SetCoordMap(cm); ps.maxIterations=30; ps.numThreads=0
        mh.RemoveAllConformers(); cids=list(AllChem.EmbedMultipleConfs(mh,nconf,ps))
        if not cids: continue
        body=(F["body"]-N0)@R.T+tg; mob=(F["mob_full"]-N0)@R.T+tg; Mx=np.vstack([body,mob]); Mt=cKDTree(Mx); fixed=list(cm); best=None
        for c in cids:
            P=mh.GetConformer(c).GetPositions(); Lk=P[far]
            if (PT.query(Lk,distance_upper_bound=thr)[0]<thr).any() or (Mt.query(Lk,distance_upper_bound=thr)[0]<thr).any(): continue
            E=mmff_fixed(mh,c,fixed)
            if E is None: continue
            P=mh.GetConformer(c).GetPositions(); Lk=P[far]
            if (PT.query(Lk,distance_upper_bound=thr)[0]<thr).any() or (Mt.query(Lk,distance_upper_bound=thr)[0]<thr).any(): continue
            if best is None or E<best[0]: best=(E,c,P)
        if best is None: continue
        E,c,P=best; okm=((np.vstack([Mx,P[heavy]])@D).max(0)<=thrp)
        if not okm.any(): continue
        e2=(F["E2SG"]-N0)@R.T+tg
        lys={f"{ch}{s}":round(float(np.linalg.norm(e2-x)),1) for ch,s,x in nz}
        side={f"{ch}{s}":int(((x@D)<=thrp).sum()) for ch,s,x in nz}   # n directions in which the NZ is on the cytosolic side of the plane
        rows.append(dict(strain=round(float(E-Eref),1),n_dirs=int(okm.sum()),dirs="".join("1" if v else "0" for v in okm),lys=lys,side=side))
    return ntried,rows

def run_degr(label,pid,chain,att,linker,F,ntr=60000,maxposes=60,max_poses=40,nconf=60,sasa_path=None,sasa_chains=None):
    key=(label,att,linker)
    st=json.load(open(OUT3)) if os.path.exists(OUT3) else []
    if key in {(r["label"],r["attach"],r["linker"]) for r in st}: return
    S,cands=candidates(C,pid,chain,"YXW"); cd={c["atom"]:c for c in cands}; S0=S
    full,n0=build_candidate(ATT[att],linker); nb=sum(1 for ch in LINKERS[linker] if ch in "CO")+1
    at=atoms(os.path.join(C,pid+".cif")); L=[a for a in at if a["ch"]==chain and a["g"]=="HETATM" and a["comp"]=="YXW"]
    lm,X=mol_from(L); mt,_=gmatch(lm,WH_SMI); xyz={qi:X[li] for qi,li in enumerate(mt)}
    PT,nz=protein_tree(C,pid,chain)
    n=S["n"]; tl=tilts(n); dirs=[n,S["nA"]]+tl
    planes=[np.percentile(S["anc"]@n,25),np.percentile(S["ancA"]@S["nA"],25)]+[np.percentile(S["anc"]@t,25) for t in tl]
    S2=dict(S); S2["E"]=cd[att]["E"]; S2["ev"]=cd[att]["ev"]
    rng=np.random.default_rng(zlib.crc32(f"D{label}{att}{linker}".encode()))
    t0=time.time(); nfine,poses=sample_poses(F,S2,nb,2.6,rng,dirs,planes,ntr=ntr,maxposes=maxposes)
    Eref=free_reference(Chem.AddHs(full),n=100)
    nt,rows=degr_poses(full,n0,xyz,poses,F,PT,nz,S0,Eref,max_poses=max_poses,nconf=nconf) if poses else (0,[])
    sasa=lys_sasa(sasa_path or os.path.join(C,pid+".cif"),sasa_chains or {a["ch"] for a in at if a["g"]=="ATOM" and a["ch"] in {x[0] for x in nz}})
    out=dict(label=label,attach=att,linker=linker,rigid_poses=int(nfine),kept=len(poses),tried=nt,final=len(rows),sasa=sasa,rows=rows,secs=round(time.time()-t0))
    st=json.load(open(OUT3)) if os.path.exists(OUT3) else []; st.append(out); json.dump(st,open(OUT3,"w")); print(label,att,linker,"kept",len(poses),"final",len(rows),out["secs"],"s",flush=True)
