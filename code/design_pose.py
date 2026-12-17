exec(open(os.path.join(os.environ["CS_WORKDIR"],".cache","design_eval.py")).read())
from rdkit.Chem import rdForceFieldHelpers as FFH
from rdkit.ForceField import rdForceField

def sample_poses(F,S,nb,thr,rng,dirs,thrp,ntr=60000,cone=70.0,maxposes=60):
    """Rigid CRL4-CRBN placements that pass: tether reach, TBD+pom clash, all-atom body clash, and the membrane for >=1 direction.
    Returns list of (R, tgt, ok-per-direction)."""
    reach=1.25*nb; E=S["E"]; ev=S["ev"]
    z=rng.uniform(np.cos(np.radians(cone)),1,ntr); ph=rng.uniform(0,2*np.pi,ntr)
    d=np.stack([np.sqrt(1-z**2)*np.cos(ph),np.sqrt(1-z**2)*np.sin(ph),z],1)
    a=np.cross([0,0,1.0],ev); a/=np.linalg.norm(a); d=d@Rot.from_rotvec(a*np.arccos(ev[2])).as_matrix().T
    r=(rng.uniform(2.5**3,reach**3,ntr))**(1/3); tgt=E+d*r[:,None]; Rs=Rot.random(ntr,random_state=int(rng.integers(1e9))).as_matrix()
    toE=E-tgt; toE/=np.linalg.norm(toE,axis=1)[:,None]; idx=np.where(((Rs@F["ulink"])*toE).sum(1)>0)[0]; surv=[]
    for s in range(0,len(idx),5000):
        b=idx[s:s+5000]; P=np.einsum("nij,mj->nmi",Rs[b],F["mob_coarse"]-F["N0"])+tgt[b][:,None,:]
        dist,_=S["tree"].query(P.reshape(-1,3),distance_upper_bound=thr+0.5); surv.extend(b[~(dist.reshape(len(b),-1)<thr+0.5).any(1)])
    fine=[k for k in surv if not (S["tree"].query((F["mob_full"]-F["N0"])@Rs[k].T+tgt[k],distance_upper_bound=thr)[0]<thr).any()]
    nfine=len(fine); D=np.array(dirs).T; out=[]; tp=np.array(thrp)
    fine=list(rng.permutation(fine))
    for k in fine:
        B=(F["body"]-F["N0"])@Rs[k].T+tgt[k]
        if (S["tree"].query(B,distance_upper_bound=thr)[0]<thr).any(): continue
        M=(F["mob_full"]-F["N0"])@Rs[k].T+tgt[k]; ok=((np.vstack([B,M])@D).max(0)<=tp)
        if ok.any(): out.append((Rs[k],tgt[k],ok))
        if len(out)>=maxposes: break
    return nfine,out

def mmff_fixed(mh,cid,fixed,maxits=2000):
    props=FFH.MMFFGetMoleculeProperties(mh)
    if props is None: return None
    ff=FFH.MMFFGetMoleculeForceField(mh,props,confId=cid)
    for i in fixed: ff.AddFixedPoint(int(i))
    ff.Initialize(); ff.Minimize(maxIts=maxits); return ff.CalcEnergy()

def free_reference(mh,n=40,seed=11):
    ps=AllChem.ETKDGv3(); ps.randomSeed=seed; ps.numThreads=0
    cids=list(AllChem.EmbedMultipleConfs(mh,n,ps)); props=FFH.MMFFGetMoleculeProperties(mh); es=[]
    for c in cids:
        ff=FFH.MMFFGetMoleculeForceField(mh,props,confId=c); ff.Initialize(); ff.Minimize(maxIts=4000); es.append(ff.CalcEnergy())
    return min(es)

def test_poses(full,n0,xyz_by_q,poses,F,PT,nz,S0,Eref,thr=2.6,max_embed=30,dev_max=0.6,seed=5):
    """For rigid poses, embed the real PROTAC with warhead AND pomalidomide fixed at the pose; check clashes and strain."""
    mh=Chem.AddHs(full); heavy=[a.GetIdx() for a in mh.GetAtoms() if a.GetAtomicNum()>1]
    pom=list(mh.GetSubstructMatch(POM_PAT)); wh=list(range(n0)); dm=Chem.GetDistanceMatrix(mh)
    others=[i for i in heavy if i not in wh and i not in pom]; far=[i for i in others if dm[i][wh].min()>2 and dm[i][pom].min()>2]
    names=["dimer","chain A only"]+[f"tilt{i}" for i in range(6)]
    rows=[]; res=dict(n_poses=len(poses),n_tried=0,n_embedded=0,rej_dev=0,rej_mmff=0,rej_clash_prot=0,rej_clash_crl4=0,n_geom_ok=0,n_final=0,**{k:0 for k in names}); N0=F["N0"]
    for (R,tg,ok) in poses[:max_embed]:
        res["n_tried"]+=1
        pomxyz=(F["pom_frame"]-N0)@R.T+tg
        cm={int(i):Point3D(*map(float,xyz_by_q[i])) for i in wh if i in xyz_by_q and full.GetAtomWithIdx(i).GetAtomicNum()>1}
        for j,i in enumerate(pom): cm[int(i)]=Point3D(*map(float,pomxyz[j]))
        ps=AllChem.ETKDGv3(); ps.randomSeed=seed; ps.useRandomCoords=True; ps.SetCoordMap(cm); ps.maxIterations=30
        cid=AllChem.EmbedMolecule(mh,ps)
        if cid<0: continue
        res["n_embedded"]+=1
        P0=mh.GetConformer(cid).GetPositions(); fixed=[i for i in cm]
        dev=max(np.linalg.norm(P0[i]-np.array([cm[i].x,cm[i].y,cm[i].z])) for i in fixed)
        res.setdefault('devs',[]).append(round(float(dev),2))
        if dev>dev_max: res['rej_dev']+=1; continue
        E=mmff_fixed(mh,cid,fixed)
        if E is None: res['rej_mmff']+=1; continue
        P=mh.GetConformer(cid).GetPositions(); strain=E-Eref
        Lk=P[far]; body=(F["body"]-N0)@R.T+tg; mob=(F["mob_full"]-N0)@R.T+tg; Mx=np.vstack([body,mob])
        cp=bool(len(Lk) and (PT.query(Lk,distance_upper_bound=thr)[0]<thr).any()); cc=bool(len(Lk) and (cKDTree(Mx).query(Lk,distance_upper_bound=thr)[0]<thr).any())
        res.setdefault('strains',[]).append(round(float(strain),1))
        if cp or cc:
            res['rej_clash_prot']+=cp; res['rej_clash_crl4']+=cc; continue
        res["n_geom_ok"]+=1
        D=np.array([S0["n"],S0["nA"]]+tilts(S0["n"])).T; thrp=np.array([np.percentile(S0["proj"],25),np.percentile(S0["projA"],25)]+[np.percentile(S0["proj"],25)]*6)
        okm=((np.vstack([Mx,P[heavy]])@D).max(0)<=thrp)
        if not okm.any(): continue
        res["n_final"]+=1
        for j,nm in enumerate(names): res[nm]+=int(okm[j])
        e2=F["E2SG"]-N0; e2=e2@R.T+tg; dd=sorted((float(np.linalg.norm(e2-x)),ch,s) for ch,s,x in nz)
        rows.append(dict(strain=round(float(strain),1),min_e2_lys=round(dd[0][0],1),lys=f"{dd[0][1]}{dd[0][2]}",n_dirs=int(okm.sum())))
    res["dirs_with_survivors"]=sum(res[nm]>0 for nm in names)
    return res,rows

def test_poses2(full,n0,xyz_by_q,poses,F,PT,nz,S0,Eref,thr=2.6,max_poses=25,nconf=40,seed=5):
    """Per rigid pose: embed nconf PROTAC conformers with warhead AND pomalidomide fixed at the pose, keep clash-free ones
    (linker vs protein and vs CRL4), MMFF-minimise with both ends fixed, report strain vs free minimum and E2-lysine distance."""
    mh=Chem.AddHs(full); heavy=[a.GetIdx() for a in mh.GetAtoms() if a.GetAtomicNum()>1]
    pom=list(mh.GetSubstructMatch(POM_PAT)); wh=list(range(n0)); dm=Chem.GetDistanceMatrix(mh)
    others=[i for i in heavy if i not in wh and i not in pom]; far=[i for i in others if dm[i][wh].min()>2 and dm[i][pom].min()>2]
    names=["dimer","chain A only"]+[f"tilt{i}" for i in range(6)]
    D=np.array([S0["n"],S0["nA"]]+tilts(S0["n"])).T; thrp=np.array([np.percentile(S0["proj"],25),np.percentile(S0["projA"],25)]+[np.percentile(S0["proj"],25)]*6)
    res=dict(n_poses=len(poses),n_tried=0,n_embedded_poses=0,n_confs=0,n_clashfree_confs=0,n_poses_with_clashfree=0,n_final_poses=0,**{k:0 for k in names}); rows=[]; N0=F["N0"]
    for (R,tg,ok) in poses[:max_poses]:
        res["n_tried"]+=1; pomxyz=(F["pom_frame"]-N0)@R.T+tg
        cm={int(i):Point3D(*map(float,xyz_by_q[i])) for i in wh if i in xyz_by_q and full.GetAtomWithIdx(i).GetAtomicNum()>1}
        for j,i in enumerate(pom): cm[int(i)]=Point3D(*map(float,pomxyz[j]))
        ps=AllChem.ETKDGv3(); ps.randomSeed=seed; ps.useRandomCoords=True; ps.SetCoordMap(cm); ps.maxIterations=30; ps.numThreads=0
        mh.RemoveAllConformers(); cids=list(AllChem.EmbedMultipleConfs(mh,nconf,ps))
        if not cids: continue
        res["n_embedded_poses"]+=1; res["n_confs"]+=len(cids)
        body=(F["body"]-N0)@R.T+tg; mob=(F["mob_full"]-N0)@R.T+tg; Mx=np.vstack([body,mob]); Mt=cKDTree(Mx); fixed=list(cm)
        best=None; nfree=0
        for c in cids:
            P=mh.GetConformer(c).GetPositions(); Lk=P[far]
            if (PT.query(Lk,distance_upper_bound=thr)[0]<thr).any() or (Mt.query(Lk,distance_upper_bound=thr)[0]<thr).any(): continue
            nfree+=1; E=mmff_fixed(mh,c,fixed)
            if E is None: continue
            P=mh.GetConformer(c).GetPositions(); Lk=P[far]
            if (PT.query(Lk,distance_upper_bound=thr)[0]<thr).any() or (Mt.query(Lk,distance_upper_bound=thr)[0]<thr).any(): continue
            if best is None or E<best[0]: best=(E,c,P)
        res["n_clashfree_confs"]+=nfree
        if best is None: continue
        res["n_poses_with_clashfree"]+=1; E,c,P=best
        okm=((np.vstack([Mx,P[heavy]])@D).max(0)<=thrp)
        if not okm.any(): continue
        res["n_final_poses"]+=1
        for j,nm in enumerate(names): res[nm]+=int(okm[j])
        e2=(F["E2SG"]-N0)@R.T+tg; dd=sorted((float(np.linalg.norm(e2-x)),ch,s) for ch,s,x in nz)
        rows.append(dict(strain=round(float(E-Eref),1),min_e2_lys=round(dd[0][0],1),lys=f"{dd[0][1]}{dd[0][2]}",n_dirs=int(okm.sum()),dirs="".join("1" if x else "0" for x in okm),mb=Chem.MolToMolBlock(mh,confId=c)))
    res["dirs_with_survivors"]=sum(res[nm]>0 for nm in names)
    return res,rows
