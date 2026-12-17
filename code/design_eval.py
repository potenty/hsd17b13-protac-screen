exec(open(os.path.join(os.environ["CS_WORKDIR"],".cache","design_lib.py")).read())

def evaluate(mh,cids,n0,xyz_by_q,F,PT,nz,S0,thr=2.6,rms_max=0.6):
    """Explicit-conformer test. For each conformer: align pomalidomide (20 matched atoms) to the CRBN frame, then test
    (1) CRL4+TBD body vs the HSD17B13 dimer+ligand, (2) linker atoms vs protein and vs CRL4 body, (3) membrane (8 directions),
    (4) E2 reference atom distance to every lysine NZ of the dimer."""
    heavy=[a.GetIdx() for a in mh.GetAtoms() if a.GetAtomicNum()>1]
    pom=list(mh.GetSubstructMatch(POM_PAT)); assert len(pom)==20
    wh=set(i for i in range(n0))
    dm=Chem.GetDistanceMatrix(mh)
    others=[i for i in heavy if i not in wh and i not in pom]
    far=[i for i in others if dm[i][list(wh)].min()>2 and dm[i][pom].min()>2]   # linker atoms not within 2 bonds of warhead or pom
    names=["dimer","chain A only"]+[f"tilt{i}" for i in range(6)]
    dirs=[S0["n"],S0["nA"]]+tilts(S0["n"]); thrp=[np.percentile(S0["proj"],25),np.percentile(S0["projA"],25)]+[np.percentile(S0["proj"],25)]*6
    D=np.array(dirs).T
    Pf=F["pom_frame"]; moving=np.vstack([F["body"],F["mob_full"]]); nbody=len(F["body"])
    res=dict(n_conf=len(cids),n_aligned=0,n_crl4_ok=0,n_linker_ok=0,n_all_ok=0,**{k:0 for k in names},best=None)
    keepers=[]
    for c in cids:
        P=mh.GetConformer(c).GetPositions()
        R,t=kabsch(Pf,P[pom]); rms=np.sqrt(((Pf@R.T+t-P[pom])**2).sum(1).mean())
        if rms>rms_max: continue
        res["n_aligned"]+=1
        M=moving@R.T+t
        if (S0["tree"].query(M,distance_upper_bound=thr)[0]<thr).any(): continue
        res["n_crl4_ok"]+=1
        Lk=P[far]
        if len(Lk):
            if (PT.query(Lk,distance_upper_bound=thr)[0]<thr).any(): continue
            if (cKDTree(M).query(Lk,distance_upper_bound=thr)[0]<thr).any(): continue
        res["n_linker_ok"]+=1
        allpts=np.vstack([M,P[heavy]]); mx=(allpts@D).max(0); ok=mx<=np.array(thrp)
        for j,nm in enumerate(names): res[nm]+=int(ok[j])
        if ok.any():
            res["n_all_ok"]+=1
            e2=F["E2SG"]@R.T+t
            dd=[(np.linalg.norm(e2-x),ch,s) for ch,s,x in nz]; dd.sort(); keepers.append((c,dd[0],int(ok.sum())))
    res["dirs_with_survivors"]=sum(res[nm]>0 for nm in names)
    if keepers:
        keepers.sort(key=lambda k:k[1][0]); res["best"]=keepers[0]
        res["min_e2_lys"]=round(float(keepers[0][1][0]),1); res["min_e2_lys_id"]=f"{keepers[0][1][1]}{keepers[0][1][2]}"
        res["n_e2_within_20"]=sum(k[1][0]<=20 for k in keepers)
    return res
