"""Representative end-to-end re-run of the reach pipeline (rigid sampling -> ETKDG embedding with fixed warhead and pomalidomide ->
clash filter -> MMFF with fixed ends -> membrane test -> lysine distances) for chosen designs, with the ORIGINAL seeds and settings.
Two membrane-plane conventions are evaluated on the same conformers:
  old  : tilted normals use the plane position of the dimer normal (25th percentile of anchor projections along n)   [as saved earlier]
  new  : each tilted normal uses the 25th percentile of the anchor projections ALONG THAT tilted normal (consistent with sampling)
usage: python rerun_degr_consistent.py OUTFILE LABEL:ATT:LINKER [...]   (needs CS_WORKDIR; run with the project python)"""
import os,sys,json
exec(open(os.path.join(os.environ["CS_WORKDIR"],".cache","degr_lib.py")).read())
def degr_poses(full,n0,xyz_by_q,poses,F,PT,nz,S0,Eref,thr=2.6,max_poses=25,nconf=60,seed=5):
    mh=Chem.AddHs(full); heavy=[a.GetIdx() for a in mh.GetAtoms() if a.GetAtomicNum()>1]
    pom=list(mh.GetSubstructMatch(POM_PAT)); wh=list(range(n0)); dm=Chem.GetDistanceMatrix(mh)
    others=[i for i in heavy if i not in wh and i not in pom]; far=[i for i in others if dm[i][wh].min()>2 and dm[i][pom].min()>2]
    tl=tilts(S0["n"]); D=np.array([S0["n"],S0["nA"]]+tl).T
    thr_old=np.array([np.percentile(S0["proj"],25),np.percentile(S0["projA"],25)]+[np.percentile(S0["proj"],25)]*6)
    thr_new=np.array([np.percentile(S0["anc"]@S0["n"],25),np.percentile(S0["ancA"]@S0["nA"],25)]+[np.percentile(S0["anc"]@t,25) for t in tl])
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
        E,c,P=best; proj=(np.vstack([Mx,P[heavy]])@D).max(0); ok_old=proj<=thr_old; ok_new=proj<=thr_new
        if not (ok_old.any() or ok_new.any()): continue
        e2=(F["E2SG"]-N0)@R.T+tg
        lys={f"{ch}{s}":round(float(np.linalg.norm(e2-x)),1) for ch,s,x in nz}
        side_new={f"{ch}{s}":int(((x@D)<=thr_new).sum()) for ch,s,x in nz}; side_old={f"{ch}{s}":int(((x@D)<=thr_old).sum()) for ch,s,x in nz}
        rows.append(dict(strain=round(float(E-Eref),1),keep_old=bool(ok_old.any()),keep_new=bool(ok_new.any()),
            dirs_old="".join("1" if v else "0" for v in ok_old),dirs="".join("1" if v else "0" for v in ok_new),n_dirs=int(ok_new.sum()),lys=lys,side=side_new,side_old=side_old))
    return ntried,rows
if __name__=="__main__":
    OUT3=sys.argv[1]; F=frame_full2(C); sp=os.path.join(C,"8G9V.cif")
    for spec in sys.argv[2:]:
        lab,att,lk=spec.split(":")
        if lab=="dog": run_degr("dog","8G89","A",att,lk,F,ntr=60000,maxposes=40,max_poses=25,nconf=30)
        else:
            ch=lab[-1]; run_degr(lab,f"H8G9V_{ch}",ch,att,lk,F,ntr=60000,maxposes=40,max_poses=25,nconf=30,sasa_path=sp)
    print("DONE")
