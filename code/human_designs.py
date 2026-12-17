import os,json,zlib,time
exec(open(os.path.join(os.environ["CS_WORKDIR"],".cache","human_scan.py")).read())
exec(open(os.path.join(os.environ["CS_WORKDIR"],".cache","design_pose.py")).read())
_src=open(os.path.join(C,"sampler_lib2.py")).read(); _i0=_src.index("def system("); _i1=_src.index("def tilts(")
exec(_src[_i0:_i1].replace("return dict(E=E,","return dict(anc=anc,ancA=ancA,E=E,"))
LINKERS.update({"peg17":"CCOCCOCCOCCOCCOCC"})
OUT2=os.path.join(C,"human_designs.json")
def state2(): return json.load(open(OUT2)) if os.path.exists(OUT2) else []
def run_design(label,pid,chain,att,linker,F,ntr=60000,maxposes=30,max_poses=15,nconf=60):
    key=(label,att,linker)
    if key in {(r["label"],r["attach"],r["linker"]) for r in state2()}: return
    S,cands=candidates(C,pid,chain,"YXW"); cd={c["atom"]:c for c in cands}; S0=S
    full,n0=build_candidate(ATT[att],linker); nb=sum(1 for ch in LINKERS[linker] if ch in "CO")+1
    at=atoms(os.path.join(C,pid+".cif")); L=[a for a in at if a["ch"]==chain and a["g"]=="HETATM" and a["comp"]=="YXW"]
    lm,X=mol_from(L); mt,_=gmatch(lm,WH_SMI); xyz={qi:X[li] for qi,li in enumerate(mt)}
    PT,nz=protein_tree(C,pid,chain)
    n=S["n"]; tl=tilts(n); dirs=[n,S["nA"]]+tl
    planes=[np.percentile(S["anc"]@n,25),np.percentile(S["ancA"]@S["nA"],25)]+[np.percentile(S["anc"]@t,25) for t in tl]
    S2=dict(S); S2["E"]=cd[att]["E"]; S2["ev"]=cd[att]["ev"]
    rng=np.random.default_rng(zlib.crc32(f"{label}{att}{linker}".encode()))
    t0=time.time(); nfine,poses=sample_poses(F,S2,nb,2.6,rng,dirs,planes,ntr=ntr,maxposes=maxposes)
    Eref=free_reference(Chem.AddHs(full),n=100)
    if poses: res,rows=test_poses2(full,n0,xyz,poses,F,PT,nz,S0,Eref,max_poses=max_poses,nconf=nconf)
    else: res,rows={"n_poses":0},[]
    best=min(rows,key=lambda r:r["strain"]) if rows else None
    out=dict(label=label,attach=att,linker=linker,nb=nb,rigid_poses=int(nfine),kept_poses=len(poses),**{k:v for k,v in res.items() if k not in ("devs","strains")},
             best_strain=best["strain"] if best else None,min_e2_lys=min((r["min_e2_lys"] for r in rows),default=None),secs=round(time.time()-t0))
    d=state2(); d.append(out); json.dump(d,open(OUT2,"w")); print({k:v for k,v in out.items()},flush=True)
