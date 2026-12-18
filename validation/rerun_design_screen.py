"""Replicate of the 30-design explicit-linker screen (dog frame, notebook cell 119) with
  (i) reproducible seeds (zlib.crc32 of the design name; the original used Python's salted hash()),
  (ii) consistent membrane-plane positions for the six tilted directions (plane = 25th percentile of the anchors along THAT normal).
Everything else (ntr=80000, maxposes=30, 15 poses tried, 60 conformers, clash cutoff 2.6, MMFF fixed-end minimisation, 40-conformer free reference) is unchanged.
usage: python rerun_design_screen.py OUT.json ATT[,ATT...] [SEEDTAG]"""
import os,sys,json,zlib,time,numpy as np
wd=os.environ["CS_WORKDIR"]; C=os.path.join(wd,".cache")
src=open(os.path.join(C,"design_pose.py")).read()
old='[np.percentile(S0["proj"],25)]*6'; new='[np.percentile(S0["anc"]@_t,25) for _t in tilts(S0["n"])]'
assert src.count(old)>=2; src=src.replace(old,new)
exec(src)
_s=open(os.path.join(C,"sampler_lib2.py")).read(); _i0=_s.index("def system("); _i1=_s.index("def tilts(")
exec(_s[_i0:_i1].replace("return dict(E=E,","return dict(anc=anc,ancA=ancA,E=E,"))
OUT=sys.argv[1]; ATTS=sys.argv[2].split(","); TAG=sys.argv[3] if len(sys.argv)>3 else "R"
LINKERS.update({"peg17":"CCOCCOCCOCCOCCOCC","alkyl10":"CCCCCCCCCC","alkyl12":"CCCCCCCCCCCC"})
F=frame_full2(C); S0,cands=candidates(C,"8G89","A","YXW"); cd={c["atom"]:c for c in cands}; PT,nz=protein_tree(C,"8G89","A")
at=atoms(os.path.join(C,"8G89.cif")); Lg=[a for a in at if a["ch"]=="A" and a["g"]=="HETATM" and a["comp"]=="YXW"]
lm,X=mol_from(Lg); mt,q=gmatch(lm,WH_SMI); xyz_by_q={qi:X[li] for qi,li in enumerate(mt)}
tl=tilts(S0["n"]); dirs=[S0["n"],S0["nA"]]+tl
thrp=[np.percentile(S0["anc"]@S0["n"],25),np.percentile(S0["ancA"]@S0["nA"],25)]+[np.percentile(S0["anc"]@t,25) for t in tl]
done=json.load(open(OUT)) if os.path.exists(OUT) else []; have={(d["attach"],d["linker"]) for d in done}; t0=time.time()
for att in ATTS:
    for lk in ("peg8","peg11","peg14","peg17","alkyl10","alkyl12"):
        if (att,lk) in have: continue
        rng=np.random.default_rng(zlib.crc32(f"{TAG}{att}{lk}".encode())); full,n0=build_candidate(ATT[att],lk); nb=len(LINKERS[lk])+1
        S=dict(S0); S["E"]=cd[att]["E"]; S["ev"]=cd[att]["ev"]; nfine,poses=sample_poses(F,S,nb,2.6,rng,dirs,thrp,ntr=80000,maxposes=30)
        Eref=free_reference(Chem.AddHs(full)); res,rows=test_poses2(full,n0,xyz_by_q,poses,F,PT,nz,S0,Eref,max_poses=15,nconf=60)
        rec=dict(attach=att,linker=lk,nb=nb,rigid_poses=int(nfine),kept_poses=len(poses),**{k:res[k] for k in ("n_tried","n_embedded_poses","n_poses_with_clashfree","n_final_poses","dimer","chain A only","dirs_with_survivors")},
                 tilts=[res[f"tilt{i}"] for i in range(6)])
        if rows: rec.update(best_strain=min(r["strain"] for r in rows),median_strain=float(np.median([r["strain"] for r in rows])))
        done.append(rec); json.dump(done,open(OUT,"w"))
        print(att,lk,"tried",res["n_tried"],"clashfree poses",res["n_poses_with_clashfree"],"final",res["n_final_poses"],"dimer",res["dimer"],"dirs",res["dirs_with_survivors"],"| t",round(time.time()-t0),flush=True)
print("DONE")
