"""Re-runs the exit scan (same code path as notebook cell 98: full-atom CRL4 body, 100,000 trials, clash cutoff 2.6 A,
12 least-buried candidates, nb = 10 and 13) and SAVES the per-placement maximum projection of CRL4+ligand atoms on each of the 8
membrane-normal estimates, so the plane position can be varied afterwards.  Seed 2026 reproduces cell 98 exactly (same call order);
other seeds are independent replicates.  Usage inside the project kernel: SEED=2026 exec(open(this).read())"""
import os,time,json,numpy as np
wd=os.environ["CS_WORKDIR"]; C=os.path.join(wd,".cache")
exec(open(os.path.join(C,"sampler_lib3.py")).read())
import sys
_src=open(os.path.join(C,"sampler_lib2.py")).read(); _i0=_src.index("def system("); _i1=_src.index("def tilts(")
exec(_src[_i0:_i1].replace("return dict(E=E,","return dict(anc=anc,ancA=ancA,E=E,"))
def run_scan(seed,out):
    t0=time.time(); rng=np.random.default_rng(seed); F=boltz_frame_full(C); res=[]; store={}
    for kind,pid in (("YYC","8G9V"),("YXW","8G89")):
        S0,cands=candidates(C,pid,"A",kind); cands=cands[:12]
        dirs=[S0["n"],S0["nA"]]+tilts(S0["n"])
        if os.environ.get("EXT"):
            n0=S0["n"]; a0=np.cross(n0,[1,0,0]); a0/=np.linalg.norm(a0); b0=np.cross(n0,a0)
            dirs+=[np.cos(np.radians(deg))*n0+np.sin(np.radians(deg))*(np.cos(2*np.pi*k/12)*a0+np.sin(2*np.pi*k/12)*b0) for deg in (10,30,40,60,90) for k in range(12)]
        store[f"{kind}|dirs"]=np.array(dirs); store[f"{kind}|anc"]=S0["anc"]; store[f"{kind}|ancA"]=S0["ancA"]
        for cd in cands:
            S=dict(S0); S["E"]=cd["E"]; S["ev"]=cd["ev"]
            for nb in (10,13):
                nfine,mx=run_dirs(F,S,nb,2.6,rng,dirs)
                M=np.array(mx) if mx else np.zeros((0,8)); store[f"{kind}|{cd['atom']}|{nb}"]=M
                res.append(dict(ligand=kind,atom=cd["atom"],burial=cd["burial"],nb=nb,fine=int(nfine),body_ok_full=int(len(M))))
        print(kind,"done t=",round(time.time()-t0),flush=True)
    np.savez_compressed(out,meta=json.dumps(res),**store); return res
SEED=int(os.environ.get("SEED","2026")); run_scan(SEED,os.path.join(wd,"validation",f"exit_proj_seed{SEED}"+("_ext" if os.environ.get("EXT") else "")+".npz")); print("saved seed",SEED)
