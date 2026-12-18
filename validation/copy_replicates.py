"""Independent crystallographic copies: exit scan (same code path as membrane_sensitivity_run, consistent per-direction planes, 8 directions,
nb 10 and 13, 12 least-buried candidates, clash cutoff 2.6) run on other chains/copies than the one used in the paper (8G9V chain A; 8G89 chain A).
usage: copy_replicates.py OUT.json PID:CHAIN:KIND[,..]   (ntr from env NTR, default 60000)"""
import os,sys,time,json,numpy as np
wd=os.environ["CS_WORKDIR"]; C=os.path.join(wd,".cache")
exec(open(os.path.join(C,"sampler_lib3.py")).read())
_src=open(os.path.join(C,"sampler_lib2.py")).read(); _i0=_src.index("def system("); _i1=_src.index("def tilts(")
exec(_src[_i0:_i1].replace("return dict(E=E,","return dict(anc=anc,ancA=ancA,E=E,"))
NTR=int(os.environ.get("NTR","60000")); out=sys.argv[1]; res={}
F=boltz_frame_full(C)
for spec in sys.argv[2].split(","):
    pid,ch,kind=spec.split(":"); t0=time.time(); rng=np.random.default_rng(zlib_seed:=abs(hash(spec))%1000 if False else sum(map(ord,spec))*7919)
    S0,cands=candidates(C,pid,ch,kind); cands=cands[:12]; dirs=[S0["n"],S0["nA"]]+tilts(S0["n"]); anc=S0["anc"]
    planes=[np.percentile(anc@d,25) for d in dirs]; rows=[]
    for cd in cands:
        S=dict(S0); S["E"]=cd["E"]; S["ev"]=cd["ev"]
        for nb in (10,13):
            nfine,mx=run_dirs(F,S,nb,2.6,rng,dirs,ntr=NTR); M=np.array(mx) if mx else np.zeros((0,8))
            per=[int((M[:,k]<=planes[k]).sum()) if len(M) else 0 for k in range(8)]
            rows.append(dict(atom=cd["atom"],nb=nb,burial=float(cd["burial"]),clash_free=int(len(M)),per_dir=per,any_dir=int(((M<=np.array(planes)).any(1)).sum()) if len(M) else 0))
    res[spec]=rows; json.dump(res,open(out,"w"),indent=1); print(spec,"done",round(time.time()-t0),flush=True)
