import os,json,numpy as np
wd=os.environ["CS_WORKDIR"]; C=os.path.join(wd,".cache")
exec(open(os.path.join(C,"sampler_lib3.py")).read())
_s=open(os.path.join(C,"sampler_lib2.py")).read(); _i0=_s.index("def system("); _i1=_s.index("def tilts(")
exec(_s[_i0:_i1].replace("return dict(E=E,","return dict(anc=anc,ancA=ancA,E=E,"))
from scipy.stats import spearmanr
z=np.load(os.path.join(wd,"validation","exit_proj_seed2026_ext.npz"),allow_pickle=True); meta=json.loads(str(z["meta"]))
out={}
for kind,pid in (("YYC","8G9V"),("YXW","8G89")):
    S0,cands=candidates(C,pid,"A",kind); n=S0["n"]; D=z[f"{kind}|dirs"]; anc=z[f"{kind}|anc"]
    # distance of exit point above the membrane plane (plane = 25th pct of anchor projections on n); positive = toward the membrane side
    plane=np.percentile(anc@n,25); rows=[]
    for c in cands[:12]:
        ang=float(np.degrees(np.arccos(np.clip(c["ev"]@n,-1,1)))); h=float(c["E"]@n-plane)
        ret={}
        for nb in (10,13):
            M=z[f"{kind}|{c['atom']}|{nb}"]; pl=np.array([np.percentile(anc@d,25) for d in D]); ret[nb]=int((M[:,0]<=pl[0]).sum()) if len(M) else 0
        rows.append(dict(atom=c["atom"],angle_exit_vs_n=round(ang,0),height_above_plane=round(h,1),dimer_survivors_10=ret[10],dimer_survivors_13=ret[13]))
    out[kind]=rows; print(kind)
    for r in rows: print("  ",r)
    if kind=="YXW":
        a=[r["angle_exit_vs_n"] for r in rows]; s=[r["dimer_survivors_13"] for r in rows]; print("  spearman angle vs survivors(13):",spearmanr(a,s))
json.dump(out,open(os.path.join(wd,"validation","exit_vector_angles.json"),"w"),indent=1)
