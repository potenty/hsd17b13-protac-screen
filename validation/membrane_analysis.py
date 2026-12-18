"""Sensitivity of the exit-scan outcome to the membrane model, from saved per-placement projections (exit_proj_seed*.npz).
A placement is membrane-compatible along direction d if max over CRL4+ligand atoms of (x . d) <= plane position, i.e. nothing protrudes into the membrane side.
Plane position conventions:
  published : dimer, chain-A: 25th percentile of the anchor-Calpha projections on that direction; the six 20-degree tilts reuse the DIMER plane value (inconsistent)
  consistent: every direction uses the 25th percentile of the anchor projections on ITS OWN normal
  shifted   : consistent plane moved by delta (A); delta>0 lets more of the complex sit on the membrane side (more permissive)
Usage: python membrane_analysis.py file.npz [more.npz ...]"""
import numpy as np,json,sys,os
def load(p):
    z=np.load(p,allow_pickle=True); meta=json.loads(str(z["meta"])); return z,meta
def planes(z,kind,mode,q=25,delta=0.0):
    D=z[f"{kind}|dirs"]; anc=z[f"{kind}|anc"]; ancA=z[f"{kind}|ancA"]; out=[]
    d0=np.percentile(anc@D[0],q)
    for j,d in enumerate(D):
        if j==0: p=d0
        elif j==1: p=np.percentile(ancA@d,q)
        else: p=np.percentile(anc@d,q) if mode!="published" else d0
        out.append(p+delta)
    return np.array(out)
def counts(z,meta,kind,mode,q=25,delta=0.0):
    pl=planes(z,kind,mode,q,delta); res=[]
    for m in meta:
        if m["ligand"]!=kind: continue
        M=z[f"{kind}|{m['atom']}|{m['nb']}"]; c=(M<=pl).sum(0) if len(M) else np.zeros(len(pl),int)
        res.append(dict(atom=m["atom"],nb=m["nb"],burial=m["burial"],body_ok=m["body_ok_full"],per_dir=c.tolist(),n_dirs=int((c>0).sum()),any_dir=int(((M<=pl).any(1)).sum()) if len(M) else 0))
    return res
if __name__=="__main__":
    out={}
    for p in sys.argv[1:]:
        z,meta=load(p); name=os.path.basename(p).replace(".npz",""); out[name]={}
        for kind in ("YYC","YXW"):
            nd=len(z[f"{kind}|dirs"])
            for mode in ("published","consistent"):
                out[name][f"{kind}|{mode}"]=counts(z,meta,kind,mode)
            for delta in (-10,-5,0,5,10,15):
                out[name][f"{kind}|shift{delta:+d}"]=counts(z,meta,kind,"consistent",delta=delta)
            for q in (10,25,50,75):
                out[name][f"{kind}|pct{q}"]=counts(z,meta,kind,"consistent",q=q)
    json.dump(out,open("validation/membrane_analysis.json","w"))
    print("saved")
