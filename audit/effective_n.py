"""Conservative uncertainty for the reach shares: de-duplicated placements are further collapsed into clusters of near-identical placements
(complete-linkage on the vector of E2-to-every-lysine distances, cut at RMS difference <= t A), and the share is recomputed on cluster representatives
(a cluster counts as 'reaching' if any member does) -> Wilson interval with n = number of clusters.  Also a source-level (chain/species) range."""
import json,os,math,sys,numpy as np
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
R="repo/hsd17b13-protac-screen/results"
files=["degr_runs.json","scan_humF.json","scan_humG.json","scan2_humF.json","scan2_humG.json","scan_dog.json"]
runs=[]
for f in files: runs+=json.load(open(os.path.join(R,f)))
def wil(k,n,z=1.96):
    p=k/n; d=1+z*z/n; c=(p+z*z/(2*n))/d; h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d; return [round(100*(c-h)),round(100*(c+h))]
designs=[("C5","peg8"),("F7","peg11"),("C5","peg14"),("F7","peg14"),("F7","peg17"),("C5","peg5"),("F7","peg8")]
out={}
for a,l in designs:
    bysrc={}; seen=set()
    for r in runs:
        if r["attach"]!=a or r["linker"]!=l: continue
        for x in r["rows"]:
            k=(r["label"],json.dumps(x["lys"],sort_keys=True))
            if k in seen: continue
            seen.add(k); keys=sorted(x["lys"]); bysrc.setdefault(r["label"],[]).append([x["lys"][q] for q in keys])
    n=sum(len(v) for v in bysrc.values()); k=sum(int((np.array(v).min(1)<=15).sum()) for v in bysrc.values())
    rec=dict(n=n,k=k,wilson=wil(k,n),per_source_share={s:round(100*int((np.array(v).min(1)<=15).sum())/len(v)) for s,v in bysrc.items()})
    for t in (2.0,4.0,6.0):
        nc=kc=0
        for v in bysrc.values():
            X=np.array(v)
            if len(X)==1: nc+=1; kc+=int(X.min()<=15); continue
            cl=fcluster(linkage(X,"complete",metric="euclidean"),t*math.sqrt(X.shape[1]),"distance")
            for c in set(cl): nc+=1; kc+=int((X[cl==c].min(1)<=15).any())
        rec[f"clusters_rms{t:g}"]=dict(n_clusters=nc,k_clusters=kc,wilson=wil(kc,nc))
    out[f"{a}-{l}"]=rec; print(a,l,rec)
json.dump(out,open("audit/effective_n.json","w"),indent=1)
