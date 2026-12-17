"""Audit of Table 3 / lead numbers: published pooling (all runs concatenated) vs de-duplicated placements.
Reads only the result JSONs in results/ (repo copy). Pure python+numpy."""
import json, math, numpy as np, collections, sys, os
R=sys.argv[1] if len(sys.argv)>1 else "repo/hsd17b13-protac-screen/results"
files=["degr_runs.json","scan_humF.json","scan_humG.json","scan2_humF.json","scan2_humG.json","scan_dog.json"]
runs=[]
for f in files:
    for r in json.load(open(os.path.join(R,f))): r["_f"]=f; runs.append(r)
def wil(k,n,z=1.96):
    if n==0: return (None,None)
    p=k/n; d=1+z*z/n; c=(p+z*z/(2*n))/d; h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d; return (c-h,c+h)
def key(r,x): return (r["label"],r["attach"],r["linker"],json.dumps(x["lys"],sort_keys=True))
def filt_hit(r,x,thr=15):
    s=r["sasa"]
    return any(d<=thr and s.get(k,0)>=50 and x["side"].get(k,0)>=5 for k,d in x["lys"].items())
designs=[("C5","peg5"),("C5","peg8"),("C5","peg14"),("F7","peg5"),("F7","peg8"),("F7","peg11"),("F7","peg14"),("F7","peg17"),("C12","peg8"),("C12","peg11"),("C13","peg11"),("C15","peg11")]
out={}
def stats(sel,dedup):
    seen=set(); rows=[]
    for r in sel:
        for x in r["rows"]:
            k=key(r,x)
            if dedup and k in seen: continue
            seen.add(k); rows.append((r,x))
    if not rows: return dict(n=0,k=0)
    mn=np.array([min(x["lys"].values()) for r,x in rows])
    return dict(n=len(rows),k=int((mn<=15).sum()),k_filtered=int(sum(filt_hit(r,x) for r,x in rows)),median=round(float(np.median(mn)),1),
                dimer=int(sum(x["dirs"][0]=="1" for r,x in rows)),wilson=[round(v*100) for v in wil(int((mn<=15).sum()),len(rows))])
for a,l in designs:
    hum=[r for r in runs if r["label"] in("humF","humG") and r["attach"]==a and r["linker"]==l]
    dog=[r for r in runs if r["label"]=="dog" and r["attach"]==a and r["linker"]==l]
    out[f"{a}-{l}"]=dict(human_published_pool=stats(hum,False),human_dedup=stats(hum,True),dog_published_pool=stats(dog,False),dog_dedup=stats(dog,True),
        n_runs_human=len(hum),n_runs_dog=len(dog))
def comb(a,l,dedup):
    h=out[f"{a}-{l}"]["human_dedup" if dedup else "human_published_pool"];d=out[f"{a}-{l}"]["dog_dedup" if dedup else "dog_published_pool"]
    k=h["k"]+d["k"];n=h["n"]+d["n"];return dict(k=k,n=n,wilson=[round(v*100) for v in wil(k,n)])
out["lead_C5-peg8"]={"published_pool":comb("C5","peg8",False),"dedup":comb("C5","peg8",True)}
out["fallback_F7-peg11"]={"published_pool":comb("F7","peg11",False),"dedup":comb("F7","peg11",True)}
# per-chain independence illustration: C5-PEG8 and F7-PEG11 by chain/species
for a,l in [("C5","peg8"),("F7","peg11")]:
    pc={}
    for r in runs:
        if r["attach"]==a and r["linker"]==l:
            pc.setdefault(r["label"],[]).append(r["_f"])
    out[f"{a}-{l}_sources"]=pc
json.dump(out,open("audit/stats_audit.json","w"),indent=1)
for k,v in out.items():
    if "human_dedup" in v: print(k,"HUM pub",v["human_published_pool"]["k"],"/",v["human_published_pool"]["n"],"-> dedup",v["human_dedup"]["k"],"/",v["human_dedup"]["n"],v["human_dedup"].get("wilson"),"med",v["human_dedup"].get("median"),"dimer",v["human_dedup"].get("dimer"),"| DOG pub",v["dog_published_pool"]["k"],"/",v["dog_published_pool"]["n"],"-> dedup",v["dog_dedup"]["k"],"/",v["dog_dedup"]["n"],"| filt-hum",v["human_dedup"].get("k_filtered"))
    else: print(k,v)
