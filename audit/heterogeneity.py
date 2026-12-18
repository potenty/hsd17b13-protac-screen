"""Un-pooled analysis of the lysine-reach shares by source (human chain F, human chain G, dog 8G89 chain A) for every design in
Table 3, using de-duplicated placements (key = label, attach, linker, lysine-distance profile; one row = one distinct rigid placement).
Tests: Fisher exact for F vs G (same protein, different protomer), exact heterogeneity across the sources actually available,
leave-one-source-out pooled share, and per-source dimer-direction survivors.  Reads result JSONs only."""
import json,math,os,sys,itertools,numpy as np
from scipy.stats import fisher_exact, chi2_contingency
R=sys.argv[1] if len(sys.argv)>1 else "repo/hsd17b13-protac-screen/results"
files=["degr_runs.json","scan_humF.json","scan_humG.json","scan2_humF.json","scan2_humG.json","scan_dog.json"]
runs=[]
for f in files:
    for r in json.load(open(os.path.join(R,f))): r["_f"]=f; runs.append(r)
def wil(k,n,z=1.96):
    if n==0: return [None,None]
    p=k/n; d=1+z*z/n; c=(p+z*z/(2*n))/d; h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d; return [round(100*(c-h)),round(100*(c+h))]
def collect(a,l,lab):
    seen=set(); rows=[]; nruns=0; tried=0; final=0
    for r in runs:
        if r["attach"]==a and r["linker"]==l and r["label"]==lab:
            nruns+=1; tried+=r.get("tried",0); final+=r.get("final",0)
            for x in r["rows"]:
                k=json.dumps(x["lys"],sort_keys=True)
                if k in seen: continue
                seen.add(k); rows.append(x)
    mn=[min(x["lys"].values()) for x in rows]
    return dict(n=len(rows),k=int(sum(m<=15 for m in mn)),median=round(float(np.median(mn)),1) if mn else None,
                dimer=int(sum(x["dirs"][0]=="1" for x in rows)),runs=nruns,tried=tried,final_reported=final)
designs=sorted({(r["attach"],r["linker"]) for r in runs})
out={}
for a,l in designs:
    per={lab:collect(a,l,lab) for lab in ("humF","humG","dog")}
    per={k:v for k,v in per.items() if v["n"]>0}
    for v in per.values(): v["wilson"]=wil(v["k"],v["n"]); v["share_pct"]=round(100*v["k"]/v["n"])
    rec=dict(per_source=per)
    if "humF" in per and "humG" in per:
        t=[[per["humF"]["k"],per["humF"]["n"]-per["humF"]["k"]],[per["humG"]["k"],per["humG"]["n"]-per["humG"]["k"]]]
        rec["fisher_F_vs_G_p"]=round(float(fisher_exact(t)[1]),3)
    srcs=list(per)
    if len(srcs)>=2:
        tab=np.array([[per[s]["k"],per[s]["n"]-per[s]["k"]] for s in srcs])
        if (tab.sum(0)>0).all():
            rec["chi2_heterogeneity_p"]=round(float(chi2_contingency(tab,correction=False)[1]),3); rec["chi2_note"]="asymptotic; expected counts are small, treat as descriptive"
    pooled_k=sum(v["k"] for v in per.values()); pooled_n=sum(v["n"] for v in per.values())
    rec["pooled"]=dict(k=pooled_k,n=pooled_n,share_pct=round(100*pooled_k/pooled_n) if pooled_n else None,wilson=wil(pooled_k,pooled_n))
    rec["leave_one_out"]={s:dict(k=pooled_k-per[s]["k"],n=pooled_n-per[s]["n"],share_pct=round(100*(pooled_k-per[s]["k"])/(pooled_n-per[s]["n"])) if pooled_n-per[s]["n"] else None) for s in srcs if len(srcs)>1}
    out[f"{a}-{l}"]=rec
json.dump(out,open("audit/heterogeneity.json","w"),indent=1)
for k,v in out.items():
    print(k,{s:f"{p['k']}/{p['n']} ({p['share_pct']}%, {p['wilson']}) med {p['median']} dimer {p['dimer']}" for s,p in v["per_source"].items()},"| F-vs-G p",v.get("fisher_F_vs_G_p"),"| het p",v.get("chi2_heterogeneity_p"),"| pooled",v["pooled"]["share_pct"],v["pooled"]["wilson"])
