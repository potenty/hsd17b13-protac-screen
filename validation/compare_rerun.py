"""Compare re-run rows with the saved rows (same seeds): exact match of strain and lysine-distance profile, then recount with the consistent planes."""
import json,sys,math,numpy as np
C=".cache/"
saved={("humF","C5","peg8"):"scan2_humF.json",("humG","C5","peg8"):"scan2_humG.json",("dog","C5","peg8"):"scan_dog.json",
       ("humF","F7","peg11"):"scan_humF.json",("humG","F7","peg11"):"scan_humG.json",("dog","F7","peg11"):"scan_dog.json"}
def wil(k,n,z=1.96):
    p=k/n; d=1+z*z/n; c=(p+z*z/(2*n))/d; h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d; return [round(100*(c-h)),round(100*(c+h))]
out={}
for f in ("validation/rerun_lead_C5peg8.json","validation/rerun_fb_F7peg11.json"):
    for r in json.load(open(f)):
        key=(r["label"],r["attach"],r["linker"]); sv=[x for x in json.load(open(C+saved[key])) if (x["label"],x["attach"],x["linker"])==key][0]
        a=sv["rows"]; b=[x for x in r["rows"] if x["keep_old"]]; c=[x for x in r["rows"] if x["keep_new"]]
        exact=sum(1 for x,y in zip(a,b) if x["lys"]==y["lys"] and x["strain"]==y["strain"] and x["dirs"]==y["dirs_old"])
        same_n=len(a)==len(b)
        mn=lambda rows:[min(x["lys"].values()) for x in rows]
        k_old=sum(m<=15 for m in mn(a)); k_new=sum(m<=15 for m in mn(c))
        out[f"{key[0]}-{key[1]}-{key[2]}"]=dict(rigid_saved=sv["rigid_poses"],rigid_rerun=r["rigid_poses"],kept_saved=sv["kept"],kept_rerun=r["kept"],tried_saved=sv["tried"],tried_rerun=r["tried"],
            final_saved=len(a),final_rerun_oldplanes=len(b),rows_identical=f"{exact}/{len(a)}",final_rerun_consistent=len(c),
            k15_saved=k_old,k15_consistent=k_new,wilson_consistent=wil(k_new,len(c)) if c else None,
            dimer_saved=sum(x["dirs"][0]=="1" for x in a),dimer_consistent=sum(x["dirs"][0]=="1" for x in c),
            strain_min_saved=min(x["strain"] for x in a),strain_min_consistent=min(x["strain"] for x in c) if c else None,
            reach_rows_dropped=[x["lys"] and round(min(x["lys"].values()),1) for x in b if not x["keep_new"]],
            reach_rows_added=[round(min(x["lys"].values()),1) for x in c if not x["keep_old"]])
        print(key,out[f"{key[0]}-{key[1]}-{key[2]}"])
json.dump(out,open("validation/rerun_comparison.json","w"),indent=1)
