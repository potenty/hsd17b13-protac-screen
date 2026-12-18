# Methods: fig_exit_scan2.pdf
# 1. Exit-scan placements of the CRL4-CRBN body (100,000 random trials per atom and tether length, clash cutoff 2.6 A, seed 2026) are re-scored against eight membrane directions, each with its own plane (25th percentile of the anchor C-alpha projections on that direction).
# 2. Panels a and b count surviving placements per exit atom, tether length (bonds) and direction (dimer-based, chain A alone, six 20-degree tilts t0 to t5).
# 3. Panel c moves every plane by the shift on the x axis (positive = more permissive) and plots the share of clash-free placements that survive, for the dimer direction and for any of the eight directions, in two independent runs (solid seed 2026, dashed seed 31).
# 5. Panel e: exit scan repeated on 8 compound 2 copies and 3 compound 1 copies (60,000 trials, own plane per direction; primary 8G9V chain A 100,000): share of clash-free placements surviving any of 8 directions (filled) or the dimer direction (open); labels give tests with no survivor over tests (data: validation/copy_replicate_summary.json).
# 4. Panel d tilts the dimer normal by 0 to 90 degrees (6 azimuths at 20 degrees, 12 at the other angles) and plots the mean share over azimuths with the min-max range.
import glob as _glob, os, pathlib, json
import numpy as np
_plugins = os.environ.get("CS_PLUGINS") or (os.environ["CS_WORKDIR"].rpartition("/claude-science-work/")[0] if os.environ.get("CS_WORKDIR") else os.environ.get("HOME", "")) + "/.claude/plugins/synced/*"
try:
    _helper_files = [f for g in ("", "~g*") for f in _glob.glob(_plugins + "/claude-science" + g + "/skills/sci-core-figure-style/kernel.py") if os.path.isfile(f) and os.access(f, os.R_OK) and (_plugins == os.environ.get("CS_PLUGINS") or os.name == "posix" and all(not s.st_mode & (0o22 if s.st_gid else 2) and s.st_uid in (0, os.getuid()) for s in map(os.stat, [f, *list(pathlib.Path(f).parents)[:8]])))]
    exec(pathlib.Path(max(_helper_files, key=os.path.getctime) if len({f.rpartition("/claude-science")[0] for f in _helper_files}) == 1 else "/helpers-not-found").read_text(encoding="utf-8"))
except OSError:
    print("figure helpers not loaded")
    apply_figure_style = lambda **k: None
    set_frame = panel_letter = goodness_arrow = lambda *a, **k: None
    panel_crops = lambda *a, **k: {}
    render_check = lambda *a, **k: dict.fromkeys(("overlaps", "outside", "cut", "small", "on_data"), ())
import matplotlib; import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from matplotlib.gridspec import GridSpec
wd=os.environ["CS_WORKDIR"]; P=os.path.join(wd,"paper"); V=os.path.join(wd,"validation")
apply_figure_style(sizes=(7,6.5,6))
A=json.load(open(os.path.join(V,"membrane_analysis.json")))
clab=["dimer","chain A","t0","t1","t2","t3","t4","t5"]
def mat(kind):
    rows=sorted(A["exit_proj_seed2026"][f"{kind}|consistent"],key=lambda r:(r["burial"],r["atom"],r["nb"]))
    atoms=[]
    for r in rows:
        if r["atom"] not in atoms: atoms.append(r["atom"])
    T={(r["atom"],r["nb"]):np.array(r["per_dir"]) for r in rows}
    return atoms,np.array([np.maximum(T[(a,10)],T[(a,13)]) for a in atoms]),[(T[(a,10)],T[(a,13)]) for a in atoms],len(rows)
la,Ma,Ta,na=mat("YYC"); lb,Mb,Tb,nbn=mat("YXW"); vmax=max(Ma.max(),Mb.max()); norm=PowerNorm(0.5,vmin=0,vmax=vmax)
fig=plt.figure(figsize=(4.8,3.45)); gs=GridSpec(1,2,figure=fig,width_ratios=[0.78,1.3],wspace=0.3,left=0.085,right=0.99,top=0.93,bottom=0.6)
axs=[fig.add_subplot(gs[0,0]),fig.add_subplot(gs[0,1])]
nz_a=int(sum(1 for t in Ta for x in t if x.sum()==0)); nz_b=int(sum(1 for t in Tb for x in t if x.sum()>0))
for ax,(lab,M,T,tt) in zip(axs,[(la,Ma,Ta,f"Compound 2: {nz_a} of {na} tests\nhave no survivor"),(lb,Mb,Tb,f"Compound 1: {nz_b} of {nbn} tests\nhave survivors")]):
    im=ax.imshow(M,cmap="Blues",norm=norm,aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            ax.text(j,i,f"{T[i][0][j]}/{T[i][1][j]}",ha="center",va="center",fontsize=5.5,color="white" if norm(M[i,j])>0.55 else "#1a1a1a")
    ax.set_xticks(range(8)); ax.set_xticklabels(clab,rotation=60,ha="right"); ax.set_yticks(range(len(lab))); ax.set_yticklabels(lab,fontsize=5.5)
    ax.set_title(tt+" (cells: 10/13 bonds)" if False else tt,loc="left",fontsize=6.5,pad=3); set_frame(ax,"none"); ax.tick_params(length=0)
panel_letter(axs[0],"a",dx=-0.3,dy=1.0); panel_letter(axs[1],"b",dx=-0.1,dy=1.0)
# c: plane shift
axc=fig.add_axes([0.095,0.125,0.21,0.31]); shifts=[-10,-5,0,5,10,15]
def share(seed,kind,sel,key):
    out=[]
    for d in shifts:
        rows=[r for r in A[seed][f"{kind}|shift{d:+d}"] if sel is None or r["atom"] in sel]; tot=sum(r["body_ok"] for r in rows)
        out.append(100*(sum(r["per_dir"][0] for r in rows) if key=="dimer" else sum(r["any_dir"] for r in rows))/tot)
    return out
cols={"YYC":"#b2182b","YXW":"#2166ac"}
for kind,sel,nm in (("YYC",None,"Compound 2"),("YXW",("F7","C5","C13"),"Compound 1 (F7, C5, C13)")):
    for seed,ls in (("exit_proj_seed2026","-"),("exit_proj_seed31","--")):
        axc.plot(shifts,share(seed,kind,sel,"any"),ls,color=cols[kind],lw=1.0,marker="o",ms=2.2,label=None)
        axc.plot(shifts,share(seed,kind,sel,"dimer"),ls,color=cols[kind],lw=1.0,alpha=0.55,marker="s",ms=2.0)
axc.set_xlabel("Plane shift (Å)"); axc.set_ylabel("Surviving placements (%)"); axc.set_xticks(shifts); axc.set_ylim(-1.5,50); set_frame(axc,"open")
axc.text(15.3,49,"any direction",color="#2166ac",fontsize=5.8,ha="right",va="center"); axc.text(15.3,13.5,"dimer direction",color="#2166ac",alpha=0.8,fontsize=5.8,ha="right",va="bottom"); axc.text(15.3,-5.5,"compound 2",color="#b2182b",fontsize=5.8,ha="right",va="center"); axc.set_ylim(-9,53)
panel_letter(axc,"c",dx=-0.5,dy=1.02)
# d: tilt angle
axd=fig.add_axes([0.40,0.125,0.19,0.31]); z=np.load(os.path.join(V,"exit_proj_seed2026_ext.npz"),allow_pickle=True); meta=json.loads(str(z["meta"]))
def tilt_curve(kind,sel):
    D=z[f"{kind}|dirs"]; anc=z[f"{kind}|anc"]; ancA=z[f"{kind}|ancA"]; pl=np.array([np.percentile(anc@D[0],25),np.percentile(ancA@D[1],25)]+[np.percentile(anc@d,25) for d in D[2:]])
    tot=0; surv=np.zeros(len(D))
    for m in meta:
        if m["ligand"]!=kind or (sel and m["atom"] not in sel): continue
        M=z[f"{kind}|{m['atom']}|{m['nb']}"]; tot+=len(M); surv+=(M<=pl).sum(0) if len(M) else 0
    r=100*surv/tot; ang=[0,20,10,30,40,60,90]; v={0:[r[0]],20:list(r[2:8])}; k=8
    for a in (10,30,40,60,90): v[a]=list(r[k:k+12]); k+=12
    xs=sorted(v); return xs,[np.mean(v[a]) for a in xs],[np.min(v[a]) for a in xs],[np.max(v[a]) for a in xs]
for kind,sel in (("YYC",None),("YXW",("F7","C5","C13"))):
    xs,m_,lo,hi=tilt_curve(kind,sel); axd.fill_between(xs,lo,hi,color=cols[kind],alpha=0.18,lw=0); axd.plot(xs,m_,color=cols[kind],lw=1.0,marker="o",ms=2.2)
axd.set_xlabel("Tilt of dimer-based normal (°)"); axd.set_ylabel("Surviving (%)"); axd.set_xticks([0,20,40,60,90]); set_frame(axd,"open")
axd.text(60,70,"compound 1",color="#2166ac",fontsize=5.8,ha="right"); axd.text(88,17,"compound 2",color="#b2182b",fontsize=5.8,ha="right")
panel_letter(axd,"d",dx=-0.5,dy=1.02)
# e: replication across crystallographic copies
axe=fig.add_axes([0.785,0.125,0.195,0.31]); S=json.load(open(os.path.join(V,"copy_replicate_summary.json")))
def nm(k):
    p=k.split(":"); return {"8G9V":"8G9V ","8G89":"8G89 ","8G93":"8G93 "}[p[0]]+p[1]
rows=sorted([(k,v) for k,v in S.items() if v["kind"]=="YYC"],key=lambda kv:kv[1]["share_any"])+sorted([(k,v) for k,v in S.items() if v["kind"]=="YXW"],key=lambda kv:kv[1]["share_any"])
y=np.arange(len(rows))[::-1]
for yi,(k,v) in zip(y,rows):
    c=cols[v["kind"]]
    axe.plot([v["share_dimer"],v["share_any"]],[yi,yi],color=c,lw=0.7,alpha=0.5)
    axe.plot(v["share_any"],yi,"o",color=c,ms=3.0)
    axe.plot(v["share_dimer"],yi,"s",mfc="white",mec=c,ms=2.6,mew=0.8)
axe.set_yticks(y); axe.set_yticklabels([f"{nm(k)}  {v['nosurv']}/{v['tests']}" for k,v in rows],fontsize=5.5)
axe.axhline(len(rows)-8-0.5 if False else 2.5,color="#999999",lw=0.5,ls=":")
axe.set_xlabel("Surviving placements (%)"); axe.set_xlim(-1,24); axe.set_ylim(-0.7,len(rows)-0.3); set_frame(axe,"open")
axe.text(23.5,1.5,"compound 1",color="#2166ac",fontsize=5.8,ha="right",va="center"); axe.text(23.5,8.6,"compound 2",color="#b2182b",fontsize=5.8,ha="right",va="center")
axe.plot([],[],"o",color="#555555",ms=3,label="any direction"); axe.plot([],[],"s",mfc="white",mec="#555555",ms=2.6,label="dimer direction")
axe.legend(loc="center right",fontsize=5.5,handletextpad=0.2,borderaxespad=0.1,bbox_to_anchor=(1.0,0.5),frameon=False)
panel_letter(axe,"e",dx=-0.97,dy=1.02)
fig.savefig(os.path.join(P,"fig_exit_scan2.pdf")); scratch=pathlib.Path(wd)/".cache"; fig.savefig(scratch/"fig_exit_scan2.png",dpi=200)
found=render_check(fig,final_width_in=4.8,min_pt=5.5); print({k:v for k,v in found.items() if v} or "nothing found"); plt.close(fig)
