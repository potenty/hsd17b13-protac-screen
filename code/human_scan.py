import os,json,time,zlib,collections,numpy as np
from Bio import Align
from Bio.Align import substitution_matrices
wd=os.environ["CS_WORKDIR"]; C=os.path.join(wd,".cache")
exec(open(os.path.join(C,"sampler_lib3.py")).read())
_src=open(os.path.join(C,"sampler_lib2.py")).read(); _i0=_src.index("def system("); _i1=_src.index("def tilts(")
exec(_src[_i0:_i1].replace("return dict(E=E,","return dict(anc=anc,ancA=ancA,E=E,"))
OUT=os.path.join(C,"human_scan.json")
three={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M'}
def chainres(at,ch):
    d={}
    for x in at:
        if x["g"]=="ATOM" and x["ch"]==ch: d.setdefault(x["seq"],{"comp":x["comp"],"atoms":{}})["atoms"][x["name"]]=x["xyz"]
    return d
def kab(P,Q):
    pc,qc=P.mean(0),Q.mean(0); Hm=(P-pc).T@(Q-qc); U,S,Vt=np.linalg.svd(Hm); d=np.sign(np.linalg.det(Vt.T@U.T)); R=Vt.T@np.diag([1,1,d])@U.T; return R,qc-R@pc
def write_cif(path,rows):
    with open(path,"w") as f:
        f.write("data_x\nloop_\n"+"".join(f"_atom_site.{c}\n" for c in ["group_PDB","label_atom_id","label_comp_id","auth_asym_id","auth_seq_id","type_symbol","Cartn_x","Cartn_y","Cartn_z","pdbx_PDB_model_num"]))
        for a in rows: f.write(f"{a['g']} {a['name']} {a['comp']} {a['ch']} {a['seq']} {a['el']} {a['xyz'][0]:.3f} {a['xyz'][1]:.3f} {a['xyz'][2]:.3f} 1\n")
        f.write("#\n")
def human_frame_files(chains):
    dog=atoms(os.path.join(C,"8G89.cif")); hum=atoms(os.path.join(C,"8G9V.cif"))
    lig=[x for x in dog if x["g"]=="HETATM" and x["comp"]=="YXW" and x["ch"]=="A"]; lx=np.array([x["xyz"] for x in lig])
    D=chainres(dog,"A"); base=[x for x in hum if x["g"]=="ATOM" or x["comp"]=="NAD"]; made={}
    for ch in chains:
        H=chainres(hum,ch); kd=sorted(D); kh=sorted(H)
        sd="".join(three.get(D[k]["comp"],"X") for k in kd); sh="".join(three.get(H[k]["comp"],"X") for k in kh)
        al=Align.PairwiseAligner(); al.mode="global"; al.open_gap_score=-10; al.extend_gap_score=-0.5; al.substitution_matrix=substitution_matrices.load("BLOSUM62")
        aln=al.align(sd,sh)[0]; pairs=[]
        for (s1,e1),(s2,e2) in zip(*aln.aligned):
            for k in range(e1-s1): pairs.append((kd[s1+k],kh[s2+k]))
        pc=[(i,j) for i,j in pairs if "CA" in D[i]["atoms"] and "CA" in H[j]["atoms"]]
        P=np.array([D[i]["atoms"]["CA"] for i,j in pc]); Q=np.array([H[j]["atoms"]["CA"] for i,j in pc]); k=np.ones(len(P),bool)
        for _ in range(6): R,t=kab(P[k],Q[k]); dd=np.linalg.norm((P@R.T+t)-Q,axis=1); k=dd<3.0
        xl=lx@R.T+t; rows=list(base)+[dict(g="HETATM",name=l["name"],comp="YXW",ch=ch,seq=900,el=l["el"],xyz=xl[n]) for n,l in enumerate(lig)]
        pid=f"H8G9V_{ch}"; write_cif(os.path.join(C,pid+".cif"),rows); made[ch]=pid
    return made
def load_state(): return json.load(open(OUT)) if os.path.exists(OUT) else []
def scan(label,pid,chain,names,F,nbs=(10,13),ntr=100000):
    done=load_state(); have={(r["label"],r["atom"],r["nb"]) for r in done}
    S,cands=candidates(C,pid,chain,"YXW"); cd={c["atom"]:c for c in cands}
    n=S["n"]; tl=tilts(n); dirs=[n,S["nA"]]+tl
    planes=np.array([np.percentile(S["anc"]@n,25),np.percentile(S["ancA"]@S["nA"],25)]+[np.percentile(S["anc"]@t,25) for t in tl])
    for nm in names:
        for nb in nbs:
            if (label,nm,nb) in have: continue
            if nm not in cd:
                row=dict(label=label,atom=nm,nb=nb,note="not a candidate here (buried or geometry)")
            else:
                S2=dict(S); S2["E"]=cd[nm]["E"]; S2["ev"]=cd[nm]["ev"]
                rng=np.random.default_rng(zlib.crc32(f"{label}{nm}{nb}".encode()))
                nfine,out=run_dirs(F,S2,nb,2.6,rng,dirs,ntr=ntr); out=np.array(out)
                cnt=(out<=planes).sum(0) if len(out) else np.zeros(8,int)
                row=dict(label=label,atom=nm,nb=nb,burial=cd[nm]["burial"],fine=int(nfine),body_ok=int(len(out)),dimer=int(cnt[0]),chainA=int(cnt[1]),tilts=[int(v) for v in cnt[2:]],dirs=int((cnt>0).sum()))
            done=load_state(); done.append(row); json.dump(done,open(OUT,"w")); print(row,flush=True)
