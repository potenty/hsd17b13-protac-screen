exec(open(os.path.join(os.environ["CS_WORKDIR"],".cache","sampler_lib2.py")).read())

def boltz_frame_full(C):
    """Same frame as boltz_frame, but the CRL4 body keeps ALL heavy atoms (not only N, CA, C, O, CB)."""
    bz=atoms("/mnt/user-data/uploads/956f5a2c-boltz_peg2_model_0.cif")
    tbd=[a for a in bz if a["ch"]=="B" and a["g"]=="ATOM"]; lig=[a for a in bz if a["comp"]=="LIG1"]; pi=pom_info(lig)
    TX=np.array([a["xyz"] for a in tbd]); TCA=np.array([a["xyz"] for a in tbd if a["name"]=="CA"])
    cr=atoms(os.path.join(C,"9V0B.cif")); ca_cr={a["seq"]:a["xyz"] for a in cr if a["ch"]=="C" and a["name"]=="CA"}; ca_bz={a["seq"]:a["xyz"] for a in tbd if a["name"]=="CA"}
    com=[s for s in range(318,426) if s in ca_cr and (s-317) in ca_bz]
    R0,t0v=kabsch(np.array([ca_cr[s] for s in com]),np.array([ca_bz[s-317] for s in com]))
    keep=lambda a:a["g"]=="ATOM" and ((a["ch"] in "ABDNRU") or (a["ch"]=="C" and a["seq"]<318))
    body=np.array([a["xyz"] for a in cr if keep(a)])@R0.T+t0v
    return dict(N0=pi["N0"],ulink=pi["ulink"],mob_full=np.vstack([TX,pi["pomX"]]),mob_coarse=np.vstack([TCA,pi["pomX"]]),body=body)

def run_dirs(F,S,nb,thr,rng,dirs,ntr=100000,cone=70.0,smax=3000,keep=800):
    """Like run(), but returns (nfine, per-body max projection along each membrane direction in dirs)."""
    reach=1.25*nb; E=S["E"]; ev=S["ev"]
    z=rng.uniform(np.cos(np.radians(cone)),1,ntr); ph=rng.uniform(0,2*np.pi,ntr)
    d=np.stack([np.sqrt(1-z**2)*np.cos(ph),np.sqrt(1-z**2)*np.sin(ph),z],1)
    a=np.cross([0,0,1.0],ev); a/=np.linalg.norm(a); d=d@Rot.from_rotvec(a*np.arccos(ev[2])).as_matrix().T
    r=(rng.uniform(2.5**3,reach**3,ntr))**(1/3); tgt=E+d*r[:,None]; Rs=Rot.random(ntr,random_state=int(rng.integers(1e9))).as_matrix()
    toE=E-tgt; toE/=np.linalg.norm(toE,axis=1)[:,None]; idx=np.where(((Rs@F["ulink"])*toE).sum(1)>0)[0]; surv=[]
    for s in range(0,len(idx),5000):
        b=idx[s:s+5000]; P=np.einsum("nij,mj->nmi",Rs[b],F["mob_coarse"]-F["N0"])+tgt[b][:,None,:]
        dist,_=S["tree"].query(P.reshape(-1,3),distance_upper_bound=thr+0.5); surv.extend(b[~(dist.reshape(len(b),-1)<thr+0.5).any(1)])
    fine=[k for k in surv if not (S["tree"].query((F["mob_full"]-F["N0"])@Rs[k].T+tgt[k],distance_upper_bound=thr)[0]<thr).any()]
    nfine=len(fine)
    if nfine>smax: fine=list(rng.choice(fine,smax,replace=False))
    D=np.array(dirs).T; out=[]
    for k in fine:
        B=(F["body"]-F["N0"])@Rs[k].T+tgt[k]
        if not (S["tree"].query(B,distance_upper_bound=thr)[0]<thr).any():
            M=(F["mob_full"]-F["N0"])@Rs[k].T+tgt[k]
            out.append((np.vstack([B,M])@D).max(0))
        if len(out)>=keep: break
    return nfine,out

def candidates(C,pid,chain,kind):
    at=atoms(os.path.join(C,pid+".cif")); A=[a for a in at if a["ch"]==chain]; L=[a for a in A if a["g"]=="HETATM" and a["comp"]==kind]
    lm,X=mol_from(L); S=system(C,pid,chain,kind)
    allp=np.array([a["xyz"] for a in at if (a["g"]=="ATOM") or (a["g"]=="HETATM" and a["comp"]=="NAD")]); ptree=cKDTree(allp); out=[]
    for i,a in enumerate(L):
        nbrs=[n.GetIdx() for n in lm.GetAtomWithIdx(i).GetNeighbors()]
        if a["el"] not in ("C","N","O","F"): continue
        if len(nbrs)==1: vec=X[i]-X[nbrs[0]]; E=X[i].copy()
        elif len(nbrs)==2:
            u1=X[nbrs[0]]-X[i]; u2=X[nbrs[1]]-X[i]; u1/=np.linalg.norm(u1); u2/=np.linalg.norm(u2)
            if np.degrees(np.arccos(np.clip(u1@u2,-1,1)))<105: continue
            if a["el"] not in ("C","N"): continue
            vec=-(u1+u2); E=None
        else: continue
        vec=vec/np.linalg.norm(vec)
        if E is None: E=X[i]+1.5*vec
        mind=ptree.query(E)[0]; burial=len(ptree.query_ball_point(E,8.0))
        if mind>=3.0: out.append(dict(atom=a["name"],E=E,ev=vec,burial=burial,mind=float(mind),deg=len(nbrs)))
    return S,sorted(out,key=lambda d:d["burial"])
