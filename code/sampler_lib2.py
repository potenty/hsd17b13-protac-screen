
exec(open(os.path.join(os.environ["CS_WORKDIR"],".cache","sampler_lib.py")).read())
def boltz_frame(C):
    bz=atoms("/mnt/user-data/uploads/956f5a2c-boltz_peg2_model_0.cif")
    tbd=[a for a in bz if a["ch"]=="B" and a["g"]=="ATOM"]; lig=[a for a in bz if a["comp"]=="LIG1"]; pi=pom_info(lig)
    TX=np.array([a["xyz"] for a in tbd]); TCA=np.array([a["xyz"] for a in tbd if a["name"]=="CA"])
    cr=atoms(os.path.join(C,"9V0B.cif")); ca_cr={a["seq"]:a["xyz"] for a in cr if a["ch"]=="C" and a["name"]=="CA"}; ca_bz={a["seq"]:a["xyz"] for a in tbd if a["name"]=="CA"}
    com=[s for s in range(318,426) if s in ca_cr and (s-317) in ca_bz]
    R0,t0v=kabsch(np.array([ca_cr[s] for s in com]),np.array([ca_bz[s-317] for s in com]))
    keep=lambda a:a["g"]=="ATOM" and a["name"] in ("N","CA","C","O","CB") and ((a["ch"] in "ABDNRU") or (a["ch"]=="C" and a["seq"]<318))
    body=np.array([a["xyz"] for a in cr if keep(a)])@R0.T+t0v
    return dict(N0=pi["N0"],ulink=pi["ulink"],mob_full=np.vstack([TX,pi["pomX"]]),mob_coarse=np.vstack([TCA,pi["pomX"]]),body=body)
def system(C,pid,chain,kind):
    at=atoms(os.path.join(C,pid+".cif")); A=[a for a in at if a["ch"]==chain]; prot=[a for a in at if a["g"]=="ATOM"]
    tr=cKDTree(np.array([a["xyz"] for a in prot if a["ch"]==chain])); cnt=collections.Counter()
    for a in prot:
        if a["ch"]!=chain and tr.query(a["xyz"],distance_upper_bound=4.0)[0]<4.0: cnt[a["ch"]]+=1
    partner=cnt.most_common(1)[0][0]
    dim=[a for a in at if a["ch"] in (chain,partner) and a["comp"] not in ("HOH","SO4","CE1")]
    L=[a for a in A if a["g"]=="HETATM" and a["comp"]==kind]; lm,LXX=mol_from(L)
    if kind=="YYC":
        mt,_=gmatch(lm,"Cc1ccc(S(=O)(=O)c2ccccc2)cc1"); E=LXX[mt[0]]; ev=E-LXX[mt[1]]
    else:
        mt,_=gmatch(lm,"Fc1ccccc1OC"); ev=LXX[mt[0]]-LXX[mt[1]]; E=LXX[mt[1]]+ev/np.linalg.norm(ev)*1.5
    ev/=np.linalg.norm(ev)
    ca={(a["ch"],a["seq"]):a["xyz"] for a in dim if a["g"]=="ATOM" and a["name"]=="CA"}
    anc=np.array([v for (c,s),v in ca.items() if 2<=s<=30 or 259<=s<=288]); core=np.array([v for (c,s),v in ca.items() if 45<=s<=250])
    n=anc.mean(0)-core.mean(0); n/=np.linalg.norm(n)
    cA={a["seq"]:a["xyz"] for a in A if a["g"]=="ATOM" and a["name"]=="CA"}
    ancA=np.array([v for s,v in cA.items() if 2<=s<=30 or 259<=s<=288]); coreA=np.array([v for s,v in cA.items() if 45<=s<=250])
    nA=ancA.mean(0)-coreA.mean(0); nA/=np.linalg.norm(nA)
    return dict(E=E,ev=ev,tree=cKDTree(np.array([a["xyz"] for a in dim])),n=n,proj=anc@n,nA=nA,projA=ancA@nA)
def tilts(n,deg=20):
    a=np.cross(n,[1,0,0]); a=a/np.linalg.norm(a); b=np.cross(n,a)
    return [Rot.from_rotvec((np.cos(2*np.pi*k/6)*a+np.sin(2*np.pi*k/6)*b)*np.radians(deg)).apply(n) for k in range(6)]
def run(F,S,nb,thr,rng,ntr=150000,cone=70.0,smax=3000,keep=800):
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
    bodies=[]
    for k in fine:
        B=(F["body"]-F["N0"])@Rs[k].T+tgt[k]
        if not (S["tree"].query(B,distance_upper_bound=thr)[0]<thr).any():
            bodies.append(np.vstack([B,(F["mob_full"]-F["N0"])@Rs[k].T+tgt[k]]).astype(np.float32))
        if len(bodies)>=keep: break
    return nfine,bodies
