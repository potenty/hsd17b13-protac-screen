
import os, time, collections, numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation as Rot
from rdkit import Chem
RAD={"C":0.76,"N":0.71,"O":0.66,"S":1.05,"F":0.57,"Cl":1.02,"Br":1.2}
def parse(path):
    L=open(path).read().split("\n"); i=next(k for k,l in enumerate(L) if l.startswith("_atom_site."))
    cols=[]
    while L[i].startswith("_atom_site."): cols.append(L[i].strip()[len("_atom_site."):]); i+=1
    rows=[]
    while i<len(L) and not L[i].startswith(("#","loop_")):
        if L[i].strip(): rows.append(L[i].split())
        i+=1
    return {k:j for j,k in enumerate(cols)}, rows
def atoms(path, model="1"):
    ci,rows=parse(path); out=[]
    for r in rows:
        if r[ci["pdbx_PDB_model_num"]]!=model or r[ci["type_symbol"]]=="H": continue
        s=r[ci["auth_seq_id"]]
        out.append(dict(g=r[ci["group_PDB"]], name=r[ci["label_atom_id"]].strip('"'), comp=r[ci["label_comp_id"]], ch=r[ci["auth_asym_id"]],
            seq=int(s) if s not in (".","?") else -1, el=r[ci["type_symbol"]].capitalize(),
            xyz=np.array([float(r[ci[k]]) for k in ("Cartn_x","Cartn_y","Cartn_z")])))
    return out
def mol_from(at):
    m=Chem.RWMol()
    for a in at: m.AddAtom(Chem.Atom(a["el"]))
    X=np.array([a["xyz"] for a in at])
    for i in range(len(at)):
        for j in range(i+1,len(at)):
            if np.linalg.norm(X[i]-X[j])<1.15*(RAD[at[i]["el"]]+RAD[at[j]["el"]]): m.AddBond(i,j,Chem.BondType.SINGLE)
    return m.GetMol(),X
def gmatch(mol,smi):
    ps=Chem.AdjustQueryParameters(); ps.makeBondsGeneric=True; ps.adjustDegree=False; ps.adjustDegreeFlags=Chem.AdjustQueryWhichFlags.ADJUST_IGNORENONE
    q=Chem.AdjustQueryProperties(Chem.MolFromSmiles(smi),ps); return mol.GetSubstructMatch(q), Chem.MolFromSmiles(smi)
def kabsch(P,Q):
    Pc,Qc=P.mean(0),Q.mean(0); H=(P-Pc).T@(Q-Qc); U,S,Vt=np.linalg.svd(H); d=np.sign(np.linalg.det(Vt.T@U.T))
    R=Vt.T@np.diag([1,1,d])@U.T; return R, Qc-R@Pc
POMS=["O=C1CCC(N2C(=O)c3cccc(N)c3C2=O)C(=O)N1","O=C1CCC(N2C(=O)c3cccc(O)c3C2=O)C(=O)N1"]
def pom_info(lig_atoms):
    lm,LX=mol_from(lig_atoms)
    for smi in POMS:
        mt,qm=gmatch(lm,smi)
        if mt and len(mt)==qm.GetNumAtoms():
            iN=mt[13]; nbr=[n.GetIdx() for n in lm.GetAtomWithIdx(iN).GetNeighbors() if n.GetIdx() not in mt]
            if not nbr: continue
            N0=LX[iN]; ul=LX[nbr[0]]-N0; ul/=np.linalg.norm(ul)
            return dict(lm=lm,LX=LX,mt=mt,iN=iN,N0=N0,ulink=ul,pomX=LX[list(mt)],nbr=nbr[0],atom=smi)
    return None
