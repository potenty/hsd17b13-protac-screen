exec(open(os.path.join(os.environ["CS_WORKDIR"],".cache","sampler_lib3.py")).read())
from rdkit.Chem import AllChem, Descriptors, Crippen, rdMolDescriptors
from rdkit.Geometry import Point3D

WH_SMI="O=C(NCC1(O)CCC(COc2ccccc2F)CC1)c1ccc(O)c(F)c1"
POM_FRAG="Nc1cccc2c1C(=O)N(C1CCC(=O)NC1=O)C2=O"
POM_PAT=Chem.MolFromSmarts("O=C1CCC(N2C(=O)c3cccc(N)c3C2=O)C(=O)N1")
LINKERS={"alkyl5":"CCCCC","alkyl7":"CCCCCCC","peg5":"CCOCC","peg8":"CCOCCOCC","peg11":"CCOCCOCCOCC","peg14":"CCOCCOCCOCCOCC"}
# crystal atom name -> warhead SMILES atom index (from the ligand match printed earlier)
ATT={"F7":17,"C5":15,"C13":6,"C12":7,"C15":19}

def build_candidate(att_q,linker):
    base=Chem.MolFromSmiles(WH_SMI); rw=Chem.RWMol(base); n0=base.GetNumAtoms()
    a=rw.GetAtomWithIdx(att_q)
    if a.GetSymbol()=="F":
        a.SetAtomicNum(8); o=att_q
    else:
        o=rw.AddAtom(Chem.Atom(8)); rw.AddBond(att_q,o,Chem.BondType.SINGLE)
    d=rw.AddAtom(Chem.Atom(0)); rw.GetAtomWithIdx(d).SetAtomMapNum(1); rw.AddBond(o,d,Chem.BondType.SINGLE)
    m=rw.GetMol(); Chem.SanitizeMol(m)
    frag=Chem.MolFromSmiles("[*:1]"+LINKERS[linker]+POM_FRAG)
    full=Chem.molzip(m,frag); Chem.SanitizeMol(full)
    return full,n0

def props(mol):
    return dict(MW=round(Descriptors.MolWt(mol),1),cLogP=round(Crippen.MolLogP(mol),2),TPSA=round(rdMolDescriptors.CalcTPSA(mol),1),
                HBD=rdMolDescriptors.CalcNumHBD(mol),HBA=rdMolDescriptors.CalcNumHBA(mol),RotB=rdMolDescriptors.CalcNumRotatableBonds(mol),heavy=mol.GetNumHeavyAtoms())

def embed(full,wh_xyz_by_q,nconf,seed=7,threads=0):
    """wh_xyz_by_q: {query atom index: crystal xyz}. Warhead heavy atoms of `full` keep the indices of the SMILES."""
    mh=Chem.AddHs(full); cm={int(i):Point3D(*map(float,x)) for i,x in wh_xyz_by_q.items()}
    ps=AllChem.ETKDGv3(); ps.randomSeed=seed; ps.useRandomCoords=True; ps.numThreads=threads; ps.SetCoordMap(cm); ps.pruneRmsThresh=0.3
    cids=list(AllChem.EmbedMultipleConfs(mh,nconf,ps)); return mh,cids

def frame_full2(C):
    F=boltz_frame_full(C)
    bz=atoms("/mnt/user-data/uploads/956f5a2c-boltz_peg2_model_0.cif")
    tbd=[a for a in bz if a["ch"]=="B" and a["g"]=="ATOM"]; ca_bz={a["seq"]:a["xyz"] for a in tbd if a["name"]=="CA"}
    cr=atoms(os.path.join(C,"9V0B.cif")); ca_cr={a["seq"]:a["xyz"] for a in cr if a["ch"]=="C" and a["name"]=="CA"}
    com=[s for s in range(318,426) if s in ca_cr and (s-317) in ca_bz]
    R0,t0v=kabsch(np.array([ca_cr[s] for s in com]),np.array([ca_bz[s-317] for s in com]))
    sg=[a["xyz"] for a in cr if a["ch"]=="D" and a["comp"]=="CYS" and a["seq"]==85 and a["name"]=="SG"][0]
    F["E2SG"]=sg@R0.T+t0v
    lig=[a for a in bz if a["comp"]=="LIG1"]; pi=pom_info(lig); F["pom_frame"]=pi["pomX"]  # pattern order = POMS[0] atom order
    return F

def protein_tree(C,pid,chain):
    at=atoms(os.path.join(C,pid+".cif")); prot=[a for a in at if a["g"]=="ATOM"]
    tr=cKDTree(np.array([a["xyz"] for a in prot if a["ch"]==chain])); cnt=collections.Counter()
    for a in prot:
        if a["ch"]!=chain and tr.query(a["xyz"],distance_upper_bound=4.0)[0]<4.0: cnt[a["ch"]]+=1
    partner=cnt.most_common(1)[0][0]
    P=[a for a in at if a["ch"] in (chain,partner) and (a["g"]=="ATOM" or (a["g"]=="HETATM" and a["comp"]=="NAD"))]
    nz=[(a["ch"],a["seq"],a["xyz"]) for a in P if a["comp"]=="LYS" and a["name"]=="NZ"]
    return cKDTree(np.array([a["xyz"] for a in P])),nz
