"""Matched-reference MMFF94 strain for the saved best conformers (dog-frame design screen, hsd17b13_protac_candidates_3d.sdf).
strain_saved   = SDF property (E_constrained_min - Eref_unspecified_stereo, 40 free conformers, seed 11)
Here: re-read each conformer, assign stereo from its 3D coordinates (so glutarimide centre = the one the pose imposed), single-point MMFF energy,
and a free-conformer reference for THAT stereoisomer: n confs ETKDG x several seeds, MMFF-minimised; strain_matched = E_conf - min(E_free).
Also reports the reference for the three possible warhead/glutarimide stereo combinations to show the dependence."""
import sys,os,json,numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdForceFieldHelpers as FFH
from rdkit.Chem import rdCIPLabeler
sdf=sys.argv[1]; want=set(sys.argv[2].split(",")); nconf=int(sys.argv[3]); seeds=[int(x) for x in sys.argv[4].split(",")]; out=sys.argv[5]
def free_min(m,n,seed):
    mh=Chem.Mol(m); mh.RemoveAllConformers(); ps=AllChem.ETKDGv3(); ps.randomSeed=seed; ps.numThreads=0
    cids=list(AllChem.EmbedMultipleConfs(mh,n,ps)); props=FFH.MMFFGetMoleculeProperties(mh); es=[]
    for c in cids:
        ff=FFH.MMFFGetMoleculeForceField(mh,props,confId=c); ff.Initialize(); ff.Minimize(maxIts=5000); es.append(ff.CalcEnergy())
    return min(es) if es else None
res={}
for mol in Chem.SDMolSupplier(sdf,removeHs=False):
    nm=mol.GetProp("name")
    if nm not in want: continue
    saved=float(mol.GetProp("strain_kcal"))
    m=Chem.Mol(mol); Chem.AssignStereochemistryFrom3D(m)
    props=FFH.MMFFGetMoleculeProperties(m); ff=FFH.MMFFGetMoleculeForceField(m,props); E_conf=ff.CalcEnergy()
    rdCIPLabeler.AssignCIPLabels(m); cip={a.GetIdx():a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")}
    heavy=Chem.RemoveHs(m); smi=Chem.MolToSmiles(heavy)
    # reference for the same stereoisomer (stereo taken from the 3D conformer)
    ref_same=Chem.AddHs(Chem.MolFromSmiles(smi)); ref_same.RemoveAllConformers()
    refs=[free_min(ref_same,nconf,s) for s in seeds]
    # reference with the glutarimide centre unspecified (as in the original screen)
    uns=Chem.MolFromSmiles(smi); 
    patt=Chem.MolFromSmarts("O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1"); mt=uns.GetSubstructMatch(patt)
    for idx in mt:
        a=uns.GetAtomWithIdx(idx)
        if a.GetChiralTag()!=Chem.ChiralType.CHI_UNSPECIFIED and a.GetDegree()==3 and a.GetTotalNumHs()==1: a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    ref_un=Chem.AddHs(uns); refs_un=[free_min(ref_un,nconf,s) for s in seeds]
    res[nm]=dict(strain_saved=saved,E_conformer_singlepoint=round(E_conf,2),cip=cip,smiles=smi,
        Eref_same_stereo_by_seed=[round(r,2) for r in refs],Eref_same_stereo=round(min(refs),2),strain_matched=round(E_conf-min(refs),1),
        Eref_unspecified_by_seed=[round(r,2) for r in refs_un],Eref_unspecified=round(min(refs_un),2),strain_vs_unspecified=round(E_conf-min(refs_un),1))
    print(nm,{k:v for k,v in res[nm].items() if k not in ("smiles","cip")},flush=True)
json.dump(res,open(out,"w"),indent=1)
