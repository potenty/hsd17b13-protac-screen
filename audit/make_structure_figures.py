"""Draws Fig. 1 (warheads) and Fig. 5 (design gallery) with crystal cyclohexane stereo, attachment labels,
and MW / cLogP / formula recomputed by RDKit from the drawn molecules. Run from the project root (needs RDKit, matplotlib, Pillow)."""
import os, io, json
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Crippen, rdMolDescriptors, rdCIPLabeler, inchi
from rdkit.Chem.Draw import rdMolDraw2D
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.patches as mp
from PIL import Image, ImageChops
WH_ST="O=C(NC[C@]1(O)CC[C@H](COc2ccccc2F)CC1)c1ccc(O)c(F)c1"   # PDB ligand YXW; stereo checked against RCSB definition and 8G89/8G93 coordinates
POM_FRAG="Nc1cccc2c1C(=O)N(C1CCC(=O)NC1=O)C2=O"
ATT={"F7":17,"C5":15,"C13":6,"C12":7,"C15":19}
LK={"peg5":"CCOCC","peg8":"CCOCCOCC","peg11":"CCOCCOCCOCC","peg14":"CCOCCOCCOCCOCC","peg17":"CCOCCOCCOCCOCCOCC"}
def build(att,lk):
    base=Chem.MolFromSmiles(WH_ST); rw=Chem.RWMol(base); a=rw.GetAtomWithIdx(ATT[att])
    if a.GetSymbol()=="F": a.SetAtomicNum(8); o=ATT[att]
    else: o=rw.AddAtom(Chem.Atom(8)); rw.AddBond(ATT[att],o,Chem.BondType.SINGLE)
    for i in range(rw.GetNumAtoms()): rw.GetAtomWithIdx(i).SetIntProp("grp",0)
    rw.GetAtomWithIdx(o).SetIntProp("grp",1)
    d=rw.AddAtom(Chem.Atom(0)); rw.GetAtomWithIdx(d).SetAtomMapNum(1); rw.AddBond(o,d,Chem.BondType.SINGLE)
    m=rw.GetMol(); Chem.SanitizeMol(m)
    frag=Chem.MolFromSmiles("[*:1]"+LK[lk]+POM_FRAG)
    pm=set(frag.GetSubstructMatch(Chem.MolFromSmarts("O=C1CCC(N2C(=O)c3cccc(N)c3C2=O)C(=O)N1")))
    for a_ in frag.GetAtoms(): a_.SetIntProp("grp",2 if a_.GetIdx() in pm else 1)
    full=Chem.molzip(m,frag); Chem.SanitizeMol(full); return full
def attach_o(full):
    for a in full.GetAtoms():
        if a.GetSymbol()=="O" and a.GetIntProp("grp")==1 and any(n.GetIntProp("grp")==0 for n in a.GetNeighbors()): return a.GetIdx()
cols={0:(0.40,0.76,0.74),1:(0.93,0.78,0.30),2:(0.96,0.55,0.45)}
def crop(im,pad=8):
    bb=ImageChops.difference(im,Image.new("RGB",im.size,(255,255,255))).getbbox()
    return im.crop((max(bb[0]-pad,0),max(bb[1]-pad,0),min(bb[2]+pad,im.size[0]),min(bb[3]+pad,im.size[1]))),bb
def render(mol,notes,size=(1800,1000),hlr=0.28):
    m=Chem.Mol(mol); AllChem.Compute2DCoords(m)
    for i,t in notes.items(): m.GetAtomWithIdx(i).SetProp("atomNote",t)
    d=rdMolDraw2D.MolDraw2DCairo(*size); o=d.drawOptions(); o.bondLineWidth=3; o.baseFontSize=0.8; o.annotationFontScale=0.9
    o.setBackgroundColour((1,1,1,1)); o.padding=0.03
    hl={a.GetIdx():cols[a.GetIntProp("grp")] for a in m.GetAtoms()}
    d.DrawMolecule(m,highlightAtoms=list(hl),highlightAtomColors=hl,highlightBonds=[],highlightAtomRadii={i:hlr for i in hl}); d.FinishDrawing()
    return crop(Image.open(io.BytesIO(d.GetDrawingText())).convert("RGB"))[0]
def gallery(outpdf,outpng,outjson):
    panels=[("C5","peg8","a  C5-PEG8 (working lead)"),("F7","peg11","b  F7-PEG11 (fallback)"),("C12","peg11","c  C12-PEG11"),("C13","peg11","d  C13-PEG11")]
    info={}; fig,axs=plt.subplots(2,2,figsize=(7.2,5.2),gridspec_kw={"hspace":0.10,"wspace":0.04})
    for ax,(at,lk,t) in zip(axs.ravel(),panels):
        full=build(at,lk); ao=attach_o(full); mm=Chem.Mol(full); rdCIPLabeler.AssignCIPLabels(mm)
        cip=[(a.GetIdx(),a.GetProp("_CIPCode")) for a in mm.GetAtoms() if a.HasProp("_CIPCode")]
        clean=Chem.Mol(full)
        for a in clean.GetAtoms(): a.ClearProp("grp")
        mw=Descriptors.MolWt(full); lp=Crippen.MolLogP(full)
        info[f"{at}-{lk}"]=dict(smiles_crystal_cyclohexane_stereo_glutarimide_unspecified=Chem.MolToSmiles(clean),formula=rdMolDescriptors.CalcMolFormula(full),
            MW=round(mw,1),cLogP=round(lp,2),CIP_assigned_atoms=cip,n_unspecified_stereocentres=len(Chem.FindMolChiralCenters(full,includeUnassigned=True,useLegacyImplementation=False))-len(cip))
        ax.imshow(render(full,{ao:at})); ax.axis("off"); ax.set_title(f"{t}, MW {mw:.1f}, cLogP {lp:.2f}",fontsize=7.5,loc="left",pad=2)
    fig.legend(handles=[mp.Patch(color=cols[0],label="compound 1 warhead"),mp.Patch(color=cols[1],label="ether O (labelled with its carbon) and PEG linker"),mp.Patch(color=cols[2],label="pomalidomide")],loc="lower center",ncol=3,fontsize=7.5,frameon=False)
    fig.subplots_adjust(left=0.01,right=0.99,top=0.95,bottom=0.06)
    # Methods:
    # 1. Each design = crystal-stereo compound 1 warhead (YXW; cyclohexane (1r,4r) checked against the RCSB definition and 8G89/8G93 coordinates), an ether O at the named atom, the linker string, 4-amino-pomalidomide.
    # 2. Atoms coloured by fragment; the attachment ether O carries its carbon label. Glutarimide and any new ether-bearing ring stereocentre (C12, C13) are left unspecified in the drawing.
    # 3. MW (RDKit MolWt) and cLogP (Crippen) recomputed from the drawn molecules.
    fig.savefig(outpdf); fig.savefig(outpng,dpi=110); plt.close(fig); json.dump(info,open(outjson,"w"),indent=1); return info
def warheads(outpdf,outpng):
    def r1(mol,hl,col,size=(1000,800)):
        m=Chem.Mol(mol); AllChem.Compute2DCoords(m)
        d=rdMolDraw2D.MolDraw2DCairo(*size); o=d.drawOptions(); o.bondLineWidth=3; o.baseFontSize=0.8; o.setBackgroundColour((1,1,1,1)); o.padding=0.05
        d.DrawMolecule(m,highlightAtoms=hl,highlightAtomColors={i:col for i in hl},highlightBonds=[],highlightAtomRadii={i:0.42 for i in hl}); d.FinishDrawing()
        pts={i:d.GetDrawCoords(i) for i in hl}; im=Image.open(io.BytesIO(d.GetDrawingText())).convert("RGB"); c,bb=crop(im,30)
        return c,{i:(p.x-max(bb[0]-30,0),p.y-max(bb[1]-30,0)) for i,p in pts.items()}
    c1=Chem.MolFromSmiles(WH_ST); mm=Chem.Mol(c1); rdCIPLabeler.AssignCIPLabels(mm)
    print("YXW drawn CIP:",[(a.GetIdx(),a.GetProp("_CIPCode")) for a in mm.GetAtoms() if a.HasProp("_CIPCode")],inchi.MolToInchiKey(c1))
    yyc=Chem.MolFromSmiles("OC(=O)c1ccc(NS(=O)(=O)c2cc(C)cc(S(=O)(=O)c3ccc(C)cc3)c2C)cc1")
    ex=[yyc.GetSubstructMatch(Chem.MolFromSmarts("[CH3]c1ccc(S(=O)(=O))cc1"))[0]]
    im1,p1=r1(c1,list(ATT.values()),cols[0]); im2,p2=r1(yyc,ex,cols[2])
    fig,ax=plt.subplots(1,2,figsize=(7.2,2.7),gridspec_kw={"width_ratios":[im2.size[0],im1.size[0]],"wspace":0.08})
    for a,im in zip(ax,[im2,im1]): a.imshow(im); a.axis("off")
    off={"F7":(0,-1),"C5":(1,-0.2),"C13":(0,1),"C12":(0.2,1),"C15":(0,-1)}
    for k,i in ATT.items():
        x,y=p1[i]; dx,dy=off[k]; ax[1].annotate(k,(x,y),xytext=(x+dx*55,y+dy*55),fontsize=8,color="#0b5c58",ha="center",va="center",fontweight="bold",arrowprops=dict(arrowstyle="-",color="#0b5c58",lw=0.6))
    x,y=p2[ex[0]]; ax[0].annotate("original exit",(x,y),xytext=(x-40,y-95),fontsize=8,color="#a63a22",ha="center",fontweight="bold",arrowprops=dict(arrowstyle="-",color="#a63a22",lw=0.6))
    ax[0].set_title("a  Compound 2 series (human 8G9V, ligand YYC)",fontsize=8,loc="left",pad=12)
    ax[1].set_title("b  Compound 1 (dog 8G89, 8G93, ligand YXW)",fontsize=8,loc="left",pad=12)
    # Methods:
    # 1. Both ligands drawn from SMILES; YXW carries its crystal cyclohexane stereo (checked against the PDB ligand definition and 8G89/8G93 coordinates).
    # 2. Marked atoms are the tested attachment atoms (b) and the original linker exit (a).
    fig.savefig(outpdf,bbox_inches="tight"); fig.savefig(outpng,dpi=130,bbox_inches="tight"); plt.close(fig)
if __name__=="__main__":
    os.makedirs("audit",exist_ok=True)
    print(json.dumps(gallery("paper/fig_gallery.pdf",".cache/fig_gallery_prev.png","audit/design_structures_recomputed.json"),indent=0)[:200])
    warheads("paper/fig_warheads.pdf",".cache/fig_warheads_prev.png")
