# Methods: fig_workflow2.pdf
# 1. Schematic of the pipeline stages used in the paper (no data plotted); numbers in the boxes are the settings stated in Methods.
import os, pathlib
import matplotlib; import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
wd=os.environ["CS_WORKDIR"]; P=os.path.join(wd,"paper")
plt.rcParams.update({"font.family":"DejaVu Sans","pdf.fonttype":42})
steps=[("Inputs","Inhibitor pose,\nHSD17B13 dimer\n(8G9V, 8G89,\n8G93); CRL4-\nCRBN (9V0B)","#d9d9d9"),
("Sample","Random rigid\nCRL4-CRBN\nplacements;\ntether 1.25 Å\nper bond","#cfe0f1"),
("Filter","Clash cutoff\n2.6 Å; cytosolic\nside of plane;\n8 directions","#cfe0f1"),
("Stress-test","Seeds, plane\nshift, normal\ntilt, 11 crystal\ncopies (Fig. 2)","#f4d3d8"),
("Linker, reach","Explicit linker\nconformers\n(MMFF94); E2\nCys85 to Lys\nwithin 15 Å","#cfe0f1"),
("Controls","3 crystal\ndegraders;\n30 random\ndecoys (3.1)","#d9ead3")]
fig=plt.figure(figsize=(4.8,0.86)); ax=fig.add_axes([0.0,0.0,1,1]); ax.set_xlim(0,4.8); ax.set_ylim(0,0.86); ax.axis("off")
w=0.68; gap=(4.8-0.14-6*w)/5; x=0.13
for i,(h,b,c) in enumerate(steps):
    ax.add_patch(FancyBboxPatch((x,0.03),w,0.80,boxstyle="round,pad=0,rounding_size=0.03",fc="white",ec="#555555",lw=0.6))
    ax.add_patch(FancyBboxPatch((x,0.63),w,0.20,boxstyle="round,pad=0,rounding_size=0.03",fc=c,ec="#555555",lw=0.6))
    ax.text(x+w/2,0.73,h,ha="center",va="center",fontsize=6,fontweight="bold")
    ax.text(x+w/2,0.33,b,ha="center",va="center",fontsize=5.5,linespacing=1.15)
    if i<5: ax.add_patch(FancyArrowPatch((x+w+0.01,0.43),(x+w+gap-0.01,0.43),arrowstyle="-|>",mutation_scale=5,lw=0.6,color="#555555"))
    x+=w+gap
fig.text(0.0,0.86,"c",fontsize=7,fontweight="bold",va="top")
fig.savefig(os.path.join(P,"fig_workflow2.pdf")); fig.savefig(pathlib.Path(wd)/".cache"/"fig_workflow2.png",dpi=220); plt.close(fig)
