#!/usr/bin/env python3
"""Circular NB-ARC clade figure with outgroup rings.
Usage: fig_clades_outgroups_circular.py PARTITION_DIR CLADE_CONSERVATION.tsv CLADE_GENES.tsv OUT_PREFIX ROOT CLADE_MATRIX.tsv INGROUP.txt [STATUS.tsv]
Same figure as 03_fig_core_clades_circular_45.py, plus, between the species ring and the gene bars:
  - six thin rings, one per outgroup (nearest to Lamiaceae innermost): filled if EPA-ng placed
    outgroup NB-ARC domains in the clade (CLADE_MATRIX.tsv from build_clade_matrix.py; Clade18_* summed);
  - one status ring: clade shared with outgroups / Lamiaceae only / outgroups only.
    Without STATUS.tsv the status is provisional (presence in any outgroup); with STATUS.tsv
    (columns clade, status) it is taken from the gain/loss reconstruction.
"""
import csv, numpy as np, matplotlib, pandas as pd
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib import cm
from Bio import Phylo
import sys, collections; F=sys.argv[1].rstrip("/")+"/"; CONS=sys.argv[2]; GENES=sys.argv[3]; OUT=sys.argv[4]
ROOT=sys.argv[5] if len(sys.argv)>5 else "midpoint"  # "midpoint" or a clade id to use as outgroup, e.g. Clade18
MATRIX=sys.argv[6]; INGROUP=sys.argv[7]; STATUS=sys.argv[8] if len(sys.argv)>8 else None
OGS=["Paulownia_tomentosa","Erythranthe_guttata","Sesamum_indicum","Antirrhinum_majus","Olea_europaea","Solanum_lycopersicum"]  # nearest to Lamiaceae first (BUSCO species tree)
OGAB=["Pau","Ery","Ses","Ant","Ole","Sol"]
mat=pd.read_csv(MATRIX,sep="\t").set_index("clade")
mat.index=[c.split("_")[0] for c in mat.index]; mat=mat.groupby(level=0).sum()   # Clade18_RNL/TNL/other -> Clade18
ing=[l.strip() for l in open(INGROUP) if l.strip()]
lam_n=mat[ing].sum(axis=1); og_n=mat[OGS]
if STATUS:
    status=pd.read_csv(STATUS,sep="\t").set_index("clade")["status"].to_dict()
else:
    status={c:("shared" if lam_n[c]>0 and og_n.loc[c].sum()>0 else "lam_only" if lam_n[c]>0 else "og_only" if og_n.loc[c].sum()>0 else "none") for c in mat.index}
t=Phylo.read(F+"refs_collapsed.treefile","newick"); (t.root_at_midpoint() if ROOT=="midpoint" else t.root_with_outgroup({"name":ROOT})); t.ladderize()
info={r["clade_id"]:r for r in csv.DictReader(open(F+"refs_clade_info.csv"))}
# Paraleonurus japonicus is excluded from the paper but still has leaves in the reference tree: drop them from the composition
EXCL=collections.Counter()
for line in open(F+"refs_clade_members.tsv"):
    f=line.split()
    if len(f)>=2 and "Paraleonurus" in f[1]: EXCL[f[0]]+=1
for cid,k in EXCL.items():
    if cid in info: info[cid]["n_lamiaceae"]=str(max(0,int(info[cid]["n_lamiaceae"])-k))
print(f"excluded {sum(EXCL.values())} Paraleonurus leaves from the composition ring ({len(EXCL)} clades)")
cons=pd.read_csv(CONS,sep="\t").set_index("clade")
exp=pd.read_csv(GENES,sep="\t").set_index("clade")
COL=dict(lam="#0F8F7E",ath="#4D4D4D",cnl="#0072B2",tnl="#D17A00",rnl="#7A5195")
INK="#222"; MUTED="#6b6b6b"; BG="#fcfcfb"
NOTE={"Clade18":"ADR1/NRG1","Clade59":"ZAR1 refs","Clade10":"RPP13","Clade06":"MLA","Clade11":"RPS2/RPS5","Clade14":"Ptr1","Clade27":"R3a/I2","Clade25":"Mi-1/Prf","Clade57":"NRC1-4","Clade71":"NRC0"}
leaves=t.get_terminals(); N=len(leaves)
GAP=0.14; step=(2*np.pi-GAP)/N
th={l:GAP/2+step*(i+0.5) for i,l in enumerate(leaves)}
for c in t.get_nonterminals(order="postorder"):
    th[c]=np.mean([th[k] for k in c.clades])
x={t.root:0}
for c in t.get_nonterminals(order="preorder"):
    for k in c.clades: x[k]=x[c]+(k.branch_length or 0)
xm=max(x[l] for l in leaves); RT=0.36
r=lambda n: RT*x[n]/xm
def core(cid): return cid in cons.index and cons.loc[cid,"n_species"]>=35 and cons.loc[cid,"copies_per_species"]<=3
def stable(cid): return core(cid) and cons.loc[cid,"median_copies"]<=1   # single-copy-like core (tier 1); other core clades = widespread, locally expanded (tier 2)
fig=plt.figure(figsize=(12.5,12.5),facecolor=BG)
ax=fig.add_axes([0.0,0.06,1.0,0.88],projection="polar",facecolor=BG)
ax.set_theta_zero_location("N"); ax.set_theta_direction(-1); ax.set_ylim(0,0.83); ax.axis("off")
R1a,R1b=0.40,0.455   # composition ring
R2a,R2b=0.465,0.505  # species ring
RO=0.515; OW=0.009   # outgroup rings (6 x OW)
RSa=RO+6*OW+0.006; RSb=RSa+0.016   # status ring
R3a=RSb+0.010; R3max=0.11 # genes bars
RL=R3a+R3max+0.015
# core wedges
for l in leaves:
    if core(l.name):
        ax.bar(th[l],RL-R1a+0.115,width=step,bottom=R1a-0.005,color="#CBD2D9" if stable(l.name) else "#ECEEF1",zorder=0,linewidth=0)
# tree
for c in t.get_nonterminals():
    a=[th[k] for k in c.clades]; rr=r(c)
    ax.plot(np.linspace(min(a),max(a),60),[rr]*60,c="#555",lw=.7,zorder=2)
    for k in c.clades: ax.plot([th[k]]*2,[rr,r(k)],c="#555",lw=.7,zorder=2)
spcm=plt.get_cmap("Greys")
for l in leaves:
    cid=l.name; ri=info[cid]; T=th[l]
    ax.plot([T]*2,[r(l),R1a-0.004],c="#cfcfcf",lw=.35,ls=":",zorder=1)
    rc=ri["ref_classes"]; rcd=dict(p.split(":") for p in rc.split(";")) if rc else {}
    parts=[("lam",int(ri["n_lamiaceae"])),("ath",int(ri["n_arabidopsis"])),("cnl",int(rcd.get("CNL",0))),("tnl",int(rcd.get("TNL",0))),("rnl",int(rcd.get("RNL",0)))]
    tot=sum(n for _,n in parts); bot=R1a
    for k,n in parts:
        if n:
            h=(R1b-R1a)*n/tot
            ax.bar(T,h,width=step*0.88,bottom=bot,color=COL[k],linewidth=0,zorder=3); bot+=h
    if cid in cons.index:
        ns=cons.loc[cid,"n_species"]
        ax.bar(T,R2b-R2a,width=step*0.88,bottom=R2a,color=spcm(0.12+0.88*ns/45),linewidth=0,zorder=3)
        g=exp.loc[cid,"lamiaceae_genes_expanded"]
        h=R3max*np.log10(g+1)/np.log10(900)
        ax.bar(T,h,width=step*0.6,bottom=R3a,color="#222" if core(cid) else "#8a8a8a",linewidth=0,zorder=3)
    else:
        ax.bar(T,R2b-R2a,width=step*0.88,bottom=R2a,color="none",edgecolor="#d5d5d5",linewidth=.4,zorder=3)
    OGC="#C2447C"   # paper palette A: NLR magenta
    for k,sp in enumerate(OGS):
        n=int(og_n.loc[cid,sp]) if cid in og_n.index else 0
        ax.bar(T,OW*0.82,width=step*0.88,bottom=RO+k*OW,color=OGC if n else "none",
               edgecolor="none" if n else "#e2e2e2",linewidth=.3,zorder=3)
    stt=status.get(cid,"none")
    if stt=="shared":   ax.bar(T,RSb-RSa,width=step*0.88,bottom=RSa,color="#6B6B6B",linewidth=0,zorder=3)
    elif stt=="lam_stem": ax.bar(T,RSb-RSa,width=step*0.88,bottom=RSa,color="#085F54",linewidth=0,zorder=3)
    elif stt in ("lam_within","lam_only"): ax.bar(T,RSb-RSa,width=step*0.88,bottom=RSa,color="white",edgecolor=COL["lam"],linewidth=.6,zorder=3)
    elif stt=="og_only":  ax.bar(T,RSb-RSa,width=step*0.88,bottom=RSa,color="white",edgecolor="#8a8a8a",hatch="//////",linewidth=.4,zorder=3)
    deg=np.degrees(T); rot=90-deg; left=np.sin(T)<0
    if left: rot+=180
    lab=cid.replace("Clade","C")+(f"  {NOTE[cid]}" if cid in NOTE else "")
    if left: lab=(f"{NOTE[cid]}  " if cid in NOTE else "")+cid.replace("Clade","C")
    ax.text(T,RL,lab,rotation=rot,rotation_mode="anchor",ha="right" if left else "left",va="center",fontsize=6.3,
            fontweight="bold" if core(cid) else "normal",color=INK,zorder=4)
# guide rings for gene scale
for g in (10,100,900):
    rr=R3a+R3max*np.log10(g+1)/np.log10(900)
    ax.plot(np.linspace(GAP/2,2*np.pi-GAP/2,200),[rr]*200,c="#bbb",lw=.4,ls="--",zorder=1)
    ax.text(GAP/2*0.5,rr,str(g),fontsize=5.5,color=MUTED,ha="center",va="center",rotation=0)
for k,ab in enumerate(OGAB):
    ax.text(GAP/2*0.5,RO+k*OW+OW*0.41,ab,fontsize=4.6,color=MUTED,ha="center",va="center",style="italic")
fig.suptitle("NB-ARC clades of Lamiaceae and the outgroup NLRs placed in them"+("" if STATUS else " (test)"),fontsize=12,y=0.975)
_ax=[a for a in fig.axes if getattr(a,"name","")=="polar"] or [max(fig.axes,key=lambda a:a.get_position().width)]
_p=_ax[0].get_position(); _w,_h=_p.width*0.88,_p.height*0.88
_ax[0].set_position([_p.x0+(_p.width-_w)/2,_p.y0+(_p.height-_h)/2+0.045,_w,_h])
H=[Patch(color=COL["lam"],label="Lamiaceae"),Patch(color=COL["ath"],label="Arabidopsis"),Patch(color=COL["cnl"],label="reference CNL"),Patch(color=COL["tnl"],label="reference TNL"),Patch(color=COL["rnl"],label="reference RNL"),Patch(color="#CBD2D9",label="core, single-copy-like (median 1)"),Patch(facecolor="#ECEEF1",edgecolor="#9AA3AD",linewidth=.6,label="core, widespread, locally expanded"),
   Patch(color="#C2447C",label="outgroup NLRs placed in clade"),
   Patch(facecolor="#6B6B6B",label="shared with outgroups (older than Lamiaceae)"),
   Patch(facecolor="#085F54",label="gained on the Lamiaceae stem")]+([Patch(facecolor="white",edgecolor=COL["lam"],label="gained within Lamiaceae")] if STATUS else [Patch(facecolor="white",edgecolor=COL["lam"],label="Lamiaceae only")])+[
   Patch(facecolor="white",edgecolor="#8a8a8a",hatch="//////",label="outgroups only")]
fig.legend(handles=H,loc="lower center",bbox_to_anchor=(0.5,0.098),ncol=6,fontsize=7.6,frameon=False)
if ROOT=="midpoint":
    rootline="Root: midpoint (display only); the 85-clade partition and the core clades do not depend on it."
else:
    rootline="Display root: stem of "+ROOT.replace("Clade","C")+" (ADR1/RNL clade, with the outgroup sequence). Outgroup analyses place the root in the C18 + outgroup region;\nthe exact branch is unresolved, and the 85-clade partition and the core clades do not depend on it."
stline=("Status from Dollo parsimony on the ASTRAL-Pro species tree of 51 species (each clade gained once, at the common ancestor of the species carrying it)." if STATUS else "Status provisional: presence in Lamiaceae and/or any outgroup (no tree-based reconstruction yet).")
fig.text(0.5,0.008,"Rings, inside to outside: composition of tree leaves per clade (share of leaves); Lamiaceae species present (grey scale, 1–45);\n"
         "outgroups with NLRs placed in the clade by EPA-ng (Pau Paulownia, Ery Erythranthe, Ses Sesamum, Ant Antirrhinum, Ole Olea, Sol Solanum; nearest to Lamiaceae innermost);\n"
         "clade status; Lamiaceae genes per clade (log scale, bars). "+stline+"\n"
         "Shaded clades = conserved core (≥35 of 45 species and ≤3 genes/species on average); darker = median 1 copy per species.\n"
         "cd-hit (85%) representatives with clusters expanded to genes. "+rootline,
         ha="center",va="bottom",fontsize=6.8,color=MUTED,linespacing=1.5)
cax=fig.add_axes([0.80,0.945,0.15,0.012]); sm=cm.ScalarMappable(cmap=spcm,norm=plt.Normalize(1,45)); cb=fig.colorbar(sm,cax=cax,orientation="horizontal"); cb.ax.tick_params(labelsize=6,length=2); cb.set_label("Lamiaceae species (of 45)",fontsize=6.5,labelpad=1)
fig.savefig(f"{OUT}.png",dpi=200,facecolor=BG)
from collections import Counter
print("status counts:", dict(Counter(status.get(l.name,"none") for l in leaves)))
print("ok")
