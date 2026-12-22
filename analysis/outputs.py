from Bio.SeqUtils.ProtParam import ProteinAnalysis
from collections import Counter
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, csv, seqs

S, BB = seqs.SEQS, seqs.BACKBONE
NAT = dict(A=8.25,R=5.53,N=4.06,D=5.45,C=1.38,Q=3.93,E=6.75,G=7.07,H=2.27,I=5.96,
           L=9.66,K=5.84,M=2.42,F=3.86,P=4.70,S=6.56,T=5.34,W=1.08,Y=2.92,V=6.87)

# ---- supplementary table ----
with open("supp_table_S1_biophysical.csv","w",newline="") as f:
    wr=csv.writer(f)
    wr.writerow(["design","backbone","length_aa","MW_kDa","pI","GRAVY",
                 "ext_coeff_M-1cm-1","A280_1gL","Trp","Tyr","Cys","Asp_Glu","Lys_Arg","net_charge"])
    for name in sorted(S, key=lambda k:(BB[k],k)):
        s=S[name]; p=ProteinAnalysis(s); mw=p.molecular_weight()
        eps=5500*s.count("W")+1490*s.count("Y")+125*s.count("C")
        neg=s.count("D")+s.count("E"); pos=s.count("K")+s.count("R")
        wr.writerow([name,BB[name],len(s),round(mw/1000,2),round(p.isoelectric_point(),2),
                     round(p.gravy(),2),eps,round(eps/mw,3),s.count("W"),s.count("Y"),
                     s.count("C"),neg,pos,pos-neg])
print("wrote supp_table_S1_biophysical.csv")

# ---- composition figure: diverging log2 enrichment ----
allseq="".join(S.values()); tot=len(allseq); c=Counter(allseq)
NV,BR,GY,INK,INK2,GRID="#14485C","#9E1B5F","#C3C8CD","#231F20","#6E6E6E","#E6E9EC"
plt.rcParams.update({"font.family":"Liberation Sans","font.size":13,"text.color":INK,
 "axes.labelcolor":INK,"axes.edgecolor":"#CFD4D9","axes.labelsize":13,
 "xtick.color":INK2,"ytick.color":INK2,"xtick.labelsize":12,"ytick.labelsize":12.5,
 "axes.spines.top":False,"axes.spines.right":False,"axes.spines.left":False,
 "figure.facecolor":"white","axes.facecolor":"white","savefig.facecolor":"white"})

vals=[]
for aa in NAT:
    d=100*c[aa]/tot
    vals.append((aa,d,NAT[aa], np.log2(d/NAT[aa]) if d>0 else None))
vals.sort(key=lambda x:(x[3] is None, x[3] if x[3] is not None else 0))

fig,ax=plt.subplots(figsize=(7.2,6.4))
ys=list(range(len(vals)))
for y,(aa,d,n,lr) in zip(ys,vals):
    if lr is None:
        ax.barh([y],[-2.2],height=.68,color=BR,alpha=.30,zorder=3)
        ax.text(-1.1,y,"absent",va="center",ha="center",fontsize=12,color="white",style="italic")
    else:
        ax.barh([y],[lr],height=.68,color=NV if lr>0 else BR,zorder=3)
        off=.06 if lr>0 else -.06
        ax.text(lr+off,y,f"{d:.1f}%",va="center",ha="left" if lr>0 else "right",
                fontsize=11.5,color=INK)
ax.axvline(0,color=INK2,lw=1.3,zorder=4)
ax.set_yticks(ys); ax.set_yticklabels([v[0] for v in vals],fontsize=13)
ax.set_xlabel("log$_2$ (designed frequency / Swiss-Prot average)")
ax.set_xlim(-2.6,2.0); ax.set_ylim(-.8,len(vals)-.2)
ax.grid(axis="x",color=GRID,lw=.9); ax.set_axisbelow(True)
ax.tick_params(axis="y",length=0)
ax.text(1.72,len(vals)-1.3,"enriched",ha="right",fontsize=12.5,color=NV,fontweight="bold")
ax.text(-2.45,1.3,"depleted",ha="left",fontsize=12.5,color=BR,fontweight="bold")
fig.savefig("composition.png",dpi=240,bbox_inches="tight",pad_inches=.1)
print("wrote composition.png")
