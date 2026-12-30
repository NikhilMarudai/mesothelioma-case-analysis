"""Genome-browser-style view of chr9p21 in the tumour exome: read depth and allele fractions.
Inputs: results/cdkn2a-check/{w.cov,chr9q.cov,panel9.cov,panel9.genes,chr9_14_40Mb_snv.tsv}"""
import statistics as st, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
D="results/cdkn2a-check/"
panel={l.strip() for l in open(D+"panel9.genes")}
def load(f): return [(int(s),int(e),g,int(b)/(int(e)-int(s))) for c,s,e,g,b in (l.rstrip().split("\t") for l in open(f))]
w=load(D+"w.cov"); q=load(D+"chr9q.cov"); pq=load(D+"panel9.cov")
base=st.median(x[3] for x in q if not set(x[2].split(","))&panel)
pbase=st.median(x[3] for x in pq if x[0]>60e6)
ordx,ordy,px,py=[],[],[],[]
for s,e,g,d in w:
    m=(s+e)/2e6
    if set(g.split(","))&panel: px.append(m); py.append(d/pbase)
    elif not g.startswith("IFN"): ordx.append(m); ordy.append(d/base)   # interferon cluster: paralog mapping artefact
snv=[l.split("\t") for l in open(D+"chr9_14_40Mb_snv.tsv")]
sx=[int(a)/1e6 for a,b,c in snv if 0.05<float(b)<0.95]; sy=[float(b) for a,b,c in snv if 0.05<float(b)<0.95]
INK="#1f2933"; MUTE="#6b7280"; C1="#2a78c2"; C2="#d1642e"; SH="#f3e6d8"
fig,ax=plt.subplots(2,1,figsize=(11,6.2),sharex=True,gridspec_kw={"height_ratios":[1.15,1],"hspace":0.12})
for a in ax:
    a.axvspan(21.38,29.49,color=SH,zorder=0); a.spines[["top","right"]].set_visible(False)
    a.tick_params(colors=MUTE,labelsize=9); a.grid(axis="y",color="#e5e7eb",lw=0.6)
a=ax[0]
a.scatter(ordx,ordy,s=14,color=C1,alpha=.75,lw=0,label="Ordinary exome targets")
a.scatter(px,py,s=22,color=C2,alpha=.9,lw=0,marker="D",label="Deep-sequenced panel genes (own baseline)")
a.axhline(1,color=MUTE,lw=.8,ls="--"); a.axhline(0.2,color=MUTE,lw=.8,ls=":")
a.text(39.9,1.04,"two copies",ha="right",fontsize=8.5,color=INK,bbox=dict(fc="white",ec="none",pad=1.5,alpha=.9)); a.text(39.9,0.24,"normal cells only (≈20%)",ha="right",fontsize=8.5,color=INK,bbox=dict(fc="white",ec="none",pad=1.5,alpha=.9))
a.set_ylim(0,3); a.set_ylabel("Read depth ÷ two-copy depth",color=INK,fontsize=10)
for name,x,y in (("MTAP",21.83,0.17),("CDKN2A",21.97,1.62)):
    a.annotate(name,(x,y),xytext=(x-2.6,y+0.75),fontsize=9,color=INK,arrowprops=dict(arrowstyle="-",color=MUTE,lw=.7))
a.text(25.4,2.8,"Caris-called deletion, 21.4–29.5 Mb",ha="center",fontsize=9.5,color=INK)
a.legend(frameon=False,fontsize=8.5,loc="upper left")
a.set_title("Chromosome 9p in the tumour DNA: what the reads show",loc="left",fontsize=13,color=INK,pad=10)
b=ax[1]
b.scatter(sx,sy,s=11,color=C1,alpha=.7,lw=0)
b.axhline(.5,color=MUTE,lw=.8,ls="--"); b.set_ylim(0,1)
b.set_ylabel("Variant allele fraction",color=INK,fontsize=10); b.set_xlabel("Position on chromosome 9 (Mb, GRCh38)",color=INK,fontsize=10)
b.text(17.6,0.93,"both parental\ncopies kept",ha="center",va="top",fontsize=8.5,color=INK,bbox=dict(fc="white",ec="none",pad=1.5,alpha=.85))
b.text(25.4,0.93,"balanced: only normal-cell DNA left",ha="center",va="top",fontsize=8.5,color=INK,bbox=dict(fc="white",ec="none",pad=1.5,alpha=.85))
b.text(34.5,0.93,"split away from 50%:\none parental copy lost",ha="center",va="top",fontsize=8.5,color=INK,bbox=dict(fc="white",ec="none",pad=1.5,alpha=.85))
ax[1].set_xlim(14,40)
fig.savefig(D+"chr9p_browser_view.png",dpi=170,bbox_inches="tight",facecolor="white")
print(base,pbase,len(ordx),len(px),len(sx))
