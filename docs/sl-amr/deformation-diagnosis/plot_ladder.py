#!/usr/bin/env python3
"""plot_ladder.py OUT.png: shape error (over the initial volume) of the interpolation arms: at T/2, at T of the reversed flow, and at T of
the path that is not retraced. Input: data/arms_*.log and data/rot_*.log of deform_proto.cpp."""
import glob,os,re,sys, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d=os.path.dirname(os.path.abspath(__file__))+"/data/"; R={}
for f in glob.glob(d+"arms_*.log")+glob.glob(d+"rot_*.log"):
    for l in open(f):
        m=re.match(r"(T/2|T  ) (\S+)\s+N=(\d+).*?shape/V0 (\S+)",l)
        if m: R[(m[1].strip(),m[2],int(m[3]))]=float(m[4])
arms=[("lsq","present fit","#257de0","-","o"),("tensor","27-point interpolant","#f47230","-","s"),("tensor+bf","27-point, corrected step","#f47230","--","s"),("lag5","5-point instrument","#666666",":","^")]
fig,axs=plt.subplots(1,3,figsize=(12.5,4.4),sharey=True)
for a,(t,s,ti) in zip(axs,(("T/2","","T/2, against the exact field"),("T","","T, reversed flow"),("T","-rot","T, path not retraced (frame A of [2])"))):
    for n,lab,c,ls,mk in arms:
        p=sorted((k[2],v) for k,v in R.items() if k[0]==t and k[1]==n+s)
        if p: a.loglog(*zip(*p),color=c,ls=ls,marker=mk,ms=7,lw=2,mec="white",label=lab)
    if s=="" and t=="T" or s: # plicRDF, arXiv:2611.30464, Table 6, over the volume of the sphere
        v=(1.053e-2,5.326e-3,1.917e-3,2.239e-4) if s else (7.952e-3,3.094e-3,6.996e-4,1.079e-4)
        a.loglog((32,64,128,256),[x/.0141372 for x in v],color="#191919",marker="D",ms=6,lw=1.5,mec="white",label="plicRDF (VOF), Table 6 of [2]")
    a.loglog([64,256],[.004,.004/16],color="#999999",lw=1); a.text(150,.0014,"order 2",color="#666666",fontsize=9)
    a.set_title(ti,fontsize=11); a.set_xlabel("cells per box length N"); a.set_xticks([32,64,128,256],["32","64","128","256"]); a.minorticks_off(); a.grid(alpha=.25)
    for q in ("top","right"): a.spines[q].set_visible(False)
axs[0].set_ylabel("shape error / initial volume"); h,l=axs[2].get_legend_handles_labels(); axs[0].legend(h,l,frameon=False,fontsize=9,loc="lower left")
fig.tight_layout(); fig.savefig(sys.argv[1],dpi=130)
