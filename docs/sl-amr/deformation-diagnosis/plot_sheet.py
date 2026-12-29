#!/usr/bin/env python3
"""plot_sheet.py DIR OUT.png: section of the sheet at T/2, N = 128, prototype fields (deform_proto run ... save): exact phase and the
zero level of the present fit, the 27-point interpolant and the 5-point instrument, all from the same 128^3 cell values."""
import sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d,out=sys.argv[1:3]; N=128; S=512
fine=np.memmap(d+"/fine512.u8",dtype=np.uint8,mode="r").reshape(S,S,S); L=lambda a: np.fromfile(f"{d}/psi_{a}_{N}_half.f64").reshape(N,N,N)
x=(np.arange(N)+.5)/N; xf=(np.arange(S)+.5)/S
arms=[("lsq","present least-squares fit"),("tensor","27-point interpolant"),("lag5","5-point instrument (no candidate)")]
fig,axs=plt.subplots(2,3,figsize=(13.5,8.6),sharex=True)
for ax,k,yl in zip(axs,(50,65),((.42,.72),(.36,.62))):
    for a,(n,t) in zip(ax,arms):
        p=L(n)[:,k,:]                              # plane y = const: z against x
        a.contourf(xf,xf,np.asarray(fine[:,4*k+2,:]),levels=[127,256],colors=["#b9c6d6"])
        a.contour(x,x,p,levels=[0],colors=["#b3261e"],linewidths=1.6)
        a.set_title(f"{t}, y = {x[k]:.3f}",fontsize=11); a.set_xlim(.2,1); a.set_ylim(*yl); a.set_xlabel("x")
    ax[0].set_ylabel("z"); z0=yl[0]+.02; ax[0].plot([.23,.23],[z0,z0+4/N],color="k",lw=2); ax[0].text(.245,z0+.008,"4 cells",fontsize=9)
fig.suptitle("Deformation flow at T/2, N = 128: exact phase (grey) and computed interface (red); z is stretched",fontsize=12)
fig.tight_layout(); fig.savefig(out,dpi=120)
