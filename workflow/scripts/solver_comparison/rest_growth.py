#!/usr/bin/env python3
"""The droplet at rest over a long time (STATUS.md 11.49 item 88): level, growth and end values from series.csv of droplet_metrics.py.

Usage (root of the harness tree): rest_growth.py [--csv DIR] <run name>...   the runs lie in runs/<run name>
Level: the mean of U over the period of mode 2 (8.2325 ms) that ends at the time. Growth: least-squares slope of the logarithm of
these means over the whole periods in the second half of the run, with the standard error of the slope for independent residuals.
--csv: rest_uMax.csv and rest_uL2.csv (run,t_ms,umax; every fifth snapshot), the input of workflow/scripts/plot_max_velocity.py."""
import csv, os, sys
import numpy as np
D = None
if sys.argv[1] == "--csv": D = sys.argv[2]; del sys.argv[1:3]
F = {k: open(os.path.join(D, "rest_%s.csv" % k), "w") for k in ("uMax", "uL2")} if D else {}
for f in F.values(): f.write("run,t_ms,umax\n")
T=8.2325e-3
for n in sys.argv[1:]:
    try: r=list(csv.DictReader(open("runs/%s/series.csv"%n)))
    except FileNotFoundError: continue
    c={k:np.array([float(x[k]) for x in r]) for k in r[0]}; t=c["t"]; e=round(t[-1],3)
    m=lambda k,a,b: c[k][(t>a+1e-9)&(t<=b+1e-6)].mean()
    for k, f in F.items(): f.writelines("%s,%.2f,%.3e\n" % (n, t[i]*1e3, c[k][i]) for i in range(5, len(t), 5))
    print("==",n,"end %.4f"%t[-1])
    for k in ("uL2","uMax"): print("  ",k,"mean over the period before:"," ".join("%d ms %.2e"%(x,m(k,x*1e-3-T,x*1e-3)) for x in (25,50,75,100,150,200) if x*1e-3<=e+1e-6), "| mean 1 ms before:"," ".join("%d:%.2e"%(x,m(k,(x-1)*1e-3,x*1e-3)) for x in (25,50,75,100) if x*1e-3<=e+1e-6))
    def fit(x,y):
        A=np.vstack([x,np.ones_like(x)]).T; p,res,_,_=np.linalg.lstsq(A,y,rcond=None); s=np.sqrt(((y-A@p)**2).sum()/(len(x)-2)/((x-x.mean())**2).sum()); return p[0],s
    q=t>=e/2-1e-9
    for k in ("uL2","uMax"):
        E=[e-i*T for i in range(int(e/2/T+1e-6))][::-1]; y=np.log([m(k,x-T,x) for x in E])
        print("  ",k,"slope over the second half: periods (%d) %.2f +- %.2f 1/s; all samples %.2f"%((len(E),)+fit(np.array(E),y)+(fit(t[q],np.log(c[k][q]))[0],)))
    print("   max L2 3-25 ms %.2e, second half %.2e; dp err end %.3e; drift end %.2e; centroid %.2e m; shape %.2e m"%(c["uL2"][(t>3e-3)&(t<=.025)].max(),c["uL2"][q].max(),abs(c["dp"][-1]/(2*0.07274/1e-3)-1),c["volDrift"][-1],c["centroid"][-1],c["shape"][-1]))
