#!/usr/bin/env python3
"""STATUS 11.49 items 66 and 67: the power of the curvature error on the recorded face flux, split into the smooth part
(l <= 4) and the rest, and the fit dk2 R = c0 + ca eps + cv deps/dt of its l = 2 moment (offset, stiffness error,
velocity-proportional part) with the rate that each part gives. Input: POWER lines of side_scaled_fit_test.py --phi.
Usage: curvature_error_power_decomposition.py t0 t1 power1.txt [power2.txt ...]   (budget CSV: the per-cell N = 80 run)"""
import csv, sys, numpy as np, collections
B="/home/tmaric/OpenFOAM/repos/leia-integration/docs/sl-amr/sl-amr-technical-report/data/tables/ke_budget_N80_cell.csv"
b=list(csv.DictReader(open(B))); tb=np.array([float(r["TIME"]) for r in b]); Q=np.array([float(r["Q20"]) for r in b]); V=np.array([float(r["Vw"]) for r in b]); Ek=np.array([float(r["Ek"]) for r in b])
R=(3*V/(4*np.pi))**(1/3); eps=5*Q/(4*np.pi*R**5); de=np.gradient(eps,tb)
d=collections.defaultdict(list)
for fn in sys.argv[3:]:
    for l in open(fn):
        if l.startswith("POWER"):
            f=l.split(); d[f[2]].append((float(f[1]),float(f[4]),float(f[6]),float(f[8]),float(f[10])))
t0,t1=float(sys.argv[1]),float(sys.argv[2])
tr=lambda t,y: np.sum(.5*(y[1:]+y[:-1])*np.diff(t))
print("window %.3f to %.3f ms; rates in 1/s, positive = a sink"%(t0*1e3,t1*1e3))
print("%-10s %4s %8s %8s %8s | %8s %8s %10s | %8s %8s %8s | %s"%("kind","n","total","smooth","rest","c0","stiff %","cv (s)","offset","stiffn.","velocity","rough"))
for k,v in d.items():
    a=np.array(sorted(v)); t=a[:,0]; m=(t>=t0-1e-9)&(t<=t1+1e-9); t=t[m]; a=a[m]
    if len(t)<5: continue
    e=np.interp(t,tb,eps); ed=np.interp(t,tb,de); ek=np.interp(t,tb,Ek); E=tr(t,ek)
    ok=np.abs(a[:,2])>0.05*np.max(np.abs(a[:,2]))
    dk2=a[ok,3]/a[ok,2]*4*e[ok]
    A=np.array([np.ones(ok.sum()),e[ok],ed[ok]]).T; p=np.linalg.lstsq(A,dk2,rcond=None)[0]
    Cc=np.interp(t,t[ok],a[ok,2]/(4*e[ok]))
    parts=[-tr(t,Cc*x)/(4*E) for x in (p[0]*np.ones_like(t), p[1]*e, p[2]*ed)]
    tot=-tr(t,a[:,1])/(4*E); sm=-tr(t,a[:,3])/(4*E)
    print("%-10s %4d %+8.2f %+8.2f %+8.2f | %+8.4f %+8.1f %+10.2e | %+8.2f %+8.2f %+8.2f | %.4f"%(k,len(t),tot,sm,tot-sm,p[0],25*p[1],p[2],parts[0],parts[1],parts[2],a[:,4].mean()))
