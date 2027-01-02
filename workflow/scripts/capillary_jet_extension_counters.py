#!/usr/bin/env python3
"""Counters of the velocity extension (log of the solver) over time beside r_min/h and the number of pieces of the capillary jet.

    capillary_jet_extension_counters.py <case directory> <step in t/T> <step for 11.5 < t/T < 14> <N>

Needs jetHistory.csv (capillary_jet_table.py). For every step the largest count of its outer iterations."""
import re,sys,csv,glob
d=sys.argv[1]+"/"; T=0.08944271910
H=list(csv.DictReader(open(d+"jetHistory.csv")))
sol={round(float(r["TIME"]),9):r for r in csv.DictReader(open(d+"leiaSemiLagrangianLevelSetTwoPhaseFoam.csv"))}
t=0; rows={}
for l in open(glob.glob(d+"log.leiaSemi*")[0]):
    m=re.match(r"Time = ([\d.e-]+)",l)
    if m: t=float(m.group(1)); continue
    if l.startswith("closestPointTrace:") and "band cells" in l:
        g=lambda p:int(re.search(r"(\d+) "+p,l).group(1))
        q=[g("without a point"),g("at a patch"),g("at a critical"),g("without a quadratic"),g("trapped"),g("at the limit"),g("points not found"),g("minima of")]
        rows.setdefault(t,{})["c"]=[max(a,b) for a,b in zip(q,rows.get(t,{}).get("c",q))]
    if l.startswith("forceConjugate:"):
        m=re.search(r"(\d+) support cells, (\d+) without a point; fits of degree 2, 1, 0, none: (\d+) (\d+) (\d+) (\d+)",l)
        q=list(map(int,m.groups())); rows.setdefault(t,{})["f"]=[q[0]]+[max(a,b) for a,b in zip(q[1:],rows.get(t,{}).get("f",q)[1:])]
print("t/T r_min/h pieces off gas dV% maxU | without: total patch critical noFit trapped limit notFound minima | support, without point, fit degree 2 1 0 none")
last=-9
for t in sorted(rows):
    s=t/T; step=float(sys.argv[2])
    if s-last<(step if not 11.5<s<14 else float(sys.argv[3])): continue
    last=s; h=min(H,key=lambda r:abs(float(r["TIME"])-t)); v=min(sol,key=lambda k:abs(k-t))
    print("%6.2f %5.2f %s %s %s %+.3f %8.3f |"%(s,float(h["R_MIN"])*int(sys.argv[4]),h["N_PIECES"],h["N_OFF_AXIS"],h["N_GAS_PIECES"],100*(float(sol[v]["phaseVolume"])/float(sol[min(sol)]["phaseVolume"])-1),float(sol[v]["maxMagU"])),*rows[t].get("c",[]),"|",*rows[t].get("f",[]))
