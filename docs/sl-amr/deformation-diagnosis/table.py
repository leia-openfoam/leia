#!/usr/bin/env python3
"""table.py LOG...: ladder of every arm of deform_proto.cpp, with orders and ratios to the present step (lsq)."""
import re,sys,math
R={}
for f in sys.argv[1:]:
    for l in open(f):
        m=re.match(r"(T/2|T  ) (\S+)\s+N=(\d+).*?shape/Vref (\S+) .*?volErr/Vref (\S+) .*?L1 (\S+) L2 (\S+) h",l)
        if m:
            t=re.search(r"TRUE fractions, /V0: num (\S+)",l); n=re.search(r"num (\S+) exact",l)
            R[(m[2],m[1].strip(),int(m[3]))]=(float(m[4]),float(m[5]),float(t[1]) if t else None,float(m[6]))
arms=[]; [arms.append(k[0]) for k in R if k[0] not in arms and k[0]!="exact"]
Ns=sorted({k[2] for k in R})
for T in ("T/2","T"):
    print(T,"arm | shape vs exact field, N=",Ns,"| orders | ratio to lsq | volume | "+("shape vs TRUE" if T=="T/2" else ""))
    for a in arms:
        v=[R.get((a,T,N)) for N in Ns]; s=[x[0] if x else float('nan') for x in v]
        o=[math.log2(p/q) for p,q in zip(s,s[1:])]; b=[R[("lsq",T,N)][0] if ("lsq",T,N) in R else float('nan') for N in Ns]
        print(f"{a:8s}"," ".join(f"{x:.4f}" for x in s),"|"," ".join(f"{x:.2f}" for x in o),"|"," ".join(f"{x/y:.2f}" for x,y in zip(s,b)),"|"," ".join(f"{x[1]:+.4f}" if x else "-" for x in v),"|"," ".join(f"{x[2]:.4f}" for x in v if x and x[2]))
