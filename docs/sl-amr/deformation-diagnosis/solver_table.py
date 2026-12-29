#!/usr/bin/env python3
"""solver_table.py STUDY_DIR [...]: shape and signed volume error at T/2 and T of the kinematic solver runs dfmDeformation and
dfmShear, the ratio to the present scheme and the order. T/2 and T are the row nearest to half and the last row of the CSV."""
import csv, glob, json, math, os, sys
rows={}
for sd in sys.argv[1:]:
    for case in sorted(glob.glob(sd+"/*_0*/")):
        f=case+"leiaSemiLagrangeLevelSetFoam.csv"
        if not os.path.exists(f): continue
        p=json.load(open(case+"case_params.json")); p=p.get("tokens",p); p={k.upper():v for k,v in p.items()}
        r=[x for x in csv.DictReader(open(f)) if None not in x.values()]; 
        if len(r)<3: continue
        te=float(r[-1]["TIME"]); h=min(r,key=lambda x:abs(float(x["TIME"])-te/2))
        arm=(str(p.get("SL_RECONSTRUCTION")),str(p.get("SL_SCHEME",p.get("POINT_VALUE_SCHEME","?"))))
        rows[(os.path.basename(sd.rstrip("/")),arm,int(p["N_CELLS"]))]=[float(x[c]) for x in (h,r[-1]) for c in ("E_GEOM_ALPHA_REL","E_VOL_ALPHA_SIGNED_REL")]+[te,float(r[-1]["ELAPSED_CLOCK_TIME"])]
for st,arm in sorted({k[:2] for k in rows}):
    ns=sorted(k[2] for k in rows if k[:2]==(st,arm)); ref=[a for a in {k[1] for k in rows} if a[0]=="cubicLatticeWallTensorInteriorStart" and "BackAndForth" not in a[1]]
    v=[rows[(st,arm,n)] for n in ns]; print(st,*arm,"N",ns,"t_end %.3g"%v[0][4])
    for c,name in ((0,"shape T/2"),(1,"volume T/2"),(2,"shape T"),(3,"volume T"),(5,"wall s")):
        o=[math.log(abs(a[c]/b[c]))/math.log(m/n) if a[c]*b[c] else float("nan") for a,b,n,m in zip(v,v[1:],ns,ns[1:])] if c!=5 else []
        q=[abs(rows[(st,arm,n)][c]/rows[(st,ref[0],n)][c]) for n in ns if ref and (st,ref[0],n) in rows and rows[(st,ref[0],n)][c]]
        print("   %-10s"%name," ".join("%+.4e"%x[c] for x in v),"| order"," ".join("%.2f"%x for x in o),"| ratio"," ".join("%.2f"%x for x in q))
