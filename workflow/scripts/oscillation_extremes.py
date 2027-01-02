"""Extremes of the second mode of an oscillating droplet and the decay rate from a line through their logarithms.

Usage: oscillation_extremes.py <study folder> ...   One extreme for each half period (between two zero crossings of m2CosCoefficient).
Used for STATUS 11.59 item 44.
"""
import csv,math,sys,glob
for d in sys.argv[1:]:
    f=glob.glob(d+"/*_00000/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv")
    if not f: print(d,"no csv"); continue
    R=[]
    for r in csv.DictReader(open(f[0])):
        try: R.append((float(r["TIME"]),float(r["m2CosCoefficient"]),float(r["phaseVolume"]),float(r["zeroSetRadialL2"])))
        except (TypeError,ValueError): pass
    a=[(t,c) for t,c,_,_ in R]; Q=[a[0]]
    seg=[]; out=[]
    for t,c in a[1:]:
        if seg and seg[-1][1]*c<0: out.append(max(seg,key=lambda x:abs(x[1]))); seg=[]
        seg.append((t,c))
    P=[x for x in out if abs(x[1])>0.1*abs(a[0][1])]
    if P and P[0][0]<0.002: P=P[1:]
    P=[(a[0][0],a[0][1])]+P
    print(d.split("/")[-1],"t_end %.4f"%a[-1][0],"ratios",[round(abs(c/a[0][1]),3) for _,c in P],"ms",[round(t*1e3,2) for t,_ in P],"vol %+.3f %%"%(100*(R[-1][2]/R[0][2]-1)))
    for S,w in ((P,"with start"),(P[1:],"without start")):
        if len(S)<3: continue
        m=len(S);x=[t for t,_ in S];y=[math.log(abs(c)) for _,c in S];X=sum(x)/m;Y=sum(y)/m
        print("    decay",w,round(-sum((p-X)*(q-Y) for p,q in zip(x,y))/sum((p-X)**2 for p in x),2),"1/s")
