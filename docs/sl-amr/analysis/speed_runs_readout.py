import csv,glob,math,os,sys
W="/work/scratch/tm83tomy/"; F="leiaSemiLagrangianLevelSetTwoPhaseFoam.csv"
def rows(d):
    f=glob.glob(d+"/*_00000/"+F)
    if not f: return None
    out=[]; n=0
    for r in csv.DictReader(open(f[0])):
        if any(v in (None,'') for v in r.values()): continue
        try: out.append({k:float(v) for k,v in r.items() if v not in (None,"")})
        except ValueError: pass
    return out
def peaks(ts,x):
    p=[]
    for i in range(2,len(x)-2):
        if x[i]>=x[i-1] and x[i]>x[i+1] and x[i]>x[i-2] and x[i]>x[i+2]:
            a,b,c=x[i-1],x[i],x[i+1]; den=a-2*b+c
            s=0.5*(a-c)/den if den else 0; h=ts[i+1]-ts[i]
            t=ts[i]+s*h
            if not p or t-p[-1][0]>2.5e-3: p.append((t,b-0.25*(a-c)*s))
    return p
def osc(n,d):
    r=rows(d)
    if not r: print(n,"no csv"); return
    t=[q["TIME"] for q in r]; e=[q["kineticEnergy"] for q in r]; p=peaks(t,e)
    f=lambda i,j: math.log(p[i][1]/p[j][1])/(2*(p[j][0]-p[i][0])) if len(p)>j else float("nan")
    T=2*(p[5][0]-p[0][0])/5 if len(p)>5 else (2*(p[-1][0]-p[0][0])/(len(p)-1) if len(p)>1 else float("nan"))
    print(f"{n:26s} t_end {t[-1]*1e3:6.2f} ms rows {len(r):5d} peaks {len(p)} rate13 {f(0,2):6.3f} rate16 {f(0,5):6.3f} T {T*1e3:7.4f} ms vol {max(abs(q['phaseVolumeRelError']) for q in r):.2e} K1 {p[0][1] if p else 0:.4e}")
def stat(n,d):
    r=rows(d)
    if not r: print(n,"no csv"); return
    q=r[-1]; m=max(q2["maxMagUPrime"] for q2 in r[len(r)//2:])
    print(f"{n:26s} t_end {q['TIME']*1e3:6.2f} ms rows {len(r):5d} maxU end {q['maxMagUPrime']:.2e} 2nd half {m:.2e} l2 {q['l2MagUPrime']:.2e} vol {q['phaseVolumeRelError']:.2e} shapeL2 {q['zeroSetRadialL2']:.2e}")
def trans(n,d):
    r=rows(d)
    if not r: print(n,"no csv"); return
    q=r[-1]
    print(f"{n:26s} t_end {q['TIME']*1e3:6.2f} ms rows {len(r):5d} maxU' {q['maxMagUPrime']:.3e} l2U' {q['l2MagUPrime']:.3e} centroid {q['centroidError']:.3e} vol {q['phaseVolumeRelError']:.3e} shapeL2 {q['zeroSetRadialL2']:.3e} kErrL2 {q['kErrL2Band']:.3e}")
import subprocess
def clock(d):
    f=glob.glob(d+"/*_00000/log.leiaSemiL*")
    if not f: return ""
    t=subprocess.run(["tail","-c","20000",f[0]],capture_output=True,text=True).stdout
    c=[l for l in t.split("\n") if "ClockTime" in l]
    return (c[-1].split("ClockTime =")[1].strip() if c else "")+(" End" if "\nEnd" in t else " running")
N=sys.argv[1:] or ["60","80","104"]
for n in N:
  for tag,fn in (("Osc10",osc),("Stat",stat),("Trans",trans)):
    print("==",tag,"N",n)
    L=[("small step item 91",W+f"leia-ppv4/studies/slAmr/ppv4{tag}AmrN{n}"),("small step fixed tree",W+f"leia-line2/studies/slAmr/ppv4{tag}AmrN{n}")]
    for c in ("leia-line","leia-line2","leia-line3","leia-eff"):
        for a in ("SpeedDt2","SpeedDt4","SpeedDtB","SpeedOut2","SpeedOut1","SpeedDt4Out2","SpeedDtBOut2","SpeedDtBOut1","SpeedDtBOut2C1","SpeedDtBOut1C3","SpeedDtBOut1C4","Focal","Line"):
            L.append((a+" "+c[5:],W+f"{c}/studies/slAmr/ppv4{a}{tag}AmrN{n}"))
    for k,d in L:
        if os.path.isdir(d) and glob.glob(d+"/*_00000/"+F):
            try: print(f"{clock(d):18s}",end=" "); fn(k,d)
            except Exception as x: print(k,"error",x)
