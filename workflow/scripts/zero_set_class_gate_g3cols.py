import csv, glob, sys
def load(d): return list(csv.DictReader(open(glob.glob(d+"/*_0000*/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv")[0])))
cols=["kErrL2ForceFaces","kappaMeanForceFaces","l2MagUPrime","m2CosCoefficient","rhoMassResidualL1","m2SinCoefficient","centroidError","divPhiBandL2","rhoClipFraction"]
for nm,a,b in [("class serial vs np4","/leia/leia-amr-zs/studies/slAmr/qvGateZsSerialOsc","/leia/leia-amr-zs/studies/slAmr/qvGateZsNp4Osc"),
               ("base serial vs np4","/leia/leia-amr-qv/studies/slAmr/qvGateFcSerialBaseOsc","/leia/leia-amr-qv/studies/slAmr/qvGateTplOscAfter")]:
    A,B=load(a),load(b); print("==",nm,len(A),len(B),"rows")
    for c in cols:
        m=0; mabs=0; scale=0
        for x,y in zip(A,B):
            u,v=float(x[c]),float(y[c]); s=max(abs(u),abs(v),1e-300); m=max(m,abs(u-v)/s); mabs=max(mabs,abs(u-v)); scale=max(scale,abs(u))
        print(f"  {c:22s} max rel {m:.3e}  max abs {mabs:.3e}  (max |value| {scale:.3e})")
