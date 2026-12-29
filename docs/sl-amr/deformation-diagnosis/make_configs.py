#!/usr/bin/env python3
"""Writes the configs dfm* of the deformation diagnosis from existing configs of the one method; only the transport changes.
  LSQ  = present: cubicLatticeWallTensorInteriorStart + pointValue      T = cubicLatticeTensorInterpolant + pointValue
  TB   = cubicLatticeTensorInterpolant + pointValueBackAndForth"""
import os,re
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..","..","config","slAmr"); P="cubicLatticeWallTensorInteriorStart"; Q="cubicLatticeTensorInterpolant"; BF="pointValueBackAndForth"
KIN="""# WRITTEN BY docs/sl-amr/deformation-diagnosis/make_configs.py (2026-12-29). Transport with the 27-point interpolant (T) and with the
# back-and-forth step on it (TB), against the present step (LSQ), same commit and binaries. Uniform mesh, quadratic psi, CFL 0.3.
"""
HD={
"dfmDeformation":KIN+"""# PREDICTION from the prototype deform_proto.cpp (shape error against the exact field, N = 32, 64, 128):
#   T/2: LSQ 3.50, 1.321, 0.352; T 1.75, 0.643, 0.213; TB 1.86, 0.661, 0.213.   T: LSQ 0.369, 0.149, 0.0572; T 0.412, 0.203, 0.0811;
#   TB 0.0134, 0.0038, 0.00070.  CONTROL: LSQ equals exactDeformation3D within 1 %.  LIMIT: T and TB within 10 % of the prototype at T/2.
#   PASS of a candidate: shape error at T/2 at most 0.7 of LSQ at N = 64 and 128, and shape and |volume| error at T not above LSQ.
#   So the prototype predicts FAIL for T (worse at T) and PASS for TB.
""",
"dfmShear":KIN+"""# The second kinematic flow, exact inflow values. DERIVED: the same smaller phase error. PREDICTION: at T/2 T and TB at most 0.8 of LSQ on
#   every mesh; at T TB below LSQ.  LIMIT: no error (shape, |volume|, T/2 and T) more than 5 % above LSQ at N = 64 and 128.
#   FALSIFIED as a general improvement if T/2 does not fall on this flow. Growth: |grad psi| in the band stays finite.
""",
"dfmNp1":KIN+"# Rank check at N = 32, one rank. LIMIT: every shape and volume value within 1e-9 of dfmNp4.\n",
"dfmNp4":KIN+"# Rank check at N = 32, four ranks. LIMIT: every shape and volume value within 1e-9 of dfmNp1.\n"}
DROP="""# WRITTEN BY docs/sl-amr/deformation-diagnosis/make_configs.py (2026-12-29). %s with the transport %s (LSQ, T, TB: see that script).
# LIMITS against the present method (fi* runs, valid as reference only if dfmOsc10AmrN60LSQ equals fiOsc10AmrN60 in every bit):
#   at rest: L2 velocity at most 1e-8 m/s at 0.1 s and no growth from 50 to 100 ms; oscillating: |decay rate - Lamb| not larger by more
#   than 5 %%, volume error not above; translating: mean L2 velocity, shape and volume error not more than 5 %% above; bubble A: no error of
#   the table larger by more than 0.1 percentage points.
# PREDICTION: at rest PASS; T changes the droplets little (displacements of at most a few cells of travel, resolved interface); TB removes the
#   damping of grid-scale waves of psi, so its RISK is growth of the curvature error (translating droplet, bubble). One limit missed: FAIL.
"""
def write(src,name,hdr,rec,sch,extra={}):
    s=open(f"{D}/{src}.yaml").read(); s="".join(l for l in s.splitlines(True) if not l.startswith("#"))
    s=re.sub(r"study_name: \w+",f"study_name: {name}",s); f=lambda L:"["+", ".join(f"'{x}'" for x in L)+"]"
    s=re.sub(r"SL_RECONSTRUCTION: .*",f"SL_RECONSTRUCTION: {f(rec)}",s); s=re.sub(r"SL_SCHEME: .*",f"SL_SCHEME: {f(sch)}",s)
    for k,v in extra.items(): s,n=re.subn(rf"(?m)^(\s*){k}: .*",rf"\g<1>{k}: {v}",s); assert n==1,(name,k)
    open(f"{D}/{name}.yaml","w").write(hdr+s)
write("qvDeformation","dfmDeformation",HD["dfmDeformation"],[P,Q],["pointValue",BF])
write("qvShear","dfmShear",HD["dfmShear"],[P,Q],["pointValue",BF])
for n in (1,4): write("qvDeformation",f"dfmNp{n}",HD[f"dfmNp{n}"],[Q],["pointValue",BF],{"N_CELLS":"['32']","np":n})
for src,what in (("fiStatAmrN60Bin","Droplet at rest"),("fiOsc10AmrN60","Oscillating droplet"),("fiOsc10AmrN80","Oscillating droplet"),("fiTransAmrN80","Translating droplet"),("fiBubbleAN32","Bubble A"),("fiBubbleAN48","Bubble A"),("fiBubbleAN64","Bubble A")):
    for arm,r,s in (("T",Q,"pointValue"),("TB",Q,BF))+((("LSQ",P,"pointValue"),) if src=="fiOsc10AmrN60" else ()):
        write(src,"dfm"+src[2:]+arm,DROP%(what,arm),[r],[s])
