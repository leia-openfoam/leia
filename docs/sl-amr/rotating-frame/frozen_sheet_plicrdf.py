#!/usr/bin/env python3
"""The frozen sheet with plicRDF (solver advectorVoF of the TwoPhaseFlow fork, branch performance-engineering 7564767).

make TEMPLATE CASE REFDIR N alongz|oblique   the case from the testsuite template test-Leveque; alpha at the start = REFDIR/ref_000.bin
read CASE REFDIR N alongz|oblique            the errors against REFDIR/ref_<position>.bin

The settings are those of the template (the ones of arXiv:2611.30464). Speed 1, the time step of the level-set prototype:
Courant number 0.1 for each direction. The flow turns round at the position 0.2.
"""
import array, math, os, re, shutil, sys
V0 = 4/3*math.pi*.15**3
what, *a = sys.argv[1:]
if what == "make": template, case, ref, N, way = a
else: case, ref, N, way = a
N = int(N); h = 1/N; ob = way == "oblique"
nq = math.ceil(.05/(.1*h*(math.sqrt(3) if ob else 1))); dt = .05/nq
def binary(p):
    x = array.array("d"); x.frombytes(open(p, "rb").read()); assert len(x) == N**3; return x
def sub(p, *rules):
    s = open(p).read()
    for r, t in rules:
        s, n = re.subn(r, t, s, flags=re.M | re.S); assert n >= 1, (p, r)
    open(p, "w").write(s)
if what == "make":
    shutil.copytree(template, case); shutil.copytree(case + "/0.orig", case + "/0")
    sub(case + "/system/simulationParameter", (r"^nx [^;]*;", f"nx {N};"), (r"^ny [^;]*;", f"ny {N};"), (r"^nz [^;]*;", f"nz {N};"), (r"^RECONSCHEME [^;]*;", "RECONSCHEME plicRDF;"))
    sub(case + "/system/controlDict", (r"^functions.*", ""), (r"^endTime [^;]*;", "endTime 0.4;"), (r"^deltaT [^;]*;", f"deltaT {dt!r};"), (r"^adjustTimeStep [^;]*;", "adjustTimeStep no;"),
        (r"^writeControl [^;]*;", "writeControl timeStep;"), (r"^writeInterval [^;]*;", f"writeInterval {nq};"))
    sub(case + "/system/fvSolution", (r"spirallingFlow[^;]*;", f"reverseTime {.2 - dt/2!r};"), (r"writeVTK[^;]*;", "writeVTK false;"))
    c = 1/math.sqrt(3); u = (-c, -c, c) if ob else (0, 0, 1)
    sub(case + "/0/U", (r"uniform \(0 0 0\)", f"uniform ({u[0]!r} {u[1]!r} {u[2]!r})"))
    x = binary(ref + "/ref_000.bin")
    sub(case + "/0/alpha.water", (r"internalField\s+uniform 0;", f"internalField nonuniform List<scalar> {N**3}\n(\n" + "\n".join(map(repr, x)) + "\n)\n;"))
else:
    for t in sorted((d for d in os.listdir(case) if re.fullmatch(r"[0-9.]+", d)), key=float):
        T = float(t); s = T if T < .2001 else .4 - T; f = f"{ref}/ref_{round(1000*s):03d}.bin"
        if not os.path.exists(f): continue
        m = re.search(r"internalField\s+nonuniform List<scalar>\s*\d+\s*\((.*?)\)", open(f"{case}/{t}/alpha.water").read(), re.S)
        x = [float(q) for q in m.group(1).split()]; e = binary(f); assert len(x) == N**3
        d = [p - q for p, q in zip(x, e)]; c = h**3/V0; tag = "start" if T == 0 else "out" if T < .2001 else "back"
        print(f"plicRDF {way} N {N} {tag} position {s:.3f} shape {sum(map(abs, d))*c:.4f} false {sum(q for q in d if q > 0)*c:.4f} missing {-sum(q for q in d if q < 0)*c:.4f} volume {sum(x)*c:.4f} exactVolume {sum(e)*c:.4f} bounds {min(x):.1e} {max(x)-1:.1e}")
