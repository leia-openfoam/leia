# The oscillating-droplet ladder vector (STATUS 11.49 item 31): damping, period, volume and first-half-period loss per rung.
# Runs inside the image on the FE host; paths are the image mount /leia.
import sys, os, csv
import numpy as np
sys.path.insert(0, "/leia/leia-amr-zs/workflow/scripts")
import yaml, make_gate_summary as G
gate = yaml.safe_load(open("/leia/leia-amr-zs/config/gates/methodGate3D.yaml"))
arm = dict(gate["arms"]["oscillating"]); arm["_name"] = "oscillating"
Q = "/leia/leia-amr-qv/studies/slAmr/"; Z = "/leia/leia-amr-zs/studies/slAmr/"
runs = [("cell", 60, Q+"qvDropOscAmrN60"), ("cell", 80, Q+"qvDropOscN80Cell"), ("cell", 104, Q+"qvDropOscAmrN104"),
        ("cell", 136, Z+"qvDropOscAmrN136"), ("cell", 176, Z+"qvDropOscAmrN176"), ("ps", 60, Q+"qvDropOscAmrN60QuadPS"), ("ps", 80, Q+"qvDropOscN80QuadPS"),
        ("ps", 104, Q+"qvDropOscAmrN104QuadPS"), ("ps", 136, Z+"qvDropOscAmrN136QuadPS"),
        ("ps", 176, Z+"qvDropOscAmrN176QuadPS")]
sigma, r1, r2, nu1, R = 0.07274, 998.2, 1.19, 1e-6, 1e-3
w0 = np.sqrt(24*sigma/((3*r1 + 2*r2)*R**3)); lam = 5*nu1/R**2; wd = np.sqrt(w0**2 - lam**2); T = 2*np.pi/wd
out = csv.writer(open("/leia/tmp/ladder_hist.csv", "w"))
for kind, N, s in runs:
    c = [os.path.join(s, d) for d in os.listdir(s) if d.startswith("oscillating")][0]
    try:
        v = G.case_vector(c, arm, gate, {"tokens": {}}, "leiaSemiLagrangianLevelSetTwoPhaseFoam")
    except Exception as e:  # a rung still running
        print("%-4s N=%3d vector failed: %s" % (kind, N, e)); continue
    rows = list(csv.DictReader(open(c + "/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv")))
    t = np.array([float(r["TIME"]) for r in rows]); a = np.array([float(r["m2CosCoefficient"]) for r in rows])
    for ti, ai in zip(t, a): out.writerow([os.path.basename(s), ti, ai])
    a = a / a[0]
    m = (t >= T/4) & (t <= 3*T/4); loss = 1 - np.max(np.abs(a[m]))
    print("%-4s N=%3d state=%-9s damping=%6.2f 1/s  period=%+.4f  vol=%.3e  halfloss=%5.1f %%  tEnd=%.4f" % (
        kind, N, v.get("state"), v.get("oscDampingRate") or float("nan"), v.get("periodVsLamb") or float("nan"),
        v.get("volumeError") or float("nan"), 100*loss, t[-1]))
