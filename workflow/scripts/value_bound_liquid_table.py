#!/usr/bin/env python3
"""value_bound_liquid_table.py CASE...: what a bound of the reconstructed value does to the generated and to the lost
liquid (STATUS.md 11.58 item 5). One line for each case and written time nearest to T/2 and at T, as a table.

Columns: signed volume error and shape error over V0 (phase indicator, solver CSV); SPUR = cells with psi < 0 and exact
psi >= 0; LOST = psi >= 0 and exact psi < 0; BELOW = cells with psi below -R/2 by more than 1 % (the exact psi never is);
liquid pieces (face neighbours) of the computed and of the exact field; bounded cell-steps over all cell-steps and the
largest correction from the log; wall clock of the solver.
Exact psi: the characteristics of sl_exact_field.py (deformation, shear), the initial sphere moved by (t, 0, 0)
(3Dtranslation). The field at time 0 must equal the exact profile. numpy only."""
import csv, json, os, re, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sl_grad_error as G, sl_exact_field as E

F = "leiaSemiLagrangeLevelSetFoam"


def pieces(m):
    lab = np.where(m, np.arange(1, m.size + 1).reshape(m.shape), 0)
    p = np.pad(lab, 1)
    while True:
        q = p.copy()
        for a in range(3):
            for s in (1, -1):
                q = np.where(p > 0, np.maximum(q, np.roll(q, s, a)), 0)     # masked after EVERY shift: faces only
        if (q == p).all():
            return len(np.unique(p)) - 1
        p = q


def main():
    print("| case | N | arm | t | volume | shape | SPUR | LOST | BELOW | pieces (exact) | bounded share | max correction | wall s |\n|" + "---|"*13)
    for case in sys.argv[1:]:
        case = case.rstrip("/"); p = json.load(open(f"{case}/case_params.json"))["tokens"]; N = int(p["N_CELLS"]); h = 1.0/N
        b = p.get("SL_VALUE_BOUND", "none")
        arm = {"none": "A0 none", "fromClipSwitch": "A0 none", "stencilBounds": "A1 stencilBounds", "lipschitzCone": "A3 cone L = 1"}[b]
        if b == "stencilBounds" and str(p.get("SL_CLIP_KEEP_EXTREMA")) == "true": arm = "A2 stencilBounds, extrema kept"
        if b == "lipschitzCone" and p.get("SL_CONE_L_MODE") == "stencil": arm = "A3s cone, measured L"
        name = os.path.basename(case).rsplit("_", 1)[0]
        fs = open(f"{case}/system/fvSolution").read(); c = np.array(re.search(r"\bcenter\s*\(([^)]*)\)", fs).group(1).split(), float)
        R = float(re.search(r"\bradius\s+([0-9.eE+-]+)\s*;", fs).group(1)); T = float(p["END_TIME"])
        rows = list(csv.DictReader(open(f"{case}/{F}.csv")))
        # E / E_REL is the volume of the exact phase indicator at that time. A thin sheet loses volume in the indicator, so at T/2 this
        # is only 0.52 (N = 32) and 0.75 (N = 64) of the drop. V0 is the largest one: the undeformed drop, the same for every arm.
        V0 = max(float(r["E_GEOM_ALPHA"])/float(r["E_GEOM_ALPHA_REL"]) for r in rows if float(r["E_GEOM_ALPHA_REL"]) > 0)
        log = open(f"{case}/log.{F}", errors="replace").read()
        fired = re.findall(r"(\d+) cell-steps bounded in total", log); delta = [float(x) for x in re.findall(r"max \|delta\| (\S+),", log)]
        steps = len(re.findall(r"^Time = ", log, re.M))

        def exact(t, shape):
            x = [(np.arange(n) + 0.5)*h for n in shape]; Z, Y, X = np.meshgrid(*x, indexing="ij"); P = np.stack([X, Y, Z])
            if "translation" in name:
                P = P - np.array([t, 0, 0])[:, None, None, None]
            else:
                v0 = E.v0_deformation if "deformation" in name else E.v0_shear
                P = E.trace_back(P, v0, (T/np.pi)*np.sin(np.pi*t/T), 0.005)
            return G.exact("quadraticSphere", P, c, R)[0]
        times = [d for d in os.listdir(case) if re.fullmatch(r"[0-9.e+-]+", d) and float(d) > 0 and os.path.exists(f"{case}/{d}/psi")]
        v0f = G.read_scalar(f"{case}/0/psi"); shape = (N, N, v0f.size//N**2)
        assert v0f.size == N*N*shape[2] and np.abs(v0f.reshape(shape) - exact(0.0, shape)).max() < 1e-8, (case, "field at time 0")
        for t in sorted({min(times, key=lambda d: abs(float(d) - T/2)), max(times, key=float)}, key=float):
            q = G.read_scalar(f"{case}/{t}/psi").reshape(shape); pe = exact(float(t), shape); r = min(rows, key=lambda r: abs(float(r["TIME"]) - float(t)))
            assert abs(float(r["TIME"]) - float(t)) < 1e-3
            print(f"| {name} | {N} | {arm} | {float(t):.3f} | {float(r['E_VOL_ALPHA_SIGNED'])/V0:+.4f} | {float(r['E_GEOM_ALPHA'])/V0:.4g} | "
                  f"{((q < 0) & (pe >= 0)).sum()} | {((q >= 0) & (pe < 0)).sum()} | {(q < -1.01*R/2).sum()} | {pieces(q < 0)} ({pieces(pe < 0)}) | "
                  + (f"{int(fired[-1])/(q.size*steps):.2%} | {max(delta):.2g}" if fired else "- | -") + f" | {float(rows[-1]['ELAPSED_CLOCK_TIME']):.0f} |", flush=True)


if __name__ == "__main__":
    main()
