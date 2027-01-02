#!/usr/bin/env python3
"""Verdicts of the droplet on a wall against the criteria of STATUS 11.59 item 41. Standard library only.

usage: droplet_on_wall_table.py [--studies studies/contactAngle] [--umax-csv OUT.csv] GROUP...
GROUP = rest90 | rest50 | rest110 | spread50 | spread110 (runs GROUPN60, N80, N100), or the name of one run.
Reads dropletOnWall.csv, wallProfile_<time>.csv and the solver CSV of every case. --umax-csv: the input of plot_max_velocity.py.
"""
import argparse, csv, glob, math, os, re

SOLVER = "leiaSemiLagrangianLevelSetTwoPhaseFoam.csv"
R0 = 1e-3
ap = argparse.ArgumentParser()
ap.add_argument("--studies", default="studies/contactAngle"); ap.add_argument("--umax-csv"); ap.add_argument("group", nargs="+")
a = ap.parse_args()


def table(path):
    with open(path) as f:
        return [{k: float(v) for k, v in r.items() if k and v not in ("", None)} for r in csv.DictReader(f)]


def cap(deg):
    """Wetted radius and height of the cap with the volume of the half sphere of radius R0."""
    c = math.cos(math.radians(deg)); R = (2 * R0**3 / ((1 - c)**2 * (2 + c)))**(1 / 3)
    return R * math.sin(math.radians(deg)), R * (1 - c)


def at(rows, t, col):
    """Linear in time between two rows; None outside the run."""
    for p, q in zip(rows, rows[1:]):
        if p["TIME"] <= t <= q["TIME"]:
            s = (t - p["TIME"]) / ((q["TIME"] - p["TIME"]) or 1)
            return (1 - s) * p[col] + s * q[col]


def profile(d, t, width=1e-4):
    """Mean radial stress in rings of 0.1 mm, {ring: value}, from the profile nearest to t (within half a write interval)."""
    f = [(abs(float(m[1]) - t), p) for p in glob.glob(d + "/wallProfile_*.csv") if (m := re.search(r"wallProfile_([-+.e\d]+)\.csv$", p))]
    if not f or min(f)[0] > 5e-4: return None
    s = {}
    for r in table(min(f)[1]):
        k = int(r["R"] / width); v = s.setdefault(k, [0, 0]); v[0] += r["TAU_R"]; v[1] += 1
    return {k: v[0] / v[1] for k, v in s.items()}


def order(e1, e2, n1, n2):
    return f"{math.log(abs(e1) / abs(e2)) / math.log(n2 / n1):6.2f}" if e1 and e2 else "     -"


umax = []
for g in a.group:
    name = re.fullmatch(r"(rest|spread)(\d+)(Today)?(?:N(\d+))?", g)
    if not name: raise SystemExit(f"unknown group {g}")
    deg, T = int(name[2]), 0.02 if name[1] == "rest" else 0.1
    rad, hgt = cap(deg); tol = 0.005 if name[1] == "rest" else 0.01
    print(f"\n== {g}: exact cap {deg} degrees, wetted radius {rad*1e3:.5f} mm, height {hgt*1e3:.5f} mm")
    print(f"{'N':>4} {'t_end/ms':>9} {'angle':>8} {'radius err %':>12} {'order':>6} {'height err %':>12} {'order':>6} {'volume err %':>12} {'|U| mean end/max':>17}")
    runs = {}
    for n in ([int(name[4])] if name[4] else [60, 80, 100]):
        s = g if name[4] else f"{g}N{n}"
        d = sorted(glob.glob(f"{a.studies}/{s}/*_00000"))
        if not d or not os.path.exists(d[0] + "/dropletOnWall.csv"): print(f"{n:4d}  no data"); continue
        w, m = table(d[0] + "/dropletOnWall.csv"), table(d[0] + "/" + SOLVER)
        e = w[-1]
        runs[n] = dict(d=d[0], w=w, t=e["TIME"], ang=e["ANGLE_MEAN"], r=e["RADIUS_MEAN"] / rad - 1, h=e["HEIGHT"] / hgt - 1,
                       v=m[-1]["phaseVolumeRelError"], u=m[-1]["meanMagU"] / max(x["meanMagU"] for x in m))
        umax += [[s, x["TIME"] * 1e3, x["maxMagU"]] for x in m[:: max(1, len(m) // 2000)]]
        q = runs[n]; p = runs.get({80: 60, 100: 80}.get(n)); pn = {80: 60, 100: 80}.get(n)
        print(f"{n:4d} {q['t']*1e3:9.3f} {q['ang']:8.3f} {100*q['r']:12.4f} {order(p['r'], q['r'], pn, n) if p else '     -'} "
              f"{100*q['h']:12.4f} {order(p['h'], q['h'], pn, n) if p else '     -'} {100*q['v']:12.5f} {q['u']:17.3e}")
    if runs:
        n = max(runs); q = runs[n]
        full = q["t"] > 0.999 * T
        c = {"run complete": full, f"radius {100*tol:g} %": abs(q["r"]) <= tol, f"height {100*tol:g} %": abs(q["h"]) <= tol, "volume 0.2 %": abs(q["v"]) <= 0.002}
        if name[1] == "rest": c["angle 0.5 deg"] = abs(q["ang"] - deg) <= 0.5; c["velocity falls to 1/10"] = q["u"] <= 0.1
        print(f"   N = {n}{'' if n == 100 else ' (NOT the finest mesh of item 41)'}: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in c.items()))
    if name[1] == "spread" and len(runs) == 3:
        for t in (1e-3, 2e-3, 5e-3):
            f = [at(runs[n]["w"], t, "FORCE_RADIAL") for n in (60, 80, 100)]
            pr = [profile(runs[n]["d"], t) for n in (60, 80, 100)]
            if None in f or None in pr: print(f"   wall stress at {t*1e3:g} ms: no data"); continue
            d1, d2 = f[1] - f[0], f[2] - f[1]
            k = set(pr[0]) & set(pr[1]) & set(pr[2]); ring = lambda x, y: sum(abs(x[i] - y[i]) * (2*i + 1) for i in k)
            ref = sum(abs(pr[2][i]) * (2*i + 1) for i in k) or 1; p1, p2 = ring(pr[1], pr[0]) / ref, ring(pr[2], pr[1]) / ref
            ok = abs(d2) < abs(d1) and abs(d2) <= 0.05 * abs(f[2]) and p2 < p1
            print(f"   wall stress at {t*1e3:g} ms: force {f[0]:.4e} {f[1]:.4e} {f[2]:.4e} N, last change {100*abs(d2/f[2]) if f[2] else 0:.2f} %; "
                  f"profile, relative L1 change {100*p1:.2f} % then {100*p2:.2f} %: {'PASS' if ok else 'FAIL'}")
if a.umax_csv:
    with open(a.umax_csv, "w", newline="") as f:
        csv.writer(f).writerows([["run", "t_ms", "umax"]] + umax)
