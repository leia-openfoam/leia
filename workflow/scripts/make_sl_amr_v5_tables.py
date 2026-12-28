#!/usr/bin/env python3
"""The droplet tables of the pre-print, version 5 (STATUS 11.49 items 118, 119): ONE method in every case, one build.

    make_sl_amr_v5_tables.py <studies dir> <out dir> <prefix of the studies: is | mv>

The functions of make_sl_amr_v3_tables.py on the studies <prefix>{Stat,Trans,Osc10}{Amr,Uni}N{60,80,104} and
<prefix>Osc05AmrN*; the droplet at rest starts from binary fields (<prefix>StatAmrN60Bin, ...; the adapted run at N = 80
that ends at 0.1 s has the suffix BinT100). The decay rate is that of ke_peaks_rate.py, ln(E_1/E_n)/(2 (t_n - t_1)) between the
first and the last peak of the kinetic energy, the same definition as in the comparison with Basilisk and interFlow. The kinematic and the static tables stay those of versions 3 and 4.
"""
import csv
import math
import os
import sys

import make_sl_amr_v3_tables as t3

FLOWS = (("Stat", "stationary", "stationary"), ("Trans", "translating", "translating"),
         ("Osc10", "oscillating", "oscillating"), ("Osc05", "oscillating", "oscillating05"))


def namer(prefix, sd):
    def study(tag, mesh, n, _curv):
        # the adapted translating droplet: the runs with the transfer of item 121 (every other run is bit-identical with it)
        ix = f"ix{tag}{mesh}N{n}"
        base = ix if (tag, mesh) == ("Trans", "Amr") and os.path.isdir(os.path.join(sd, ix)) else f"{prefix}{tag}{mesh}N{n}"
        for name in ((base + "BinT100", base + "Bin") if tag == "Stat" else (base,)):
            if os.path.isdir(os.path.join(sd, name)):
                return name
        return base
    return study


def ke_rate(case, w=40):
    p = os.path.join(case, "leiaSemiLagrangianLevelSetTwoPhaseFoam.csv")
    s = [(float(r["TIME"]), float(r["kineticEnergy"])) for r in csv.DictReader(open(p)) if r.get("TIME") and r.get("kineticEnergy")]
    e = [x[1] for x in s]
    k = [i for i in range(w, len(e) - w) if e[i] == max(e[i - w:i + w + 1]) and e[i] > e[i - w] and e[i] > e[i + w]]
    return math.log(e[k[0]] / e[k[-1]]) / (2 * (s[k[-1]][0] - s[k[0]][0])) if len(k) > 1 else None


def with_ke_rate(metrics):
    def f(case, *a, **kw):
        v = metrics(case, *a, **kw)
        if v.get("oscDampingRate") is not None:
            v["oscDampingRate"] = ke_rate(getattr(case, "path", case))
        return v
    return f


if __name__ == "__main__":
    t3.drop_metrics = with_ke_rate(t3.drop_metrics)
    sd, out, prefix = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    t3.ME = t3.m1.ME = "workflow/scripts/make_sl_amr_v5_tables.py"
    print("droplets:", t3.table_droplets(sd, out, "Cell", namer(prefix, sd), FLOWS, (60, 80, 104)))
