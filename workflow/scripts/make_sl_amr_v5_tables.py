#!/usr/bin/env python3
"""The droplet tables of the pre-print, version 5 (STATUS 11.49 items 118, 119): ONE method in every case, one build.

    make_sl_amr_v5_tables.py <studies dir> <out dir> <prefix of the studies: is | mv>

The functions of make_sl_amr_v3_tables.py on the studies <prefix>{Stat,Trans,Osc10}{Amr,Uni}N{60,80,104} and
<prefix>Osc05AmrN*; the droplet at rest starts from binary fields (<prefix>StatAmrN60Bin, ...; the adapted run at N = 80
that ends at 0.1 s has the suffix BinT100). The kinematic and the static tables stay those of versions 3 and 4.
"""
import os
import sys

import make_sl_amr_v3_tables as t3

FLOWS = (("Stat", "stationary", "stationary"), ("Trans", "translating", "translating"),
         ("Osc10", "oscillating", "oscillating"), ("Osc05", "oscillating", "oscillating05"))


def namer(prefix, sd):
    def study(tag, mesh, n, _curv):
        base = f"{prefix}{tag}{mesh}N{n}"
        for name in ((base + "BinT100", base + "Bin") if tag == "Stat" else (base,)):
            if os.path.isdir(os.path.join(sd, name)):
                return name
        return base
    return study


if __name__ == "__main__":
    sd, out, prefix = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    t3.ME = t3.m1.ME = "workflow/scripts/make_sl_amr_v5_tables.py"
    print("droplets:", t3.table_droplets(sd, out, "Cell", namer(prefix, sd), FLOWS, (60, 80, 104)))
