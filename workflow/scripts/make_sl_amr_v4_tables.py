#!/usr/bin/env python3
"""The droplet tables and the static curvature table of the pre-print, version 4 (STATUS 11.49 item 91): the functions of
make_sl_amr_v3_tables.py on the studies config/slAmr/ppv4*.yaml. The kinematic tables stay those of version 3.

    make_sl_amr_v4_tables.py <studies dir> <out dir>
"""
import os
import sys

import make_sl_amr_v3_tables as t3

FLOWS = (("Stat", "stationary", "stationary"), ("Trans", "translating", "translating"),
         ("Osc10", "oscillating", "oscillating"), ("Osc05", "oscillating", "oscillating05"))


def study(tag, mesh, n, _curv):
    return f"ppv4{tag}{mesh}N{n}"


if __name__ == "__main__":
    sd, out = sys.argv[1:3]
    os.makedirs(out, exist_ok=True)
    t3.ME = t3.m1.ME = "workflow/scripts/make_sl_amr_v4_tables.py"
    print("static:", t3.table_static_geometry(sd, out, "cell", ("ppv4CurvatureSphere", "ppv4CurvatureEllipsoid")))
    print("droplets:", t3.table_droplets(sd, out, "Cell", study, FLOWS, (60, 80, 104)))
