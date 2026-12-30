#!/usr/bin/env python3
"""veo_error_table.py TIME LOG_N1 LOG_N2 [LOG_N3]: the table of STATUS.md 11.52 item 9 from the solver logs of runs with
movingClosestPointTraceErrorReport on meshes of N, 2N (and 4N) cells.

The block of each log whose time t^n is nearest to TIME is read. For every layer k (the signed exact distance of the
cell centre in cell sizes, negative in the liquid) and every quantity (R, S, C, F, G; see the class header) the L1 error
on each mesh and the observed order between two meshes, log2(e_coarse/e_fine), are printed; then the same for L2.
A layer index is a count of cells, so the same k is half as far from the interface on the finer mesh."""
import sys, math, re
Q = "RSCFG"


def block(log, t):
    blocks, cur = [], None
    for line in open(log, errors="replace"):
        if line.startswith("closestPointTrace error: t = "):
            cur = (float(re.search(r"t = (\S+),", line).group(1)), {}); blocks.append(cur)
        elif line.startswith("closestPointTrace error layer ") and cur is not None:
            w = line.split(); cur[1][int(w[3])] = (int(w[4]), [float(x) for x in w[5:15]])
    return min(blocks, key=lambda b: abs(b[0] - t))


t = float(sys.argv[1]); B = [block(f, t) for f in sys.argv[2:]]
print("blocks at t = " + ", ".join("%.4f" % b[0] for b in B))
for norm, off in (("L1", 0), ("L2", 1)):
    print("%s: layer | cells | for each of R S C F G: the errors on the meshes and the orders" % norm)
    for k in sorted(set.intersection(*[set(b[1]) for b in B])):
        s = "%4d | %s |" % (k, " ".join("%7d" % b[1][k][0] for b in B))
        for q in range(5):
            e = [b[1][k][1][2*q + off] for b in B]
            o = ["%5.2f" % math.log2(e[i]/e[i + 1]) if e[i] > 0 and e[i + 1] > 0 else "    -" for i in range(len(e) - 1)]
            s += " %s %s (%s) |" % (Q[q], " ".join("%.2e" % x for x in e), " ".join(o))
        print(s)
