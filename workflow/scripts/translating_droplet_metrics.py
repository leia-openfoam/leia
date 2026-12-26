# item 76, gate P3: the metrics of the translating droplet runs from the solver CSV.
import csv, sys
import numpy as np
for spec in sys.argv[1:]:
    name, path = spec.split("=", 1)
    need = ("TIME", "zeroSetRadialL2", "phaseVolumeRelError", "centroidError", "maxMagUPrime", "maxMagU", "l2MagUPrime", "kErrL2ForceFaces")
    rows = [r for r in csv.DictReader(open(path)) if all(r.get(k) not in (None, "") for k in need)]
    g = lambda k: np.array([float(r[k]) for r in rows])
    t = g("TIME")
    print("== %s: %d steps to %.4f ms" % (name, len(rows), t[-1]*1e3))
    print("  shape error zeroSetRadialL2, mean of the last 500 steps: %.4e" % g("zeroSetRadialL2")[-500:].mean())
    print("  largest |volume error|: %.4e; centroid error at the end: %.4e" % (np.abs(g("phaseVolumeRelError")).max(), g("centroidError")[-1]))
    print("  maxMagUPrime: mean %.4e, largest %.4e; l2MagUPrime mean %.4e; kErrL2ForceFaces mean %.4e" % (g("maxMagUPrime").mean(), g("maxMagUPrime").max(), g("l2MagUPrime").mean(), g("kErrL2ForceFaces").mean()))
