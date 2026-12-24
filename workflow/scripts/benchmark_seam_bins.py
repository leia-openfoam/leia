# item 61 read-out: the error of the face curvature against the fitted ellipsoid, in bins of the distance of the
# face centre from the planes x = 0 (the only processor boundary through the drop), y = 0 and z = 0 (controls).
# PREDICTION (written before the run, 2026-12-24): if the constant l = 2 part of the curvature (k2 R = 0.10 at
# eps = 0) comes from the processor boundary, the weighted mean of dk R is lower by more than 0.05 in the bins
# |x| <= 1.5 h than in the rest, and the bins of |y| and |z| show no such step (below 0.02).
import sys, glob, os, numpy as np
case, h, R = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
times = sorted({os.path.basename(f).split("_")[1] for f in glob.glob(os.path.join(case, "kappaFaces", "faces_*_p0.csv"))}, key=float)
edges = [0, 0.75, 1.75, 2.75, 4.75, 1e9]; names = ["0.5", "1-1.5", "2-2.5", "3-4.5", "rest"]
for t in times:
    rows = []
    for f in glob.glob(os.path.join(case, "kappaFaces", "faces_%s_p*.csv" % t)):
        for line in open(f):
            if line[0] in "x#" or not line.strip(): continue
            rows.append([float(v) for v in line.split(",")])
    a = np.array(rows); x, y, z = a[:, 0], a[:, 1], a[:, 2]; kf, ke, w = a[:, 9], a[:, 10], a[:, 15]
    dk = (np.sign(np.sum(w*kf))*kf - ke)*R
    r = np.sqrt(x*x + y*y + z*z); P2 = 1.5*(x/r)**2 - 0.5
    print("t = %s: %d faces; mean dk R = %+.4f; l = 2 moment of dk R (5 <dk P2>) = %+.4f; of the exact curvature %+.4f"
          % (t, len(a), np.sum(w*dk)/np.sum(w), 5*np.sum(w*dk*P2)/np.sum(w), 5*np.sum(w*ke*R*P2)/np.sum(w)))
    for nm, c in (("x", x), ("y", y), ("z", z)):
        s = "   |%s|/h:" % nm
        for i in range(5):
            m = (abs(c)/h >= edges[i]) & (abs(c)/h < edges[i+1])
            s += "  %s: %+.4f (w %.3f)" % (names[i], np.sum(w[m]*dk[m])/max(np.sum(w[m]), 1e-300), np.sum(w[m])/np.sum(w))
        print(s)
    # by the orientation of the face normal (x-normal faces against y- and z-normal faces)
    nf = np.abs(a[:, 3:6]); s = "   face normal:"
    for j, nm in enumerate("xyz"):
        m = nf[:, j] > 0.9; s += "  %s: %+.4f (w %.3f)" % (nm, np.sum(w[m]*dk[m])/np.sum(w[m]), np.sum(w[m])/np.sum(w))
    print(s)
    # by the polar angle about x (cos theta bins)
    ct = np.abs(x/r); s = "   |cos theta_x|:"
    for lo, hi in ((0, .2), (.2, .4), (.4, .6), (.6, .8), (.8, 1.01)):
        m = (ct >= lo) & (ct < hi); s += "  %.1f-%.1f: %+.4f" % (lo, hi, np.sum(w[m]*dk[m])/np.sum(w[m]))
    print(s)
    ct = np.abs(y/r); s = "   |cos theta_y|:"
    for lo, hi in ((0, .2), (.2, .4), (.4, .6), (.6, .8), (.8, 1.01)):
        m = (ct >= lo) & (ct < hi); s += "  %.1f-%.1f: %+.4f" % (lo, hi, np.sum(w[m]*dk[m])/np.sum(w[m]))
    print(s)
