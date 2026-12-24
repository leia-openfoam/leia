# STATUS 11.49 item 61: offset of the oscillation and constant part of the l = 2 curvature moment, about each axis
#   python3 benchmark_decomposition_eval.py name=budget.csv ...   (budget CSVs of leiaKineticEnergyBudget, option -axis)
import sys, csv, numpy as np
from scipy.optimize import least_squares
print("%-10s %5s %8s %8s %8s %8s %8s | k2 R = c0 + ca eps + cv deps/dt: %7s %6s %9s | %s" % ("run", "rows", "eps(0)", "c", "A", "rate", "omega", "c0", "ca", "zero at", "rms eps, rms k2"))
for arg in sys.argv[1:]:
    name, f = arg.split("=")
    r = list(csv.DictReader(open(f))); g = lambda k: np.array([float(x[k]) for x in r])
    t, Q, V = g("TIME"), g("Q20"), g("Vw"); R = (3*V/(4*np.pi))**(1/3); eps = 5*Q/(4*np.pi*R**5); k2 = g("k2")*R
    best = None
    for w0 in (2000., 2100., 2200.):
        for ph in (0., np.pi):
            s = least_squares(lambda p: p[0] + p[1]*np.exp(-p[2]*t)*np.cos(p[3]*t + p[4]) - eps, [eps.mean(), abs(eps[0] - eps.mean()) + 1e-3, 50., w0, ph])
            if best is None or s.cost < best.cost: best = s
    p = best.x
    if p[1] < 0: p[1] = -p[1]
    A = np.array([np.ones_like(eps), eps, np.gradient(eps, t)]).T; q = np.linalg.lstsq(A, k2, rcond=None)[0]
    print("%-10s %5d %+8.4f %+8.4f %8.4f %8.1f %8.1f | %38s %+7.4f %6.3f %+9.4f | %.1e %.1e" % (name, len(t), eps[0], p[0], p[1], p[2], p[3], "", q[0], q[1], -q[0]/q[1], np.sqrt(np.mean(best.fun**2)), np.sqrt(np.mean((A@q - k2)**2))))
