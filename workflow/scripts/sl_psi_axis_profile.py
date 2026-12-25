# item 71: psi and its axial gradient along the +x axis (pole of the mode) and the +y axis (equator), per cell,
# for an arm and the plain replay at chosen times.   python3 prof71.py <case> <time> [<time> ...]
import sys, os, numpy as np
def read_internal(path, ncells):
    txt = open(path).read(); i = txt.index("internalField")
    start = txt.index("(", txt.index("List<", i)) + 1; end = txt.index("\n)\n", start)
    return np.array(txt[start:end].split(), dtype=float)[:ncells]
n, L = 80, 0.006; h = L/n
case = sys.argv[1]
for t in sys.argv[2:]:
    psi = read_internal(os.path.join(case, t, "psi"), n**3).reshape(n, n, n)   # (z, y, x)
    for nm, line in (("x", 0.25*(psi[39, 39, :] + psi[39, 40, :] + psi[40, 39, :] + psi[40, 40, :])),
                     ("y", 0.25*(psi[39, :, 39] + psi[39, :, 40] + psi[40, :, 39] + psi[40, :, 40]))):
        g = (line[2:] - line[:-2])/(2*h)
        i0 = max(i for i in range(40, 78) if line[i] < 0)            # last liquid cell on the positive half axis
        xs = (i0 + 0.5)*h - 0.003 + h*(-line[i0])/(line[i0 + 1] - line[i0])
        out = ["%+d:%.3f" % (i - i0, g[i - 1]) for i in range(i0 - 5, i0 + 9)]
        print("t=%s axis %s interface at %.4f mm |dpsi/dn| by cell offset from the last liquid cell: %s" % (t, nm, xs*1e3, " ".join(out)))
