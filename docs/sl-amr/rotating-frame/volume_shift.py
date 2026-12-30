#!/usr/bin/env python3
"""volume_shift.py CASE...: instrument, not a method. The level set at T of the deformation flow in the turning frame
(the exact state is the initial sphere), read on the cell centres: the volume of the cells with the wrong sign over
V0, (a) as computed, (b) after the constant shift of psi that restores the cell count of the exact sphere."""
import sys, re, numpy as np
def read(p):
    s = open(p).read(); b = s[s.index("internalField"):]; m = re.search(r"nonuniform\s+List<scalar>\s*(\d+)\s*\(", b); return np.array(b[m.end():b.index(")", m.end())].split(), float)
for case in sys.argv[1:]:
    psi = read(case + "/3/psi"); N = round(psi.size**(1/3)); x = (np.arange(N) + .5)/N; Z, Y, X = np.meshgrid(x, x, x, indexing="ij")
    pe = (((X - .35)**2 + (Y - .35)**2 + (Z - .35)**2) - .15**2).ravel() < 0; n0 = pe.sum(); mis = lambda c: ((psi + c < 0) != pe).sum()/n0
    c = np.sort(psi)[n0 - 1]; sh = -(c + np.sort(psi)[n0])/2                                  # psi + sh < 0 in exactly n0 cells
    print(f"N {N}: cells with psi < 0 over exact {(psi < 0).sum()/n0:.3f}; wrong sign over V0: computed {mis(0):.3f}, after the shift {mis(sh):.3f} (shift {sh*N:+.3f} h, cells then {(psi + sh < 0).sum()/n0:.3f})")
