#!/usr/bin/env python3
"""Attribute signs with the realized projection coefficients held fixed.

For each N run astra.cpp on deformation with projectFlux, projectPositive,
projectNegative and prefix studies/astra-<name>-<N>-d. The last two
initial fields are accounting variables. Only the full phase has a sign
classification. Neither split field is used to set projection weights.
"""
from pathlib import Path
import sys
import numpy as np
from astra_graph import ls_grad


def read(root, n, arm, time):
    f = root/f"astra-project{arm}-{n}-d-{time}.bin"
    ref, value, mapped, gap = np.fromfile(f).reshape((4, n, n, n))
    return ref, value, value+gap, mapped


def verify(key, array):
    e = np.mean(abs(array))
    print(key, f"{e:.4e}", end=" ")
    assert e < 1e-12


def compare(root, n, time):
    ref, psi, b, m = read(root, n, "Flux", time)
    weight = 1/(1+np.sum(ls_grad(m)**2, axis=0))
    def split(arm):
        exact, _, direct, mapped = read(root, n, arm, time)
        assert np.array_equal(exact, ref)
        return direct, mapped, direct+weight*(mapped-direct)
    bg, mg, gas = split("Positive")
    bl, ml, liquid = split("Negative")
    print(n, time, "mean defects", end=" ")
    verify("B", b-bg-bl)
    verify("M", m-mg-ml)
    verify("weight", psi-b-weight*(m-b))
    verify("sum", psi-gas-liquid)
    print()
    def group(title, field, g, l):
        spur = (field<0)&(ref>=0)
        lost = (field>=0)&(ref<0)
        print(n, time, title, "G/L", spur.sum(), lost.sum(),
              "negativeGas", np.count_nonzero(spur&(g<0)),
              "nonnegativeLiquid", np.count_nonzero(spur&(l>=0)),
              "dominantGas", np.count_nonzero(spur&(-g>abs(l))))
        return spur, lost
    a, al = group("direct", b, bg, bl)
    group("map", m, mg, ml)
    c, cl = group("projection", psi, gas, liquid)
    print(n, time, "G removed", np.count_nonzero(a&~c),
          "of which gas dominant", np.count_nonzero(a&~c&(-bg>abs(bl))),
          "new G", np.count_nonzero(c&~a), "L recovered", np.count_nonzero(al&~cl),
          "new L", np.count_nonzero(cl&~al))
    for label, mask in (("G removed", a&~c), ("G kept", a&c), ("L recovered", al&~cl)):
        if mask.any():
            print(n, time, label, "mean change from gas, liquid",
                  f"{np.mean((gas-bg)[mask]):+.6g}", f"{np.mean((liquid-bl)[mask]):+.6g}")


if __name__ == "__main__":
    for t in ("half", "end"):
        compare(Path(sys.argv[1]), int(sys.argv[2]), t)
