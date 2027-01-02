#!/usr/bin/env python3
"""Integrate local volume errors along z on the 1/64 blastAMR meshes.

From the clone root, run after the eight-rank 64 M3 deformation
studies and the forward quadrature in Section 54.
"""
import csv
from itertools import product
from pathlib import Path
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, PowerNorm
from astra_amr_volume import bins, read_list, read_scalar


def columns(hist, case):
    n = len(hist)
    xyz, volume, alpha = [], [], []
    for i in range(8):
        d = case/f"processor{i}"/"1.497592"
        xyz.append(read_list(d/"C", vector=True))
        volume.append(read_scalar(d/"V", len(xyz[-1])))
        alpha.append(read_scalar(d/"alpha", len(xyz[-1])))
    x, v, a = map(np.concatenate, (xyz, volume, alpha))
    exact = bins(hist, x, v)/hist.sum()
    v0 = 4*np.pi*.15**3/3
    error = a*v/v0-exact
    length = np.rint(n*np.cbrt(v)).astype(int)
    start = np.rint(n*x-length[:,None]/2).astype(int)
    for sign in (1, -1):
        mass = np.maximum(0, sign*error)
        field = np.zeros((n, n))
        for k in (1,2,4):
            keep = length == k
            for i, j in product(range(k), repeat=2):
                np.add.at(field, (start[keep,1]+j, start[keep,0]+i), mass[keep]/k**2)
        assert abs(field.sum()-mass.sum()) < 1e-12
        yield field*v0*n**3, field.sum()


def plot(root):
    hist = np.fromfile(root/"astra-q192-200-64.bin", dtype=np.uint64).reshape((2,64,64,64))[0]
    assert hist.sum() == 3706160
    with (root/"astra-amr-volume-64-192-200.csv").open() as f:
        rows = {r["study"]:r for r in csv.DictReader(f) if float(r["time"]) < 2}
    labels = ["Plain", "Tensor", "Projection"]
    values = []
    for label in labels:
        name = f"astraAmr{label}Deformation8M3"
        case = root/"slAmr"/name/"3Ddeformation_00001"
        q = list(columns(hist, case))
        for (arr, total), key in zip(q, ("excess", "missing")):
            assert abs(total-float(rows[name][key])) < 1e-10
            print(name, key, total)
        values.append(q)
    colors = [("#fff","#fee6c2","#ed9d4c","#c54f22","#701e19"),
              ("#fff","#d7efef","#68b9c9","#23759f","#143057")]
    scales = [LinearSegmentedColormap.from_list(str(i), x) for i,x in enumerate(colors)]
    limit = np.ceil(max(a.max() for pair in values for a,_ in pair))
    plt.rcParams.update({"font.size":11, "text.color":"#182832", "axes.edgecolor":"#9dabad",
                         "axes.labelcolor":"#243943", "xtick.color":"#45606b",
                         "ytick.color":"#45606b", "font.family":"DejaVu Sans"})
    fig, axes = plt.subplots(2, 3, figsize=(10.2,7.8), sharex=True, sharey=True)
    fig.subplots_adjust(left=.095, right=.897, top=.827, bottom=.145, hspace=.23, wspace=.065)
    fig.text(.046,.948,"Liquid volume errors near maximum stretch",weight="bold",fontsize=18)
    fig.text(.047,.906,"Cubic blastAMR    /    h = 1/64    /    t = 1.497592    /    3,706,160 forward samples",
             fontsize=10.6,color="#435a65")
    for j,label in enumerate(labels):
        for i,(arr,total) in enumerate(values[j]):
            ax = axes[i,j]
            pos = ax.imshow(arr, extent=(0,1,0,1), origin="lower", interpolation="nearest",
                             cmap=scales[i], norm=PowerNorm(.5, vmin=0, vmax=limit))
            ax.set_xticks([0,.5,1], ["0","0.5","1"])
            ax.set_yticks([0,.5,1], ["0","0.5","1"])
            ax.tick_params(labelsize=9, length=3)
            if i==0:
                ax.set_title(label, fontsize=13, weight="bold", color="#182832", pad=10)
            else:
                ax.set_xlabel("x", labelpad=0)
            if j==0:
                ax.set_ylabel("y", rotation=0, labelpad=8)
                ax.text(-.255,.5, ("Excess","Missing")[i], transform=ax.transAxes,
                        fontsize=12,weight="bold",rotation=90,ha="center",va="center")
            ax.text(.96,.945, f"{100*total:.1f}%", transform=ax.transAxes, ha="right",va="top",
                    fontsize=13, weight="bold", color=colors[i][-1])
            if j==2:
                rect = ax.get_position()
                cax = fig.add_axes([.915,rect.y0+.014,.013,rect.height-.028])
                cb = fig.colorbar(pos,cax=cax,ticks=[0,.25,1,2,4,8,12])
                cb.set_ticklabels(["0","0.25","1","2","4","8","12"])
                cb.ax.tick_params(labelsize=9, length=2)
                cb.set_label("Thickness / h",fontsize=10,labelpad=5)
    fig.text(.047,.026,"Each pixel sums one error along z. Percentages give its volume relative to the initial sphere.",
             color="#435a65",fontsize=10.6)
    fig.text(.047,.050,"The color bars use a square-root scale to show small errors.", color="#435a65", fontsize=10.6)
    folder = Path(__file__).parent/"data"/"figures"
    folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder/"astra-amr-volume.png", dpi=170, facecolor="white")


if __name__ == "__main__":
    plot(Path("studies"))
