#!/usr/bin/env python3
"""The jet in the style of Popinet, J. Comput. Phys. 228 (2009), Figures 19 to 21: the piece of the interface in every cell, with its outline.

    render_capillary_jet.py jetProfiles.npz out.png [--times 0 11.3 12.1 12.3 13 15.4] [--neck 12.3 13] [--columns 3] [--width 3000]

Input: the snapshots of capillary_jet_table.py (psi of the cells near the jet). In every cubic cell that the interface crosses, the polygon
of psi = 0 is drawn: psi at the cell corners by cubic interpolation of the cell values (fourth order), its zero on the edges by linear
interpolation. Nothing is smoothed or thinned out: one polygon is one cell of the mesh. The quarter is mirrored to the full section, half a
wavelength to one wavelength, and the cut ends are closed with the clipped cell faces. Needs vtk, Pillow and matplotlib (the labels).
"""
import argparse
import io

import numpy as np
import vtk
from PIL import Image
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy

# the 12 edges of a cell as pairs of corners (k, j, i)
C = np.array([(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)])
EDGES = [(p, q) for p in range(8) for q in range(p + 1, 8) if np.abs(C[p] - C[q]).sum() == 1]


def full(d, m):
    """psi [z, y, x] of snapshot m on the full section and one wavelength, two cells more at both ends (mirrored), and the axes."""
    f = d[f"snap{m}_psi"].astype(float); y = d[f"snap{m}_y"]; x = d["x"]
    if bool(d["quarter"]):
        f = np.concatenate([f[::-1], f]); f = np.concatenate([f[:, ::-1], f], 1); y = np.concatenate([-y[::-1], y])
    h = x[1] - x[0]
    f = np.concatenate([f, f[:, :, ::-1]], 2)
    f = np.concatenate([f[:, :, 1::-1], f, f[:, :, :-3:-1]], 2)
    return f, y[0] - h/2, x[0] - h/2, h


def to_corners(f):
    for ax in range(3):
        f = np.moveaxis(f, ax, 0); f = (-f[:-3] + 9*f[1:-2] + 9*f[2:-1] - f[3:])/16; f = np.moveaxis(f, 0, ax)
    return f


def polygons(f, y0, x0, h):
    """Points and polygons of psi = 0, one per cell, and of the liquid part of the two end planes."""
    g = to_corners(f)                                          # corner [k, j, i] at y0 + 2h + k h, y0 + 2h + j h, x0 + i h
    org = np.array([x0, y0 + 2*h, y0 + 2*h]); n = g < 0
    s = sum(n[a:n.shape[0] - 1 + a, b:n.shape[1] - 1 + b, c:n.shape[2] - 1 + c].astype(int) for a, b, c in C)
    P, N, polys = [], [], []
    for k, j, i in zip(*np.nonzero((s > 0) & (s < 8))):
        v = [g[k + a, j + b, i + c] for a, b, c in C]; q = []
        for p, r in EDGES:
            if (v[p] < 0) != (v[r] < 0):
                w = v[p]/(v[p] - v[r]); q.append(C[p] + w*(C[r] - C[p]))
        q = np.array(q)[:, ::-1]
        nr = np.array([sum(v[m]*(2*C[m][2 - a] - 1) for m in range(8)) for a in range(3)]); nr /= np.linalg.norm(nr) + 1e-300
        t1 = np.cross(nr, np.eye(3)[np.argmin(np.abs(nr))]); t1 /= np.linalg.norm(t1); t2 = np.cross(nr, t1)
        r = q - q.mean(0); q = q[np.argsort(np.arctan2(r @ t2, r @ t1))]
        polys.append(range(len(P), len(P) + len(q))); P += list(org + h*(q + (i, j, k))); N.append(nr)
    for i, nx in ((0, -1.), (g.shape[2] - 1, 1.)):
        e = g[:, :, i]; m = e < 0
        s = m[1:, 1:].astype(int) + m[1:, :-1] + m[:-1, 1:] + m[:-1, :-1]
        for k, j in zip(*np.nonzero(s)):
            ring = [(0, 0), (0, 1), (1, 1), (1, 0)]; q = []
            for a in range(4):
                p, r = ring[a], ring[(a + 1) % 4]; vp, vr = e[k + p[0], j + p[1]], e[k + r[0], j + r[1]]
                if vp < 0:
                    q.append((i, j + p[1], k + p[0]))
                if (vp < 0) != (vr < 0):
                    w = vp/(vp - vr); q.append((i, j + p[1] + w*(r[1] - p[1]), k + p[0] + w*(r[0] - p[0])))
            polys.append(range(len(P), len(P) + len(q))); P += list(org + h*np.array(q, float)); N.append((nx, 0, 0))
    return np.array(P), polys, np.array(N)


def render(P, polys, N, size, line, camera):
    pts = vtk.vtkPoints(); pts.SetData(numpy_to_vtk(P, deep=1))
    def cells(rings):
        a = vtk.vtkCellArray(); flat = np.concatenate([[len(r), *r] for r in rings]).astype(np.int64)
        a.SetCells(len(rings), numpy_to_vtkIdTypeArray(flat, deep=1)); return a
    ren = vtk.vtkRenderer(); ren.SetBackground(1, 1, 1)
    L = np.array([-0.45, -0.62, 0.64]); L /= np.linalg.norm(L)
    col = np.clip(0.50 + 0.47*np.clip(N @ L, 0, 1), 0, 1)[:, None]*np.array([255, 255, 255.])
    body = vtk.vtkPolyData(); body.SetPoints(pts); body.SetPolys(cells(polys))
    body.GetCellData().SetScalars(numpy_to_vtk(col.astype(np.uint8), deep=1))
    wire = vtk.vtkPolyData(); wire.SetPoints(pts); wire.SetLines(cells([[*r, r[0]] for r in polys]))
    for data, lines in ((body, False), (wire, True)):
        m = vtk.vtkPolyDataMapper(); m.SetInputData(data); m.SetResolveCoincidentTopologyToPolygonOffset()
        if lines:
            m.ScalarVisibilityOff(); m.SetRelativeCoincidentTopologyLineOffsetParameters(-1.5, -1.5)
        a = vtk.vtkActor(); a.SetMapper(m); a.GetProperty().LightingOff()
        if lines:
            a.GetProperty().SetColor(0.13, 0.13, 0.13); a.GetProperty().SetLineWidth(line)
        ren.AddActor(a)
    c = ren.GetActiveCamera(); c.SetPosition(*camera["position"]); c.SetFocalPoint(*camera["focus"]); c.SetViewUp(0, 0, 1)
    c.SetViewAngle(camera["angle"]); ren.ResetCameraClippingRange()
    w = vtk.vtkRenderWindow(); w.SetOffScreenRendering(1); w.SetMultiSamples(0); w.SetSize(*size); w.AddRenderer(ren); w.Render()
    im = vtk.vtkWindowToImageFilter(); im.SetInput(w); im.ReadFrontBufferOff(); im.Update(); o = im.GetOutput()
    a = vtk_to_numpy(o.GetPointData().GetScalars()).reshape(size[1], size[0], -1)[::-1]
    return Image.fromarray(a[:, :, :3].copy())


def label(text, height):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import font_manager, mathtext
    b = io.BytesIO(); mathtext.math_to_image(text, b, prop=font_manager.FontProperties(size=20, family="serif", math_fontfamily="cm"), dpi=300)
    im = Image.open(b).convert("RGB"); return im.resize((im.width*height//im.height, height), Image.LANCZOS)


SIDE = {"position": (-3.4, -3.9, 2.2), "focus": (0.5, 0.0, -0.01), "angle": 11.6}
NECK = {"position": (-1.9, -2.3, 1.3), "focus": (0.02, 0.0, 0.0), "angle": 9.0}

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("npz"); p.add_argument("out"); p.add_argument("--times", nargs="+", type=float); p.add_argument("--columns", type=int, default=3)
    p.add_argument("--neck", nargs="*", type=float, default=[], help="times of the close-ups of the neck, appended as the last row")
    p.add_argument("--width", type=int, default=3000); p.add_argument("--line", type=float, default=0.55); a = p.parse_args()
    d = np.load(a.npz); n = sum(1 for k in d.files if k.endswith("_t") and k.startswith("snap"))
    have = [float(d[f"snap{m}_t"]) for m in range(n)]
    near = lambda q: int(np.argmin([abs(t - q) for t in have]))
    W = a.width//a.columns; H = int(0.60*W); SS = 3; text = int(0.055*W)
    rows = [[(near(q), SIDE) for q in (a.times or have)][s:s + a.columns] for s in range(0, len(a.times or have), a.columns)]
    if a.neck:
        rows.append([(near(q), NECK) for q in a.neck])
    page = Image.new("RGB", (a.width, len(rows)*(H + 2*text)), "white")
    for r, row in enumerate(rows):
        w = a.width//len(row) if row[0][1] is NECK else W
        for q, (m, camera) in enumerate(row):
            P, polys, N = polygons(*full(d, m))
            im = render(P, polys, N, (SS*(w - text if camera is NECK else w), SS*H), SS*a.line*(1.6 if camera is NECK else 1), camera)
            im = im.resize((im.width//SS, im.height//SS), Image.LANCZOS)
            x, y = q*w, r*(H + 2*text); page.paste(im, (x + (w - im.width)//2, y))
            l = label(r"$t/T_\sigma = %.2f$" % have[m], text); page.paste(l, (x + (w - l.width)//2, y + H + text//4))
            print("t/T %.2f: %d polygons" % (have[m], len(polys)))
    gray = Image.fromarray((np.round(np.asarray(page.convert("L"))/255*15)*17).astype(np.uint8))      # 16 levels, white stays white
    page = gray.quantize(16)
    page.save(a.out, optimize=True, dpi=(430, 430)); print(a.out, page.size)
