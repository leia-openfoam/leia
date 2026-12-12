#!/usr/bin/env python3
"""Field tool of investigation convex256 (pure python, no numpy).
Usage: ft.py N case1 case2 ... --times t1 t2 ...   (cases are run directories; the first is the reference of the differences)
For every case and time: alpha (global, via cellProcAddressing when decomposed).
Prints: centroid check of t=0, E_shape against t=0 per time (sum |a-a0| V), pairwise differences against case1 with
location (centroid, radius from the domain centre (0.5,0.5), 8x8 block sums), polar-sector split of the end error,
and an ASCII map (N/4 x N/4) of the last time with the difference blocks marked.
"""
import sys, os, re, math

def read_list(path):
    txt = open(path).read()
    i = txt.find('internalField')
    mu = re.compile(r'internalField\s+uniform\s+([^;]+);').search(txt)
    if mu:
        return ('uniform', mu.group(1))
    if i < 0:
        i = txt.find('FoamFile')
        i = txt.find('}', i) + 1
    m = re.compile(r'(\d+)\s*\(').search(txt, i)
    n = int(m.group(1))
    j = m.end()
    k = txt.find(')', j)
    vals = txt[j:k].split()
    assert len(vals) == n, (path, n, len(vals))
    return vals

def times_of(d):
    out = {}
    for t in os.listdir(d):
        try:
            out[float(t)] = t
        except ValueError:
            pass
    return out

def field(case, t, name, ncell):
    a = [0.0] * ncell
    procs = sorted([p for p in os.listdir(case) if p.startswith('processor')])
    if procs:
        for p in procs:
            pd = os.path.join(case, p)
            tm = times_of(pd)
            key = min(tm, key=lambda x: abs(x - t))
            if abs(key - t) > 4e-3:
                return None
            addr = [int(x) for x in read_list(os.path.join(pd, 'constant/polyMesh/cellProcAddressing'))]
            v = read_list(os.path.join(pd, tm[key], name))
            if isinstance(v, tuple):
                v = [v[1]] * len(addr)
            for c, x in zip(addr, v):
                a[c] = float(x)
    else:
        tm = times_of(case)
        key = min(tm, key=lambda x: abs(x - t))
        if abs(key - t) > 4e-3:
            return None
        v = read_list(os.path.join(case, tm[key], name))
        a = [float(x) for x in v]
    return a

def main():
    args = sys.argv[1:]
    N = int(args[0])
    opts = {}
    cur = None
    cases = []
    for a in args[1:]:
        if a.startswith('--'):
            cur = a[2:]
            opts[cur] = []
        elif cur is None:
            cases.append(a)
        else:
            opts[cur].append(a)
    times = [float(x) for x in opts['times']]
    zoom = [float(x) for x in opts.get('zoom', [])]
    ztimes = [float(x) for x in opts.get('ztimes', [])]
    nomap = 'nomap' in opts
    nc = N * N
    h = 1.0 / N
    V = h * h * h
    xc = [((c % N) + 0.5) * h for c in range(nc)]
    zc = [((c // N) + 0.5) * h for c in range(nc)]
    a0 = field(cases[0], 0.0, 'alpha.water', nc)
    s = sum(a0)
    print('t=0 check: volume %.6e centroid (%.5f, %.5f)' % (s * V, sum(a * x for a, x in zip(a0, xc)) / s, sum(a * z for a, z in zip(a0, zc)) / s))
    F = {}
    for c in cases:
        for t in times:
            F[(c, t)] = field(c, t, 'alpha.water', nc)
    print('\n## E_shape against t = 0 (sum |a - a0| V) per time')
    for c in cases:
        print(c, ' '.join('t%.2f %.6e' % (t, sum(abs(a - b) for a, b in zip(F[(c, t)], a0)) * V) if F[(c, t)] else 't%.2f -' % t for t in times))
    ref = cases[0]
    nb = 8
    for c in cases[1:]:
        print('\n## difference', c, 'minus', ref)
        for t in times:
            A, B = F[(c, t)], F[(ref, t)]
            if A is None or B is None:
                continue
            d = [abs(x - y) for x, y in zip(A, B)]
            D = sum(d)
            if D == 0:
                print('t %.3f D 0' % t)
                continue
            cx = sum(w * x for w, x in zip(d, xc)) / D
            cz = sum(w * z for w, z in zip(d, zc)) / D
            blk = {}
            for i, w in enumerate(d):
                if w > 0:
                    b = (int(xc[i] * nb), int(zc[i] * nb))
                    blk[b] = blk.get(b, 0) + w
            top = sorted(blk.items(), key=lambda kv: -kv[1])[:6]
            ncell = sum(1 for w in d if w > 1e-6)
            mx = max(d)
            print('t %.3f D %.4e (cell volumes %.2f) cells>1e-6 %d max %.3e centroid (%.3f, %.3f) r_centre %.3f top blocks(1/8): %s' % (
                t, D * V, D, ncell, mx, cx, cz, math.hypot(cx - 0.5, cz - 0.5),
                ', '.join('(%d,%d) %.0f%%' % (b[0], b[1], 100 * w / D) for b, w in top)))
    tl = times[-1]
    print('\n## end error by polar sector around (0.5, 0.75), t = %.3f, 8 sectors of 45 deg from +x counter-clockwise (x right, z up)' % tl)
    for c in cases:
        A = F[(c, tl)]
        sec = [0.0] * 8
        for i in range(nc):
            e = abs(A[i] - a0[i])
            if e > 0:
                ang = math.atan2(zc[i] - 0.75, xc[i] - 0.5) % (2 * math.pi)
                sec[int(ang / (math.pi / 4)) % 8] += e * V
        print('%-60s %s total %.4e' % (c, ' '.join('%.3e' % x for x in sec), sum(sec)))
    # zoomed maps at one cell (alpha decile 0-9, '#' above 0.99, '.' below 1e-3 but above 1e-8, ' ' below 1e-8)
    if zoom:
        i0, i1 = int(zoom[0] * N), int(zoom[1] * N)
        k0, k1 = int(zoom[2] * N), int(zoom[3] * N)
        for t in ztimes:
            G = [(c, F.get((c, t)) or field(c, t, 'alpha.water', nc)) for c in cases]
            G = [(c, A) for c, A in G if A is not None]
            print('\n## zoom x %.3f-%.3f z %.3f-%.3f at t = %.3f, columns: %s' % (zoom[0], zoom[1], zoom[2], zoom[3], t, ' | '.join(c.split('/')[-1] for c, _ in G)))
            for kz in range(k1 - 1, k0 - 1, -1):
                parts = []
                for c, A in G:
                    s = []
                    for ix in range(i0, i1):
                        v = A[kz * N + ix]
                        s.append('#' if v > 0.99 else (str(min(9, int(v * 10))) if v >= 1e-3 else ('.' if v > 1e-8 else ' ')))
                    parts.append(''.join(s))
                print(' | '.join(parts))
    if nomap:
        return
    # ASCII maps
    for t in times:
        A = F[(cases[-1], t)]
        B = F[(ref, t)]
        if A is None or B is None:
            continue
        m = 4
        nm = N // m
        print('\n## map at t = %.3f of %s (# full, + partial, . empty; D marks blocks where |%s - %s| sums above 0.02 cell volumes)' % (t, cases[-1], cases[-1], ref))
        for kz in range(nm - 1, -1, -1):
            row = []
            for ix in range(nm):
                sa = 0.0
                sd = 0.0
                for dz in range(m):
                    for dx in range(m):
                        c = (kz * m + dz) * N + ix * m + dx
                        sa += A[c]
                        sd += abs(A[c] - B[c])
                sa /= m * m
                if sd > 0.02:
                    row.append('D')
                elif sa > 0.5:
                    row.append('#')
                elif sa > 1e-3:
                    row.append('+')
                else:
                    row.append('.')
            print(''.join(row))

main()
