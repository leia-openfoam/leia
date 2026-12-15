#!/usr/bin/env python3
"""inv-twophase: tables from the solver logs with the tpFO read-out.

Usage: tp_tab.py SECTION LABEL=dir_or_loglist [LABEL=...]
  dir: a run folder with log.solver.1..4 ; loglist: comma-separated logs.
SECTION: ens | steps | hist | hist2 | det | cls | q2 | all
The first label is the reference of the ratios.
"""
import re, sys, os, math, glob, collections

CL = ['ATM', 'LIQ', 'BAND', 'ENTR', 'GRES', 'GFRAG', 'GFAR']

def logs_of(spec):
    if os.path.isdir(spec):
        return sorted(glob.glob(os.path.join(spec, 'log.solver.*')), key=lambda s: int(s.rsplit('.', 1)[1]))
    return spec.split(',')

def parse(files):
    steps = []; cur = None; co = aco = comean = None
    for wi, fn in enumerate(files):
        with open(fn, errors='replace') as f:
            for line in f:
                if line.startswith('Courant Number mean:'):
                    p = line.split(); comean = float(p[3]); co = float(p[5])
                elif line.startswith('Interface Courant Number mean:'):
                    aco = float(line.split()[6])
                elif line.startswith('Time = '):
                    cur = dict(t=float(line.split()[2]), co=co, aco=aco, comean=comean, win=wi + 1,
                               it=[], res=[], sl=[], nint=None, tph=None, tpc=None, tpw=None)
                    steps.append(cur)
                elif cur is None:
                    continue
                elif 'Solving for p_rgh' in line:
                    m = re.search(r'Initial residual = (\S+), Final residual = (\S+), No Iterations (\d+)', line)
                    cur['res'].append(float(m.group(1))); cur['it'].append(int(m.group(3)))
                    cur.setdefault('fres', []).append(float(m.group(2).rstrip(',')))
                elif line.startswith('time step continuity errors'):
                    cur['sl'].append(float(line.split()[8].rstrip(',')))
                elif line.startswith('davof:') and 'interface cells (' in line:
                    cur['nint'] = int(line.split()[1])
                elif line.startswith('TPH '):
                    p = line.split(); d = {}
                    i = 1
                    while i < len(p) and p[i] not in ('coCls',):
                        d[p[i]] = float(p[i + 1]); i += 2
                    for key in ('coCls', 'n25', 'uCls', 'nCls'):
                        j = p.index(key); d[key] = [float(x) for x in p[j + 1:j + 8]]
                    cur['tph'] = d
                elif line.startswith('TPW '):
                    p = line.split()
                    cur['tpw'] = {p[i]: float(p[i + 1]) for i in range(1, len(p) - 1, 2)}
                elif 'TPC t ' in line:
                    m = re.search(r'TPC t (\S+) Co (\S+) cls (\d) alpha (\S+) M (\S+) (\S+) (\S+) m (\S+) (\S+) (\S+) magU (\S+) U \((\S+) (\S+) (\S+)\) C \((\S+) (\S+) (\S+)\) wall (-?\d+) atm (\d) reach (\d)', line)
                    if m:
                        g = m.groups()
                        cur['tpc'] = dict(co=float(g[1]), cls=int(g[2]), alpha=float(g[3]), M=[float(x) for x in g[4:7]],
                                          m=[float(x) for x in g[7:10]], magU=float(g[10]), U=[float(x) for x in g[11:14]],
                                          C=[float(x) for x in g[14:17]], wall=int(g[17]), atm=int(g[18]), reach=int(g[19]))
    return [s for s in steps if s['it']]

def mean(x):
    x = [v for v in x if v is not None]
    return sum(x) / len(x) if x else float('nan')

def med(x, q=0.5):
    x = sorted(v for v in x if v is not None)
    if not x: return float('nan')
    return x[min(len(x) - 1, int(q * len(x)))]

def binsof(S, w=0.02):
    B = collections.OrderedDict()
    for s in S:
        B.setdefault(int(math.floor((s['t'] - 1e-9) / w)), []).append(s)
    return B

def rank(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]: j += 1
        for k in range(i, j + 1): r[o[k]] = 0.5 * (i + j) + 1
        i = j + 1
    return r

def spearman(x, y):
    pts = [(a, b) for a, b in zip(x, y) if a == a and b == b]
    if len(pts) < 5: return float('nan')
    rx = rank([p[0] for p in pts]); ry = rank([p[1] for p in pts])
    mx = mean(rx); my = mean(ry)
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    sxx = sum((a - mx) ** 2 for a in rx); syy = sum((b - my) ** 2 for b in ry)
    return sxy / math.sqrt(sxx * syy) if sxx > 0 and syy > 0 else float('nan')

def sec_ens(R):
    print('\n## Whole run and windows (steps / p_rgh iterations)\n')
    print('| row | steps w1 | w2 | w3 | w4 | steps total | ratio | p_rgh it | ratio | it per step | ratio | final corrector it per step | first step of last window |')
    print('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    ref = None
    for lab, S in R.items():
        w = [sum(1 for s in S if s['win'] == k) for k in (1, 2, 3, 4)]
        n = len(S); it = sum(sum(s['it']) for s in S); c3 = mean([s['it'][2] for s in S if len(s['it']) > 2])
        if ref is None: ref = (n, it)
        tend = S[-1]['t'] if S else float('nan')
        print(f"| {lab} | {w[0]} | {w[1]} | {w[2]} | {w[3]} | {n} | {n/ref[0]:.3f} | {it} | {it/ref[1]:.3f} | {it/n:.2f} | {(it/n)/(ref[1]/ref[0]):.3f} | {c3:.2f} | last t {tend:g} |")

def sec_spread(R, groups):
    print('\n## Ensembles (e0: the stored set-up. m1, m2, m3: alpha = 1 - 1e-4, 1 - 2e-4, 1 - 3e-4 in the top cell layer of the column at t = 0)\n')
    print('| ensemble | members | steps (each) | mean | (max - min) / mean | p_rgh it (each) | mean | spread | it per step (each) | mean | spread |')
    print('|---|---|---|---|---|---|---|---|---|---|---|')
    out = {}
    for g, labs in groups.items():
        labs = [l for l in labs if l in R]
        if not labs: continue
        n = [len(R[l]) for l in labs]; it = [sum(sum(s['it']) for s in R[l]) for l in labs]
        ps = [a / b for a, b in zip(it, n)]
        f = lambda v: (max(v) - min(v)) / mean(v)
        out[g] = (mean(n), mean(it), mean(ps), min(n), max(n), min(ps), max(ps))
        print(f"| {g} | {' '.join(labs)} | {' '.join(map(str, n))} | {mean(n):.0f} | {100*f(n):.1f} % | {' '.join(map(str, it))} | {mean(it):.0f} | {100*f(it):.1f} % | {' '.join(f'{v:.2f}' for v in ps)} | {mean(ps):.2f} | {100*f(ps):.1f} % |")
    gl = list(out)
    if len(gl) > 1:
        print()
        for g in gl[1:]:
            a, b = out[g], out[gl[0]]
            print(f"- {g} / {gl[0]}: steps of the means {a[0]/b[0]:.3f} (ranges {a[3]} to {a[4]} against {b[3]} to {b[4]}, overlap {'yes' if a[3] <= b[4] and b[3] <= a[4] else 'no'}), p_rgh iterations {a[1]/b[1]:.3f}, iterations per step {a[2]/b[2]:.3f} (ranges {a[5]:.2f} to {a[6]:.2f} against {b[5]:.2f} to {b[6]:.2f}, overlap {'yes' if a[5] <= b[6] and b[5] <= a[6] else 'no'})")

def sec_first_diff(R, pairs):
    print('\n## Decorrelation of the members: steps per 0.02 s\n')
    for a, b in pairs:
        if a not in R or b not in R: continue
        A = binsof(R[a]); B = binsof(R[b])
        first = None; rat = []
        for k in sorted(set(A) | set(B)):
            na, nb = len(A.get(k, [])), len(B.get(k, []))
            if first is None and na != nb: first = k
            if k * 0.02 >= 0.4 - 1e-9 and na and nb: rat.append(nb / na)
        fs = f'{first*0.02:.2f} to {(first+1)*0.02:.2f} s' if first is not None else 'never'
        print(f"- {b} against {a}: first bin with another step count {fs}. Per-bin step ratio after 0.4 s: min {min(rat):.2f}, median {med(rat):.2f}, max {max(rat):.2f}")

def sec_hist(R, labs):
    print('\n## Time histories per 0.02 s: steps, p_rgh iterations, class of the cell with the largest Courant number\n')
    print('Class columns: the leading class of the Courant cell in the bin with its share of the steps, then the second one. |U| is the median speed of the Courant cell in m/s.\n')
    labs = [l for l in labs if l in R]
    print('| t from | ' + ' | '.join(f'{l}: steps | {l}: p_rgh it | {l}: Courant cell | {l}: |U|' for l in labs) + ' |')
    print('|---|' + '---|' * (4 * len(labs)))
    BB = {l: binsof(R[l]) for l in labs}
    for k in sorted(set(k for b in BB.values() for k in b)):
        row = []
        for l in labs:
            S = BB[l].get(k, [])
            if not S: row.append(' | | | '); continue
            cnt = collections.Counter(s['tpc']['cls'] for s in S if s['tpc'])
            tot = sum(cnt.values())
            cs = ', '.join(f'{CL[c]} {v/tot:.2f}' for c, v in cnt.most_common(2)) if tot else 'no read-out'
            u = med([s['tpc']['magU'] for s in S if s['tpc']])
            row.append(f"{len(S)} | {sum(sum(s['it']) for s in S)} | {cs} | {u:.1f}")
        print(f'| {k*0.02:.2f} | ' + ' | '.join(row) + ' |')

def sec_hist2(R, labs):
    labs = [l for l in labs if l in R]
    print('\n## Time histories per 0.02 s: final corrector iterations per step (c3), enclosed gas cells (nEntr), kinetic energy of the gas in mJ (KEgas), largest |U| in gas cells in m/s (bin mean of the step maxima)\n')
    print('| t from | ' + ' | '.join(f'{l}: c3 | {l}: nEntr | {l}: KEgas | {l}: max U gas' for l in labs) + ' |')
    print('|---|' + '---|' * (4 * len(labs)))
    BB = {l: binsof([s for s in R[l] if s['tph']]) for l in labs}
    for k in sorted(set(k for b in BB.values() for k in b)):
        row = []
        for l in labs:
            S = BB[l].get(k, [])
            if not S: row.append(' | | | '); continue
            row.append(f"{mean([s['it'][2] for s in S if len(s['it']) > 2]):.1f} | {mean([s['tph']['nEntr'] for s in S]):.0f} | {1e3*mean([s['tph']['KEgas'] for s in S]):.1f} | {mean([max(s['tph']['uCls'][3:7]) for s in S]):.1f}")
        print(f'| {k*0.02:.2f} | ' + ' | '.join(row) + ' |')

def sec_steps(R, labs):
    labs = [l for l in labs if l in R]
    print('\n## Steps per 0.02 s of every run\n')
    print('| t from | ' + ' | '.join(labs) + ' |')
    print('|---|' + '---|' * len(labs))
    BB = {l: binsof(R[l]) for l in labs}
    for k in sorted(set(k for b in BB.values() for k in b)):
        print(f'| {k*0.02:.2f} | ' + ' | '.join(str(len(BB[l].get(k, []))) for l in labs) + ' |')
    print('\n## Time-weighted means over the whole run after 0.32 s of every run with the read-out\n')
    print('| row | steps after 0.32 s | KEgas (mJ) | KEliq (J) | mean over steps of the largest gas |U| (m/s) | time-mean of the largest gas |U| | nMid | nFrag | nEntr | c3 per step |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    for l in labs:
        T = [s for s in R[l] if s['tph'] and s['t'] > 0.32]
        if not T: continue
        w = sum(s['tph']['dt'] for s in T)
        tw = lambda f: sum(f(s) * s['tph']['dt'] for s in T) / w
        print(f"| {l} | {len(T)} | {1e3*tw(lambda s: s['tph']['KEgas']):.2f} | {tw(lambda s: s['tph']['KEliq']):.4f} | {mean([max(s['tph']['uCls'][3:7]) for s in T]):.2f} | {tw(lambda s: max(s['tph']['uCls'][3:7])):.2f} | {tw(lambda s: s['tph']['nMid']):.0f} | {tw(lambda s: s['tph']['nFrag']):.0f} | {tw(lambda s: s['tph']['nEntr']):.0f} | {mean([s['it'][2] for s in T if len(s['it']) > 2]):.2f} |")

def sec_sym(R, labs):
    labs = [l for l in labs if l in R and any(s['tph'] and 'asymZ' in s['tph'] for s in R[l])]
    if not labs: return
    print('\n## Loss of the z-symmetry: asymZ = odd moment of alpha about the mid plane in z over (liquid volume times width)\n')
    th = [1e-10, 1e-8, 1e-6, 1e-5, 1e-4, 1e-3]
    print('| row | ' + ' | '.join(f'first t with |asymZ| > {x:g}' for x in th) + ' | max |asymZ| up to 0.32 s | 0.32 to 0.5 s | 0.5 to 1 s | KEw / (KEgas + KEliq) time mean after 0.32 s (KEw includes the band) |')
    print('|---|' + '---|' * (len(th) + 4))
    for l in labs:
        T = [s for s in R[l] if s['tph'] and 'asymZ' in s['tph']]
        row = []
        for x in th:
            f = [s['t'] for s in T if abs(s['tph']['asymZ']) > x]
            row.append(f'{f[0]:.4f}' if f else 'never')
        mx = lambda a, b: max([abs(s['tph']['asymZ']) for s in T if a < s['t'] <= b] or [float('nan')])
        Q = [s for s in T if s['t'] > 0.32]
        w = sum(s['tph']['dt'] for s in Q)
        kw = sum(s['tph']['KEw'] / (s['tph']['KEgas'] + s['tph']['KEliq']) * s['tph']['dt'] for s in Q) / w if Q else float('nan')
        print(f'| {l} | ' + ' | '.join(row) + f' | {mx(0, 0.32):.2e} | {mx(0.32, 0.5):.2e} | {mx(0.5, 1.0):.2e} | {kw:.3f} |')

def sec_cls(R, labs):
    labs = [l for l in labs if l in R]
    print('\n## Class of the cell with the largest Courant number (share of the steps)\n')
    for name, sel in (('all steps after 0.32 s', lambda s, n: s['t'] > 0.32),
                      ('steps in bins with more than 100 steps (bursts)', lambda s, n: n > 100),
                      ('steps after 0.32 s in bins with at most 100 steps', lambda s, n: s['t'] > 0.32 and n <= 100)):
        print(f'\n### {name}\n')
        print('| row | steps | ' + ' | '.join(CL) + ' | gas (alpha < 0.01) | at a wall | median |U| | 90 % |U| | median alpha | largest alpha in 2 rings: median |')
        print('|---|---|' + '---|' * (len(CL) + 6))
        for l in labs:
            B = binsof(R[l]); T = []
            for k, S in B.items():
                T += [s for s in S if s['tpc'] and sel(s, len(S))]
            if not T: continue
            n = len(T); cnt = collections.Counter(s['tpc']['cls'] for s in T)
            gas = sum(1 for s in T if s['tpc']['alpha'] < 0.01) / n
            wall = sum(1 for s in T if s['tpc']['wall'] >= 0) / n
            print(f"| {l} | {n} | " + ' | '.join(f'{cnt.get(c, 0)/n:.3f}' for c in range(7)) +
                  f" | {gas:.3f} | {wall:.3f} | {med([s['tpc']['magU'] for s in T]):.2f} | {med([s['tpc']['magU'] for s in T], 0.9):.2f} | {med([s['tpc']['alpha'] for s in T]):.1e} | {med([s['tpc']['M'][1] for s in T]):.1e} |")
    print('\n### Time step and speed of the Courant cell by its class, all steps after 0.32 s (mean deltaT in 1e-4 s, median |U| in m/s)\n')
    print('| row | ' + ' | '.join(f'{c}: dt | {c}: |U|' for c in CL) + ' |')
    print('|---|' + '---|' * (2 * len(CL)))
    for l in labs:
        T = [s for s in R[l] if s['tpc'] and s['t'] > 0.32 and s['tph']]
        row = []
        for c in range(7):
            X = [s for s in T if s['tpc']['cls'] == c]
            row.append(f"{1e4*mean([s['tph']['dt'] for s in X]):.2f} | {med([s['tpc']['magU'] for s in X]):.1f}" if X else ' | ')
        print(f'| {l} | ' + ' | '.join(row) + ' |')
    print('\n### Largest Courant number of each class over the largest of all cells, mean over the steps after 0.32 s (1 = this class sets the step)\n')
    print('| row | ' + ' | '.join(CL) + ' |')
    print('|---|' + '---|' * len(CL))
    for l in labs:
        T = [s for s in R[l] if s['tph'] and s['t'] > 0.32]
        if not T: continue
        print(f'| {l} | ' + ' | '.join(f"{mean([s['tph']['coCls'][c]/s['tph']['Co'] for s in T]):.3f}" for c in range(7)) + ' |')
    print('\n### Where the Courant cell sits, steps after 0.32 s (share of the steps)\n')
    print('| row | x > 0.52 (right wall region) | x < 0.06 (left) | y > 0.52 (top) | y < 0.06 (bed) | obstacle region 0.27 < x < 0.34, y < 0.08 | z within 1 cell of a side wall |')
    print('|---|---|---|---|---|---|---|')
    for l in labs:
        T = [s['tpc'] for s in R[l] if s['tpc'] and s['t'] > 0.32]
        if not T: continue
        n = len(T); f = lambda c: sum(1 for p in T if c(p['C'])) / n
        print(f"| {l} | {f(lambda C: C[0] > 0.52):.3f} | {f(lambda C: C[0] < 0.06):.3f} | {f(lambda C: C[1] > 0.52):.3f} | {f(lambda C: C[1] < 0.06):.3f} | {f(lambda C: 0.27 < C[0] < 0.34 and C[1] < 0.08):.3f} | {f(lambda C: C[2] < 0.0064 or C[2] > 0.1022 - 0.0064):.3f} |")

def sec_q2(R, labs):
    labs = [l for l in labs if l in R]
    keys = ['nLow', 'nMid', 'nUp', 'nBand', 'nFrag', 'vFrag', 'nEntr', 'vEntr', 'nGasEntr', 'nRho10', 'KEgas', 'KEliq']
    for name, t0, t1 in (('0.26 to 0.5 s', 0.26, 0.5), ('0.5 to 1 s', 0.5, 1.0)):
        print(f'\n## What the pressure equation sees, time-weighted means over {name}\n')
        print('nLow: cells with alpha in (0, 1e-6]. nMid: (1e-6, 1 - 1e-6). nUp: [1 - 1e-6, 1). nBand: [0.01, 0.99]. nFrag, vFrag: cells with alpha >= 0.01 and no alpha > 0.5 within two face rings, and their liquid volume in m^3. nEntr, vEntr: cells with alpha < 0.5 not connected to the atmosphere through such cells, and their gas volume. nGasEntr: those with alpha < 0.01. nRho10: faces with a density ratio above 10. KE: kinetic energy in J in gas cells (alpha < 0.01) and liquid cells (alpha > 0.99). res1: initial residual of the first p_rgh solve. c3: iterations of the final corrector per step.\n')
        print('| row | ' + ' | '.join(keys) + ' | res1 | c3 | it per step | steps |')
        print('|---|' + '---|' * (len(keys) + 4))
        base = None
        for l in labs:
            T = [s for s in R[l] if s['tph'] and t0 < s['t'] <= t1 + 1e-9]
            if not T: continue
            wsum = sum(s['tph']['dt'] for s in T)
            v = [sum(s['tph'][k] * s['tph']['dt'] for s in T) / wsum for k in keys]
            r1 = sum(s['res'][0] * s['tph']['dt'] for s in T) / wsum
            c3 = mean([s['it'][2] for s in T if len(s['it']) > 2]); ips = mean([sum(s['it']) for s in T])
            if base is None: base = v + [r1, c3, ips, len(T)]
            print(f'| {l} | ' + ' | '.join(f'{x:.4g}' for x in v) + f' | {r1:.3e} | {c3:.1f} | {ips:.1f} | {len(T)} |')
            if base is not None and l != labs[0]:
                rr = [a / b if b else float('nan') for a, b in zip(v + [r1, c3, ips, len(T)], base)]
                print(f'| {l} / {labs[0]} | ' + ' | '.join(f'{x:.2f}' for x in rr) + ' |')
    print('\n## Spearman rank correlation over the 0.02 s bins after 0.3 s of the final corrector\'s iterations per step (bin mean) with bin means of\n')
    ck = ['nEntr', 'nGasEntr', 'vEntr', 'nRho10', 'nMid', 'nBand', 'nFrag', 'nLow', 'KEgas', 'KEliq', 'dt']
    print('| row | bins | ' + ' | '.join(ck) + ' | res1 | steps in bin | Co mean |')
    print('|---|---|' + '---|' * (len(ck) + 3))
    for l in labs:
        B = binsof([s for s in R[l] if s['tph'] and s['t'] > 0.3 and len(s['it']) > 2])
        y = [mean([s['it'][2] for s in S]) for S in B.values()]
        cols = [[mean([s['tph'][k] for s in S]) for S in B.values()] for k in ck]
        cols.append([mean([s['res'][0] for s in S]) for S in B.values()])
        cols.append([float(len(S)) for S in B.values()])
        cols.append([mean([s['comean'] for s in S]) for S in B.values()])
        print(f'| {l} | {len(y)} | ' + ' | '.join(f'{spearman(c, y):.2f}' for c in cols) + ' |')
    print('\n## Spearman rank correlation over the 0.02 s bins after 0.3 s of the steps per bin with bin means of\n')
    ck2 = ['nEntr', 'nGasEntr', 'nFrag', 'nMid', 'nRho10', 'KEgas', 'KEliq']
    print('| row | ' + ' | '.join(ck2) + ' | largest |U| in gas classes | largest |U| in LIQ |')
    print('|---|' + '---|' * (len(ck2) + 2))
    for l in labs:
        B = binsof([s for s in R[l] if s['tph'] and s['t'] > 0.3])
        y = [float(len(S)) for S in B.values()]
        cols = [[mean([s['tph'][k] for s in S]) for S in B.values()] for k in ck2]
        cols.append([mean([max(s['tph']['uCls'][3:7]) for s in S]) for S in B.values()])
        cols.append([mean([s['tph']['uCls'][1] for s in S]) for S in B.values()])
        print(f'| {l} | ' + ' | '.join(f'{spearman(c, y):.2f}' for c in cols) + ' |')

def grp_of(l):
    return l.split('_')[0] if ('_e' in l or '_m' in l or l.endswith('stored')) else l

def sec_ensmean(R, groups):
    gl = [g for g in groups if len([l for l in groups[g] if l in R and any(s['tph'] for s in R[l])]) >= 2]
    if len(gl) < 2: return
    a, b = gl[0], gl[1]
    M = {g: [l for l in groups[g] if any(s['tph'] for s in R[l])] for g in (a, b)}
    BB = {l: binsof(R[l]) for g in (a, b) for l in M[g]}
    def q(l, k, name):
        S = BB[l].get(k, [])
        if not S: return float('nan')
        if name == 'steps': return float(len(S))
        if name == 'it': return float(sum(sum(s['it']) for s in S))
        if name == 'c3': return mean([s['it'][2] for s in S if len(s['it']) > 2])
        if name == 'ug': return mean([max(s['tph']['uCls'][3:7]) for s in S if s['tph']])
        if name == 'KEgas': return 1e3 * mean([s['tph'][name] for s in S if s['tph']])
        return mean([s['tph'][name] for s in S if s['tph']])
    names = ['steps', 'it', 'c3', 'KEgas', 'ug', 'KEliq', 'nMid', 'nFrag', 'nEntr']
    fmt = {'steps': '{:.0f}', 'it': '{:.0f}', 'c3': '{:.1f}', 'KEgas': '{:.1f}', 'ug': '{:.1f}', 'KEliq': '{:.4f}', 'nMid': '{:.0f}', 'nFrag': '{:.0f}', 'nEntr': '{:.0f}'}
    keys = sorted(set(k for bb in BB.values() for k in bb))
    print(f'\n## Ensemble means per 0.02 s: {b} ({" ".join(M[b])}) against {a} ({" ".join(M[a])})\n')
    print('Each cell: mean of the members (smallest to largest member). sep: + if every member of the second ensemble is above every member of the first, - if below, blank if the ranges overlap or touch. KEgas in mJ, ug the largest |U| in gas cells in m/s (bin mean of the step maxima), it the p_rgh iterations of the bin, c3 the final corrector iterations per step.\n')
    show = ['steps', 'it', 'c3', 'KEgas', 'ug', 'nMid', 'nFrag']
    print('| t from | ' + ' | '.join(f'{a} {n} | {b} {n} | sep' for n in show) + ' |')
    print('|---|' + '---|' * (3 * len(show)))
    sepc = {n: [0, 0, 0] for n in names}
    acc = collections.OrderedDict()
    for k in keys:
        row = []
        for n in names:
            va = [q(l, k, n) for l in M[a]]; vb = [q(l, k, n) for l in M[b]]
            va = [v for v in va if v == v]; vb = [v for v in vb if v == v]
            if not va or not vb:
                if n in show: row.append(' | | ')
                continue
            sp = '+' if min(vb) > max(va) else ('-' if max(vb) < min(va) else '')
            sepc[n][0 if sp == '+' else (1 if sp == '-' else 2)] += 1
            if n in show:
                f = fmt[n]
                row.append(f"{f.format(mean(va))} ({f.format(min(va))} to {f.format(max(va))}) | {f.format(mean(vb))} ({f.format(min(vb))} to {f.format(max(vb))}) | {sp}")
            if n in ('steps', 'it'):
                acc.setdefault(k, {})[n] = (mean(va), mean(vb), sp)
        print(f'| {k*0.02:.2f} | ' + ' | '.join(row) + ' |')
    print(f'\n### Number of 0.02 s bins in which the ranges of the two ensembles are separated ({b} above / below / overlapping)\n')
    print('| quantity | above | below | overlap |'); print('|---|---|---|---|')
    for n in names:
        print(f'| {n} | {sepc[n][0]} | {sepc[n][1]} | {sepc[n][2]} |')
    print(f'\n### Where the excess of the ensemble mean accumulates ({b} minus {a})\n')
    print('| interval (s) | steps ' + a + ' | steps ' + b + ' | difference | share of the whole-run difference | of it in bins with separated ranges | p_rgh it ' + a + ' | p_rgh it ' + b + ' | difference | share |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    tot = {n: sum(acc[k][n][1] - acc[k][n][0] for k in acc if n in acc[k]) for n in ('steps', 'it')}
    for t0, t1 in ((0, 0.2), (0.2, 0.32), (0.32, 0.36), (0.36, 0.5), (0.5, 0.6), (0.6, 0.76), (0.76, 1.0), (0, 1.0)):
        ks = [k for k in acc if t0 - 1e-9 <= k * 0.02 < t1 - 1e-9]
        sa = sum(acc[k]['steps'][0] for k in ks); sb = sum(acc[k]['steps'][1] for k in ks)
        ssep = sum(acc[k]['steps'][1] - acc[k]['steps'][0] for k in ks if acc[k]['steps'][2])
        ia = sum(acc[k]['it'][0] for k in ks); ib = sum(acc[k]['it'][1] for k in ks)
        print(f"| {t0:g} to {t1:g} | {sa:.1f} | {sb:.1f} | {sb-sa:+.1f} | {(sb-sa)/tot['steps']:.2f} | {ssep:+.1f} | {ia:.0f} | {ib:.0f} | {ib-ia:+.0f} | {(ib-ia)/tot['it']:.2f} |")
    print(f'\n### Time-weighted means of the ensembles (mean, smallest to largest member)\n')
    qn = ['KEgas', 'KEliq', 'nLow', 'nMid', 'nUp', 'nBand', 'nFrag', 'nEntr', 'nRho10']
    for t0, t1 in ((0.2, 0.32), (0.32, 0.5), (0.5, 1.0)):
        print(f'\n{t0:g} to {t1:g} s\n')
        print('| ensemble | steps | c3 per step | largest gas |U| (mean over steps) | ' + ' | '.join(qn) + ' |')
        print('|---|---|---|---|' + '---|' * len(qn))
        vals = {}
        for g in (a, b):
            cols = []
            for l in M[g]:
                T = [s for s in R[l] if s['tph'] and t0 < s['t'] <= t1 + 1e-9]
                w = sum(s['tph']['dt'] for s in T)
                v = [float(len(T)), mean([s['it'][2] for s in T if len(s['it']) > 2]), mean([max(s['tph']['uCls'][3:7]) for s in T])]
                v += [sum(s['tph'][n] * s['tph']['dt'] for s in T) / w for n in qn]
                cols.append(v)
            vals[g] = cols
            print(f'| {g} | ' + ' | '.join(f'{mean([c[i] for c in cols]):.4g} ({min(c[i] for c in cols):.4g} to {max(c[i] for c in cols):.4g})' for i in range(len(cols[0]))) + ' |')
        r = []
        for i in range(len(vals[a][0])):
            xa = [c[i] for c in vals[a]]; xb = [c[i] for c in vals[b]]
            sp = '+' if min(xb) > max(xa) else ('-' if max(xb) < min(xa) else 'o')
            r.append((f'{mean(xb)/mean(xa):.3f}' if mean(xa) else '-') + f' {sp}')
        print(f'| {b} / {a} (o: ranges overlap) | ' + ' | '.join(r) + ' |')

def sec_limit(R, labs):
    labs = [l for l in labs if l in R]
    print('\n## Steps each class of cells would need alone: sum over the steps of (largest Courant number of the class) / (largest of all cells)\n')
    print('DERIVED estimate from the measured states of each run, not a run: the flow would differ under another limit. GAS: the four gas classes together (alpha < 0.01, without ATM). "band 0.5, all 1": sum of max(0.5, BAND share), the count under `maxAlphaCo 0.5` with `maxCo 1`.\n')
    print('| row | steps | ' + ' | '.join(CL) + ' | GAS | band 0.5, all 1 | steps after 0.32 s | BAND | LIQ | GAS | band 0.5, all 1 |')
    print('|---|---|' + '---|' * (len(CL) + 6))
    res = collections.OrderedDict()
    for l in labs:
        T = [s for s in R[l] if s['tph'] and s['tph']['Co'] > 0]
        def sums(T):
            c = [sum(s['tph']['coCls'][i] / s['tph']['Co'] for s in T) for i in range(7)]
            g = sum(max(s['tph']['coCls'][3:7]) / s['tph']['Co'] for s in T)
            h = sum(max(0.5, s['tph']['coCls'][2] / s['tph']['Co']) for s in T)
            return c, g, h
        c, g, h = sums(T); T2 = [s for s in T if s['t'] > 0.32]; c2, g2, h2 = sums(T2)
        res[l] = [float(len(T))] + c + [g, h, float(len(T2)), c2[2], c2[1], g2, h2]
        print(f'| {l} | ' + ' | '.join(f'{v:.0f}' for v in res[l]) + ' |')
    G = collections.OrderedDict()
    for l in labs: G.setdefault(grp_of(l), []).append(l)
    gl = [g for g in G if len(G[g]) >= 2]
    if len(gl) >= 2:
        a, b = gl[0], gl[1]
        for g in (a, b):
            print(f'| {g} mean | ' + ' | '.join(f'{mean([res[l][i] for l in G[g]]):.0f}' for i in range(len(res[G[g][0]]))) + ' |')
        r = []
        for i in range(len(res[G[a][0]])):
            xa = [res[l][i] for l in G[a]]; xb = [res[l][i] for l in G[b]]
            sp = '+' if min(xb) > max(xa) else ('-' if max(xb) < min(xa) else 'o')
            r.append(f'{mean(xb)/mean(xa):.3f} {sp}')
        print(f'| {b} / {a} (+, -: ranges separated, o: overlap) | ' + ' | '.join(r) + ' |')

def sec_conv(R, labs):
    labs = [l for l in labs if l in R]
    L = math.log10
    print('\n## The final p_rgh corrector (tolerance 1e-9, relTol 0): where it starts and how fast it converges\n')
    print('log r0: mean over the steps of log10 of the initial residual of the final corrector. log rn: the same of its final residual. rate: decades of residual per iteration, sum of (log r0 - log rn) over sum of iterations. c3: iterations per step. "from start": (log r0 of the row - log r0 of the first row) / rate of the first row, the iterations the higher start alone would cost. "from rate": the rest of the difference in c3.\n')
    G = collections.OrderedDict()
    for l in labs: G.setdefault(grp_of(l), []).append(l)
    for t0, t1 in ((0.0, 0.2), (0.2, 0.32), (0.32, 0.5), (0.5, 1.0), (0.0, 1.0)):
        print(f'\n{t0:g} to {t1:g} s\n')
        print('| row | steps | c3 | log r0 | log rn | rate | c3 - first row | from start | from rate | corrector 1: it, log r0 | corrector 2: it, log r0 |')
        print('|---|---|---|---|---|---|---|---|---|---|---|')
        base = None; rows = {}
        for l in labs:
            T = [s for s in R[l] if t0 < s['t'] <= t1 + 1e-9 and len(s['it']) > 2 and len(s.get('fres', [])) > 2 and s['res'][2] > 0 and s['fres'][2] > 0]
            if not T: continue
            c3 = mean([s['it'][2] for s in T]); l0 = mean([L(s['res'][2]) for s in T]); ln = mean([L(s['fres'][2]) for s in T])
            rate = sum(L(s['res'][2]) - L(s['fres'][2]) for s in T) / max(1, sum(s['it'][2] for s in T))
            c1 = mean([s['it'][0] for s in T]); c2 = mean([s['it'][1] for s in T])
            l1 = mean([L(s['res'][0]) for s in T if s['res'][0] > 0]); l2 = mean([L(s['res'][1]) for s in T if s['res'][1] > 0])
            rows[l] = (len(T), c3, l0, ln, rate, c1, l1, c2, l2)
            if base is None: base = rows[l]
            fs = (l0 - base[2]) / base[4]
            print(f'| {l} | {len(T)} | {c3:.2f} | {l0:.3f} | {ln:.3f} | {rate:.4f} | {c3-base[1]:+.2f} | {fs:+.2f} | {c3-base[1]-fs:+.2f} | {c1:.2f}, {l1:.3f} | {c2:.2f}, {l2:.3f} |')
        gl = [g for g in G if len([l for l in G[g] if l in rows]) >= 2]
        if len(gl) >= 2:
            a, b = gl[0], gl[1]
            ma = [mean([rows[l][i] for l in G[a] if l in rows]) for i in range(9)]
            mb = [mean([rows[l][i] for l in G[b] if l in rows]) for i in range(9)]
            def sp(i):
                xa = [rows[l][i] for l in G[a] if l in rows]; xb = [rows[l][i] for l in G[b] if l in rows]
                return '+' if min(xb) > max(xa) else ('-' if max(xb) < min(xa) else 'o')
            fs = (mb[2] - ma[2]) / ma[4]
            print(f'| {a} mean | {ma[0]:.0f} | {ma[1]:.2f} | {ma[2]:.3f} | {ma[3]:.3f} | {ma[4]:.4f} | | | | {ma[5]:.2f}, {ma[6]:.3f} | {ma[7]:.2f}, {ma[8]:.3f} |')
            print(f'| {b} mean (+, -: ranges separated from {a}, o: overlap) | {mb[0]:.0f} {sp(0)} | {mb[1]:.2f} {sp(1)} | {mb[2]:.3f} {sp(2)} | {mb[3]:.3f} | {mb[4]:.4f} {sp(4)} | {mb[1]-ma[1]:+.2f} | {fs:+.2f} | {mb[1]-ma[1]-fs:+.2f} | {mb[5]:.2f} {sp(5)}, {mb[6]:.3f} {sp(6)} | {mb[7]:.2f} {sp(7)}, {mb[8]:.3f} {sp(8)} |')

def sec_w(R, labs):
    labs = [l for l in labs if l in R and any(s.get('tpw') for s in R[l])]
    if not labs: return
    print('\n## Second read-out (TPW): steps the cells away from the walls would need alone\n')
    print('Sum over the steps of (largest Courant number of the set) / (largest of all cells). noZ: cells not within one cell of a z side wall. Z: the two cell layers at the z side walls (12.5 % of the cells). noWall: cells without a wall face. wall: cells with a wall face.\n')
    print('| row | span | steps | noZ | Z | noWall | wall | noZ / steps | Z / steps | noWall / steps | wall / steps |')
    print('|---|---|---|---|---|---|---|---|---|---|---|')
    for l in labs:
        for name, t0, t1 in (('whole run', 0, 1), ('after 0.32 s', 0.32, 1), ('0.6 to 0.76 s', 0.6, 0.76)):
            T = [s for s in R[l] if s.get('tpw') and s['tph'] and s['tph']['Co'] > 0 and t0 < s['t'] <= t1 + 1e-9]
            if not T: continue
            n = len(T); v = [sum(s['tpw'][k] / s['tph']['Co'] for s in T) for k in ('coNoZ', 'coZ', 'coNoWall', 'coWall')]
            print(f'| {l} | {name} | {n} | ' + ' | '.join(f'{x:.0f}' for x in v) + ' | ' + ' | '.join(f'{x/n:.3f}' for x in v) + ' |')
    print('\n## Second read-out: the phase before the impact per 0.02 s\n')
    print('KEg0: kinetic energy in mJ of the cells with alpha <= 1e-6 at the gas density. KEg1: of the cells with 1e-6 < alpha < 0.01 at the mixture density. KEgP: gas part of all cells, sum of (1 - alpha) rho2 |U|^2 V / 2. yTip, xTip: largest y (for x > 0.33) and x of the cells with alpha > 0.5, in m (bin mean). yTip01, xTip01: the same with alpha > 0.01. vTongue: liquid volume in x > 0.33, y > 0.06 in 1e-6 m^3. nBandT, nFullT: cells there with 0.01 <= alpha <= 0.99 and with alpha > 0.99.\n')
    cols = [('KEg0', 1e3, '.2f'), ('KEg1', 1e3, '.2f'), ('KEgasPart', 1e3, '.2f'), ('uGasNoZ', 1, '.2f'), ('uGasZ', 1, '.2f'), ('yTip', 1, '.4f'), ('xTip', 1, '.4f'), ('yTip01', 1, '.4f'), ('xTip01', 1, '.4f'), ('vTongue', 1e6, '.1f'), ('nBandT', 1, '.0f'), ('nFullT', 1, '.0f')]
    for l in labs:
        print(f'\n### {l}\n')
        print('| t from | steps | ' + ' | '.join(c[0] for c in cols) + ' |'); print('|---|---|' + '---|' * len(cols))
        B = binsof([s for s in R[l] if s.get('tpw')])
        for k in sorted(B):
            if not (0.12 - 1e-9 <= k * 0.02 < 0.38 - 1e-9): continue
            S = B[k]
            print(f'| {k*0.02:.2f} | {len(S)} | ' + ' | '.join(format(f * mean([s['tpw'][n] for s in S]), fm) for n, f, fm in cols) + ' |')
    print('\n## Second read-out: time-weighted means\n')
    print('KE in mJ. nThin1, vThin1: cells with 0.01 <= alpha <= 0.99 and no alpha > 0.99 within one face ring, and their liquid volume in 1e-6 m^3. nThin2, vThin2: within two face rings. Shares in the z side-wall layers (0.125 for a z-invariant state): of KEg0, of the band cells, of the liquid volume.\n')
    c2 = [('KEg0', 1e3), ('KEg1', 1e3), ('KEgasPart', 1e3), ('KEliqPart', 1e3), ('nThin1', 1), ('vThin1', 1e6), ('nThin2', 1), ('vThin2', 1e6), ('uGasNoZ', 1), ('uGasZ', 1)]
    for t0, t1 in ((0.2, 0.32), (0.32, 0.5), (0.5, 1.0)):
        print(f'\n{t0:g} to {t1:g} s\n')
        print('| row | ' + ' | '.join(c[0] for c in c2) + ' | KEg0 share Z | band share Z | liquid share Z |'); print('|---|' + '---|' * (len(c2) + 3))
        base = None
        for l in labs:
            T = [s for s in R[l] if s.get('tpw') and s['tph'] and t0 < s['t'] <= t1 + 1e-9]
            if not T: continue
            w = sum(s['tpw']['dt'] for s in T); tw = lambda f: sum(f(s) * s['tpw']['dt'] for s in T) / w
            v = [f * tw(lambda s: s['tpw'][n]) for n, f in c2]
            v += [tw(lambda s: s['tpw']['KEg0Z']) / tw(lambda s: s['tpw']['KEg0']), tw(lambda s: s['tpw']['nBandZ']) / tw(lambda s: s['tph']['nBand']), tw(lambda s: s['tpw']['vLiqZ']) / tw(lambda s: s['tph']['vAll'])]
            print(f'| {l} | ' + ' | '.join(f'{x:.4g}' for x in v) + ' |')
            if base is None: base = v
            else: print(f'| {l} / {labs[0]} | ' + ' | '.join((f'{a/b:.3f}' if b else '-') for a, b in zip(v, base)) + ' |')

def sec_s0(R, labs):
    labs = [l for l in labs if l in R and any(s.get('tpw') for s in R[l])]
    if len(labs) < 2: return
    L = math.log10
    print('\n## Round 3: surface tension off (rows *_s0, sigma 0) against sigma 0.07, rows in pairs (reference, KCXL)\n')
    print('Time-weighted means, KE in mJ, vThin in 1e-6 m^3. c3: final corrector iterations per step. log r0, rate: its initial residual and decades per iteration. ug: largest |U| in gas cells, mean over the steps, m/s.\n')
    names = ['steps', 'c3', 'log r0', 'rate', 'KEg0', 'KEg1', 'KEgasPart', 'KEliqPart', 'nBand', 'nThin1', 'vThin1', 'nThin2', 'vThin2', 'ug']
    for t0, t1 in ((0.0, 0.2), (0.2, 0.32), (0.32, 0.36), (0.36, 0.5)):
        print(f'\n{t0:g} to {t1:g} s\n')
        print('| row | ' + ' | '.join(names) + ' |'); print('|---|' + '---|' * len(names))
        vals = {}
        for l in labs:
            T = [s for s in R[l] if s.get('tpw') and s['tph'] and t0 < s['t'] <= t1 + 1e-9 and len(s['it']) > 2 and s['res'][2] > 0 and s['fres'][2] > 0]
            if not T: continue
            w = sum(s['tpw']['dt'] for s in T); tw = lambda f: sum(f(s) * s['tpw']['dt'] for s in T) / w
            v = [float(len(T)), mean([s['it'][2] for s in T]), mean([L(s['res'][2]) for s in T]),
                 sum(L(s['res'][2]) - L(s['fres'][2]) for s in T) / max(1, sum(s['it'][2] for s in T)),
                 1e3 * tw(lambda s: s['tpw']['KEg0']), 1e3 * tw(lambda s: s['tpw']['KEg1']), 1e3 * tw(lambda s: s['tpw']['KEgasPart']), 1e3 * tw(lambda s: s['tpw']['KEliqPart']),
                 tw(lambda s: s['tph']['nBand']), tw(lambda s: s['tpw']['nThin1']), 1e6 * tw(lambda s: s['tpw']['vThin1']), tw(lambda s: s['tpw']['nThin2']), 1e6 * tw(lambda s: s['tpw']['vThin2']),
                 mean([max(s['tph']['uCls'][3:7]) for s in T])]
            vals[l] = v
            print(f'| {l} | ' + ' | '.join(f'{x:.4g}' for x in v) + ' |')
        for i in range(0, len(labs) - 1, 2):
            a, b = labs[i], labs[i + 1]
            if a in vals and b in vals:
                print(f'| {b} / {a} (log r0: difference) | ' + ' | '.join((f'{y-x:+.3f}' if n == 'log r0' else (f'{y/x:.3f}' if x else '-')) for n, x, y in zip(names, vals[a], vals[b])) + ' |')
        for a, b in ((labs[0], labs[2]), (labs[1], labs[3])) if len(labs) >= 4 else ():
            if a in vals and b in vals:
                print(f'| {b} / {a} (log r0: difference) | ' + ' | '.join((f'{y-x:+.3f}' if n == 'log r0' else (f'{y/x:.3f}' if x else '-')) for n, x, y in zip(names, vals[a], vals[b])) + ' |')
    print('\n### Steps and largest gas speed (bin mean of the step maxima, m/s) per 0.02 s\n')
    print('| t from | ' + ' | '.join(f'{l}: steps | {l}: ug | {l}: p_rgh it' for l in labs) + ' |'); print('|---|' + '---|' * (3 * len(labs)))
    BB = {l: binsof([s for s in R[l] if s['tph']]) for l in labs}
    for k in sorted(set(k for b in BB.values() for k in b)):
        if not (0.18 - 1e-9 <= k * 0.02 < 0.5 - 1e-9): continue
        row = []
        for l in labs:
            S = BB[l].get(k, [])
            row.append(f"{len(S)} | {mean([max(s['tph']['uCls'][3:7]) for s in S]):.1f} | {sum(sum(s['it']) for s in S)}" if S else ' | | ')
        print(f'| {k*0.02:.2f} | ' + ' | '.join(row) + ' |')
    print('\n### Steps and p_rgh iterations to 0.5 s\n')
    print('| row | steps to 0.26 s | 0.26 to 0.5 s | p_rgh it to 0.26 s | 0.26 to 0.5 s |'); print('|---|---|---|---|---|')
    for l in labs:
        A = [s for s in R[l] if s['t'] <= 0.26 + 1e-9]; B = [s for s in R[l] if 0.26 + 1e-9 < s['t'] <= 0.5 + 1e-9]
        print(f"| {l} | {len(A)} | {len(B)} | {sum(sum(s['it']) for s in A)} | {sum(sum(s['it']) for s in B)} |")

def sec_det(R, labs):
    labs = [l for l in labs if l in R]
    print('\n## The phase before the impact, per 0.02 s from 0.10 to 0.36 s (the members of one row are identical in step count until 0.30 s)\n')
    print('KEgas mJ, KEliq J (alpha > 0.99), KEband = total minus gas minus liquid is not printed. u: largest |U| of the class in m/s (bin mean of step maxima). xCo, yCo: median position of the cell with the largest Courant number.\n')
    cols = ['steps', 'KEgas', 'KEliq', 'uLIQ', 'uBAND', 'uGRES', 'uGFRAG', 'uGFAR', 'nLow', 'nMid', 'nBand', 'nFrag', 'cls', 'xCo', 'yCo']
    for l in labs:
        print(f'\n### {l}\n')
        print('| t from | ' + ' | '.join(cols) + ' |'); print('|---|' + '---|' * len(cols))
        B = binsof([s for s in R[l] if s['tph']])
        for k in sorted(B):
            if not (0.10 - 1e-9 <= k * 0.02 < 0.36 - 1e-9): continue
            S = B[k]; h = lambda n: mean([s['tph'][n] for s in S]); u = lambda c: mean([s['tph']['uCls'][c] for s in S])
            P = [s['tpc'] for s in S if s['tpc']]
            cnt = collections.Counter(p['cls'] for p in P); tot = sum(cnt.values())
            cs = ', '.join(f'{CL[c]} {v/tot:.2f}' for c, v in cnt.most_common(2)) if tot else ''
            print(f"| {k*0.02:.2f} | {len(S)} | {1e3*h('KEgas'):.2f} | {h('KEliq'):.4f} | {u(1):.2f} | {u(2):.2f} | {u(4):.2f} | {u(5):.2f} | {u(6):.2f} | {h('nLow'):.0f} | {h('nMid'):.0f} | {h('nBand'):.0f} | {h('nFrag'):.0f} | {cs} | {med([p['C'][0] for p in P]):.3f} | {med([p['C'][1] for p in P]):.3f} |")

def main():
    sec = sys.argv[1]
    R = collections.OrderedDict()
    for a in sys.argv[2:]:
        lab, spec = a.split('=', 1)
        R[lab] = parse(logs_of(spec))
    fo = [l for l in R if any(s['tph'] for s in R[l])]
    if sec in ('ens', 'all'):
        sec_ens(R)
        groups = collections.OrderedDict()
        for l in R:
            groups.setdefault(grp_of(l), []).append(l)
        sec_spread(R, groups)
        sec_ensmean(R, groups)
        pairs = []
        for g, labs in groups.items():
            e0 = [l for l in labs if l.endswith('_e0')]
            if e0: pairs += [(e0[0], l) for l in labs if l != e0[0]]
        sec_first_diff(R, pairs)
    if sec in ('steps', 'all', 'ens'):
        sec_steps(R, list(R))
        sec_sym(R, fo)
    if sec in ('hist', 'all'):
        sec_hist(R, [l for l in fo if l.endswith('_e0')] or fo[:3])
        sec_hist2(R, [l for l in fo if l.endswith('_e0')] or fo[:3])
    if sec == 'hist2':
        sec_hist2(R, fo)
    if sec in ('conv', 'all'):
        sec_conv(R, fo)
    if sec == 'w':
        sec_ens(R)
        sec_w(R, list(R))
    if sec == 's0':
        sec_s0(R, list(R))
    if sec in ('det', 'all'):
        sec_det(R, [l for l in fo if l.endswith('_e0')] or fo[:3])
    if sec in ('cls', 'all'):
        sec_cls(R, fo)
        sec_limit(R, fo)
    if sec in ('q2', 'all'):
        sec_q2(R, fo)

if __name__ == '__main__':
    main()
