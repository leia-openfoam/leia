#!/usr/bin/env python3
"""inv-twophase: tables from the solver logs with the tpFO read-out.

Usage: tp_tab.py SECTION LABEL=dir_or_loglist [LABEL=...]
  dir: a run folder with log.solver.1..4 ; loglist: comma-separated logs.
SECTION: ens | hist | cls | q2 | all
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
                               it=[], res=[], sl=[], nint=None, tph=None, tpc=None)
                    steps.append(cur)
                elif cur is None:
                    continue
                elif 'Solving for p_rgh' in line:
                    m = re.search(r'Initial residual = (\S+), Final residual = (\S+), No Iterations (\d+)', line)
                    cur['res'].append(float(m.group(1))); cur['it'].append(int(m.group(3)))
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
    print('\n## Ensembles (members of one row differ only in the first deltaT; stored = the windowed run of an earlier round)\n')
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
            g = l.split('_')[0] if '_e' in l or l.endswith('stored') else l
            groups.setdefault(g, []).append(l)
        sec_spread(R, groups)
        pairs = []
        for g, labs in groups.items():
            e0 = [l for l in labs if l.endswith('_e0')]
            if e0: pairs += [(e0[0], l) for l in labs if l != e0[0]]
        sec_first_diff(R, pairs)
    if sec in ('steps', 'all'):
        sec_steps(R, list(R))
    if sec in ('hist', 'all'):
        sec_hist(R, [l for l in fo if l.endswith('_e0')] or fo[:3])
        sec_hist2(R, [l for l in fo if l.endswith('_e0')] or fo[:3])
    if sec in ('cls', 'all'):
        sec_cls(R, fo)
    if sec in ('q2', 'all'):
        sec_q2(R, fo)

if __name__ == '__main__':
    main()
