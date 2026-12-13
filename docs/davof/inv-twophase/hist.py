#!/usr/bin/env python3
"""inv-twophase: time histories from stored dam-break solver logs (no new run).

Usage: hist.py BIN LABEL=log1,log2,... [LABEL=...]
Per bin of width BIN in time: steps, p_rgh iterations (total and per corrector),
mean initial residual of the first p_rgh solve, mean 'sum local' continuity error
after the first solve, mean of the mean Courant number, share of steps whose
largest Courant number sits in a cell with 0.01 <= alpha <= 0.99 (interface
Courant max == Courant max), mean interface-cell count (DAVOF rows only).
A step is attributed to the bin of its 'Time =' value.
"""
import re, sys, math, collections

def parse(files):
    steps = []
    cur = None
    co = aco = comean = None
    for fn in files:
        with open(fn, errors='replace') as f:
            for line in f:
                if line.startswith('Courant Number mean:'):
                    p = line.split(); comean = float(p[3]); co = float(p[5])
                elif line.startswith('Interface Courant Number mean:'):
                    aco = float(line.split()[6])
                elif line.startswith('Time = '):
                    cur = dict(t=float(line.split()[2]), co=co, aco=aco, comean=comean,
                               it=[], res=[], sl=[], nint=None, amin=None, amax=None)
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
                elif line.startswith('isoAdvection: After conservative bounding'):
                    m = re.search(r'min\(alpha\) = (\S+), max\(alpha\) = 1 \+ (\S+)', line)
                    cur['amin'] = float(m.group(1)); cur['amax'] = float(m.group(2))
    # drop steps without three pressure solves (cut at a window end)
    return [s for s in steps if len(s['it']) >= 1]

def bins(steps, w):
    B = collections.OrderedDict()
    for s in steps:
        k = int(math.floor((s['t'] - 1e-9) / w))
        B.setdefault(k, []).append(s)
    return B

def mean(x):
    x = [v for v in x if v is not None]
    return sum(x) / len(x) if x else float('nan')

def main():
    w = float(sys.argv[1])
    rows = collections.OrderedDict()
    for a in sys.argv[2:]:
        lab, fl = a.split('=')
        rows[lab] = bins(parse(fl.split(',')), w)
    keys = sorted(set(k for r in rows.values() for k in r))
    for lab, B in rows.items():
        print(f'\n### {lab}\n')
        print('| t from | t to | steps | p_rgh it | it/step | it c1 | it c2 | it c3 | res1 | sumLocal1 | Co mean | maxCo in band (share) | alphaCo max mean | interface cells | min alpha (min) | max alpha - 1 (max) |')
        print('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
        tot = [0, 0]
        for k in keys:
            S = B.get(k, [])
            if not S: continue
            n = len(S); it = sum(sum(s['it']) for s in S); tot[0] += n; tot[1] += it
            c = [mean([s['it'][i] for s in S if len(s['it']) > i]) for i in range(3)]
            band = mean([1.0 if (s['co'] is not None and s['aco'] is not None and abs(s['co'] - s['aco']) <= 1e-6 * s['co']) else 0.0 for s in S if s['co']])
            print(f"| {k*w:.2f} | {(k+1)*w:.2f} | {n} | {it} | {it/n:.1f} | {c[0]:.2f} | {c[1]:.2f} | {c[2]:.1f} | {mean([s['res'][0] for s in S]):.3e} | {mean([s['sl'][0] for s in S if s['sl']]):.3e} | {mean([s['comean'] for s in S]):.4f} | {band:.2f} | {mean([s['aco'] for s in S]):.3f} | {mean([s['nint'] for s in S]):.0f} | {min([s['amin'] for s in S if s['amin'] is not None], default=float('nan')):.1e} | {max([s['amax'] for s in S if s['amax'] is not None], default=float('nan')):.1e} |")
        print(f'| total | | {tot[0]} | {tot[1]} | {tot[1]/max(tot[0],1):.1f} | | | | | | | | | | | |')
    labs = list(rows)
    ref = labs[0]
    print(f'\n### Ratios to {ref} per bin (steps, p_rgh iterations, iterations per step, c3 iterations per step, res1, sumLocal1)\n')
    print('| t from | t to | ' + ' | '.join(f'{l}: steps | {l}: p_rgh | {l}: it/step | {l}: c3 | {l}: res1 | {l}: sumLocal1' for l in labs[1:]) + ' |')
    print('|---|---|' + '---|' * (6 * (len(labs) - 1)))
    cum = {l: [0, 0] for l in labs}
    for k in keys:
        R = rows[ref].get(k, [])
        if not R: continue
        out = []
        for l in labs[1:]:
            S = rows[l].get(k, [])
            if not S: out.append(' | | | | | '); continue
            n0, n1 = len(R), len(S)
            i0, i1 = sum(sum(s['it']) for s in R), sum(sum(s['it']) for s in S)
            c0 = mean([s['it'][2] for s in R if len(s['it']) > 2]); c1 = mean([s['it'][2] for s in S if len(s['it']) > 2])
            r0 = mean([s['res'][0] for s in R]); r1 = mean([s['res'][0] for s in S])
            s0 = mean([s['sl'][0] for s in R if s['sl']]); s1 = mean([s['sl'][0] for s in S if s['sl']])
            out.append(f'{n1/n0:.3f} | {i1/i0:.3f} | {(i1/n1)/(i0/n0):.3f} | {c1/c0:.3f} | {r1/r0:.2f} | {s1/s0:.2f}')
        print(f'| {k*w:.2f} | {(k+1)*w:.2f} | ' + ' | '.join(out) + ' |')
    print()
    for l in labs:
        n = sum(len(v) for v in rows[l].values()); it = sum(sum(s['it']) for v in rows[l].values() for s in v)
        n0 = sum(len(v) for v in rows[ref].values()); it0 = sum(sum(s['it']) for v in rows[ref].values() for s in v)
        print(f'{l}: steps {n} ({n/n0:.3f}), p_rgh iterations {it} ({it/it0:.3f}), per step {it/n:.2f} ({(it/n)/(it0/n0):.3f})')

main()
