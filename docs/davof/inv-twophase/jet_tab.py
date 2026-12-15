#!/usr/bin/env python3
"""inv-twophase: the p_rgh solves of the stored coarse-jet logs (fixed deltaT, PCG to 1e-12).

Usage: jet_tab.py LABEL=dir [LABEL=dir ...]   (dir holds log.solver.1..3; the first label is the reference)
Per window and for the whole run: p_rgh iterations, mean log10 of the initial residual, decades per
iteration, and the split of the difference to the reference into "from start" and "from rate".
"""
import re, sys, glob, os, math

def parse(d):
    W = []
    for fn in sorted(glob.glob(os.path.join(d, 'log.solver.*')), key=lambda s: int(s.rsplit('.', 1)[1])):
        steps = 0; S = []
        for line in open(fn, errors='replace'):
            if line.startswith('Time = '): steps += 1
            elif 'Solving for p_rgh' in line:
                m = re.search(r'Initial residual = (\S+), Final residual = (\S+), No Iterations (\d+)', line)
                S.append((float(m.group(1).rstrip(',')), float(m.group(2).rstrip(',')), int(m.group(3))))
        W.append((steps, S))
    return W

def stat(S):
    L = math.log10
    S = [s for s in S if s[0] > 0 and s[1] > 0]
    it = sum(s[2] for s in S); n = len(S)
    l0 = sum(L(s[0]) for s in S) / n; ln = sum(L(s[1]) for s in S) / n
    rate = sum(L(s[0]) - L(s[1]) for s in S) / it
    return n, it, it / n, l0, ln, rate

def main():
    R = {}
    for a in sys.argv[1:]:
        lab, d = a.split('=', 1); R[lab] = parse(d)
    labs = list(R); nw = max(len(R[l]) for l in labs)
    print('\n## Coarse jet, stored logs: the p_rgh solves (PCG with DIC, tolerance 1e-12, minIter 10, fixed deltaT)\n')
    print('log r0, log rn: mean log10 of the initial and of the final residual over the solves. rate: decades per iteration. from start: (log r0 - log r0 of the reference) / rate of the reference, per solve. from rate: the rest.\n')
    print('| window | row | steps | solves | p_rgh it | ratio | it per solve | log r0 | log rn | rate | it per solve - reference | from start | from rate |')
    print('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    for w in list(range(nw)) + ['all']:
        base = None
        for l in labs:
            if w == 'all':
                steps = sum(x[0] for x in R[l]); S = [s for x in R[l] for s in x[1]]
            else:
                if w >= len(R[l]): continue
                steps, S = R[l][w]
            if not S: continue
            n, it, ips, l0, ln, rate = stat(S)
            if base is None: base = (it, ips, l0, rate)
            fs = (l0 - base[2]) / base[3]
            print(f"| {w if w == 'all' else w + 1} | {l} | {steps} | {n} | {it} | {it/base[0]:.4f} | {ips:.2f} | {l0:.3f} | {ln:.3f} | {rate:.5f} | {ips-base[1]:+.2f} | {fs:+.2f} | {ips-base[1]-fs:+.2f} |")
    print('\n### By corrector within the step (whole run)\n')
    print('| row | ' + ' | '.join(f'solve {k+1}: it, log r0, rate' for k in range(6)) + ' |')
    print('|---|' + '---|' * 6)
    for l in labs:
        S = [s for x in R[l] for s in x[1]]; steps = sum(x[0] for x in R[l])
        if not steps or len(S) % steps: print(f'| {l} | solves per step not constant |'); continue
        k = len(S) // steps; row = []
        for j in range(min(k, 6)):
            n, it, ips, l0, ln, rate = stat(S[j::k]); row.append(f'{ips:.1f}, {l0:.2f}, {rate:.4f}')
        print(f'| {l} | ' + ' | '.join(row) + ' |')

if __name__ == '__main__':
    main()
