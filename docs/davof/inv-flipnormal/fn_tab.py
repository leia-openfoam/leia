#!/usr/bin/env python3
"""inv-flipnormal: tables from the logs and postProcessing of the runs under inv-flipnormal/<group>/<name>.

Usage: fn_tab.py OUT.md group/name [group/name ...]
A run named <case>_<ROW>_<suffix> pairs with the run <case>_PLIC6_on of the same group (plicRDF's plane in a cell).
Every number is read from log.davofAdvectorFoam (lines RECCELL, FLIPC, OPPC, 'ringLinear flip:') and from
postProcessing/opposedNormal/0/opposedNormal.dat. Nothing is typed by hand.
"""
import os, re, sys, math, subprocess, datetime

I = os.path.dirname(os.path.abspath(__file__))


def strip(line):
    return re.sub(r'^\[\d+\] ', '', line)


def key3(x, y, z):
    return (round(float(x), 7), round(float(y), 7), round(float(z), 7))


def read_run(path):
    r = {'path': path, 'rec': [], 'flipc': {}, 'flipc_all': [], 'oppc': [], 'flip': [], 'fo': [], 'bmin': []}
    log = os.path.join(path, 'log.davofAdvectorFoam')
    if not os.path.isfile(log):
        return None
    r['garbled'] = 0
    with open(log, errors='replace') as f:
        lines = f.readlines()
    for raw in lines:
        line = strip(raw)
        # lines of several ranks can be merged in a parallel log: such a line is skipped and counted
        if line.count('FLIPC') + line.count('RECCELL') + line.count('OPPC') > 1 or re.search(r'\[\d+\]', line):
            if 'FLIPC' in line or 'RECCELL' in line or 'OPPC' in line:
                r['garbled'] += 1
                continue
        try:
            if line.startswith('RECCELL '):
                t = line.split()
                r['rec'].append(dict(c=key3(t[3], t[4], t[5]), a=float(t[6]), oma=float(t[7]), d=float(t[8]),
                                     n=tuple(map(float, t[9:12])), ne=tuple(map(float, t[12:15])),
                                     p=tuple(map(float, t[15:18])), cosG=float(t[18]), area=float(t[19])))
            elif line.startswith('FLIPC '):
                head, _, rest = line.partition(' R ')
                ring, _, faces = rest.partition(' F')
                t = head.split()
                rv = list(map(float, ring.split()))
                fv = list(map(float, faces.split()))
                if len(rv) % 5 or len(fv) % 4 or len(rv)//5 != int(t[10]) or len(t) != 24:
                    raise ValueError('incomplete FLIPC line')
                d = dict(ti=int(t[1]), t=float(t[2]), id=int(t[3]), c=key3(t[4], t[5], t[6]), a=float(t[7]), oma=float(t[8]),
                         br=int(t[9]), nring=int(t[10]), amin=float(t[11]), omamax=float(t[12]), nmem=int(t[13]),
                         theta=float(t[14]), mk=float(t[15]), cosMG=float(t[16]), cosG=float(t[17]), cosR=float(t[18]),
                         gh=float(t[19]), cut=int(t[20]), n=tuple(map(float, t[21:24])),
                         ring=[rv[i:i + 5] for i in range(0, len(rv), 5)], faces=[fv[i:i + 4] for i in range(0, len(fv), 4)])
                r['flipc'][d['c']] = d          # the last line of a cell: the reconstruction of the end state
                r['flipc_all'].append(d)
            elif line.startswith('OPPC '):
                t = line.split()
                r['oppc'].append(dict(ti=int(t[1]), t=float(t[2]), c=key3(t[4], t[5], t[6]), a=float(t[7]), oma=float(t[8]),
                                      an=float(t[9]), cos=float(t[11]), gh=float(t[12])))
            elif line.startswith('davof: ringLinear flip:'):
                t = line.split()[3:]
                r['flip'].append({t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)})
            elif line.startswith('t = ') and 'min(alpha1)' in line:
                m = re.search(r'^t = ([-0-9.e+]+),.*min\(alpha1\) = ([-0-9.e+]+) at cell (-?\d+)', line)
                if m:
                    r['bmin'].append((float(m.group(1)), float(m.group(2)), int(m.group(3))))
        except (ValueError, IndexError):
            r['garbled'] += 1
    fo = os.path.join(path, 'postProcessing/opposedNormal/0/opposedNormal.dat')
    if os.path.isfile(fo):
        with open(fo) as f:
            for line in f:
                if line.startswith('#'):
                    continue
                t = line.split()
                if len(t) >= 12:
                    r['fo'].append(list(map(float, t[:12])))
    cd = open(os.path.join(path, 'system/controlDict')).read()
    m = re.search(r'origin\s+\(([-0-9.e ]+)\)', cd)
    m2 = re.search(r'radius\s+([0-9.e-]+)', cd)
    r['origin'] = tuple(map(float, m.group(1).split())) if m else None
    r['radius'] = float(m2.group(1)) if m2 else None
    r['cyl'] = bool(re.search(r'functionType\s+cylinder', cd))
    m = re.search(r'_N(\d+)', os.path.basename(path))
    r['h'] = 1.0/int(m.group(1)) if m else float('nan')
    e = os.path.join(path, 'postProcessing/volumeFractionError/0/volumeFractionError.dat')
    r['E'] = None
    if os.path.isfile(e):
        last = [l for l in open(e) if not l.startswith('#')][-1].split()
        r['E'] = (float(last[1]), float(last[2]), float(last[3]))
    return r


def dist_h(r, c):
    if r['origin'] is None or r['radius'] is None:
        return float('nan')
    dx = [c[i] - r['origin'][i] for i in range(3)]
    if r['cyl']:
        dx[1] = 0.0
    return (math.sqrt(sum(v*v for v in dx)) - r['radius'])/r['h']


def cls(a):
    am = min(a, 1 - a)
    return 'regular' if am >= 1e-3 else ('sliver' if am >= 1e-6 else 'mist')


def fmt(v, p=3):
    return ('%.' + str(p) + 'g') % v


def main():
    out = sys.argv[1]
    runs = sys.argv[2:]
    L = []
    L.append('# Investigation flipnormal: tables (generated by fn_tab.py)\n')
    L.append('Generated %s on %s. Branch davof-inv-flipnormal, head %s.\n' % (
        datetime.datetime.now().strftime('%Y-%m-%d %H:%M'), os.uname().nodename,
        subprocess.run(['git', '-C', os.path.join(I, 'leia'), 'log', '--oneline', '-1'], capture_output=True, text=True).stdout.strip()))
    hdr = os.path.join(I, 'tab_header.md')
    if os.path.isfile(hdr):
        L.append(open(hdr).read())
    data = {}
    for rn in runs:
        r = read_run(os.path.join(I, rn))
        if r is None:
            L.append('MISSING %s\n' % rn)
            continue
        data[rn] = r

    # ---- Q1
    L.append('\n## Q1: every cell with d = |n - n_exact| > 0.5 at the end\n')
    L.append('dist: (distance of the cell centre from the centre of the exact body - R)/h, positive outside the liquid. '
             'branch: 1 gradient of alpha, 2 fit, 3 kept m_k. cos(n, g): against the least-squares gradient over the ring '
             '(FLIPC) and against the Gauss linear gradient (RECCELL). ring max: largest alpha among the other ring cells. '
             'face nb: alpha of the face neighbours. plicRDF: whether the PLIC6 run holds a plane in the same cell at the end '
             '(no plane means alpha outside (1e-8, 1 - 1e-8) there).\n')
    L.append('| run | cell centre | alpha | d | dist/h | class | branch | members | theta | m_k/h^2 | cos(m_k, g) | cos(n, g) ring | cos(n, g) Gauss | ring max | face nb alpha | alpha_f of the faces | explicit cut | plicRDF plane (alpha, d) |')
    L.append('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    nrev = {}
    for rn, r in data.items():
        base = os.path.basename(rn)
        pl = None
        m = re.match(r'(.*)_(KCXL|V[A-Za-z0-9]*)(_np\d+)?_on$', base)
        if m:
            pn = os.path.join(os.path.dirname(rn), m.group(1) + '_PLIC6_on')
            pl = data.get(pn)
            if pl is None:      # the PLIC6 read-out run of another group
                for k2 in data:
                    if os.path.basename(k2) == m.group(1) + '_PLIC6_on':
                        pl = data[k2]
        recs = [x for x in r['rec'] if x['d'] > 0.5]
        nrev[rn] = len(recs)
        if len(recs) > 12:
            L.append('| %s | %d cells with d > 0.5: the 12 non-mist cells with the largest d are listed (the under-resolved case) | | | | | | | | | | | | | | | | |' % (base, len(recs)))
            recs = sorted([x for x in recs if cls(x['a']) != 'mist'], key=lambda q: -q['d'])[:12]
        for x in sorted(recs, key=lambda q: -q['d']):
            fc = r['flipc'].get(x['c'])
            a = x['a']
            astr = fmt(a) if a < 0.5 else '1 - ' + fmt(x['oma'])
            ctr = '(%s)' % ', '.join(fmt(v, 6) for v in (x['c'] if not r['cyl'] else (x['c'][0], x['c'][2])))
            if fc:
                others = [q for q in fc['ring'] if abs(q[0]) + abs(q[1]) + abs(q[2]) > 0.5]
                rmax = max(q[3] for q in others) if others else float('nan')
                fnb = [q[3] for q in others if abs(abs(q[0]) + abs(q[1]) + abs(q[2]) - 1) < 0.01]
                fstr = ' '.join(fmt(v, 2) for v in fnb)
                afs = ' '.join(fmt(q[3], 3) for q in fc['faces'])
                row = [str(fc['br']), str(fc['nmem']), fmt(fc['theta']), fmt(fc['mk']), fmt(fc['cosMG']), fmt(fc['cosG']),
                       fmt(x['cosG']), fmt(rmax), fstr, afs, '%d, cos(n, others) %s' % (fc['cut'], fmt(fc['cosR']))]
            else:
                row = ['-']*5 + ['-', fmt(x['cosG']), '-', '-', '-', '-']
            ps = '-'
            if pl is not None:
                pr = [q for q in pl['rec'] if q['c'] == x['c']]
                ps = ('yes (%s, %s)' % (fmt(pr[0]['a']) if pr[0]['a'] < 0.5 else '1 - ' + fmt(pr[0]['oma']), fmt(pr[0]['d']))) if pr else 'no'
            L.append('| %s | %s | %s | %s | %s | %s | %s | %s |' % (base, ctr, astr, fmt(x['d'], 4), fmt(dist_h(r, x['c'])), cls(a), ' | '.join(row), ps))
    L.append('')
    L.append('Counts at the end (RECCELL lines):\n')
    L.append('| run | planes | d > 0.5 | of class mist | max d | planes in mist cells | max d over non-mist cells | mean d over non-mist cells | n . g(Gauss) < 0 | E_shape | E_mass | E_bound | merged log lines skipped |')
    L.append('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    for rn, r in data.items():
        rec = r['rec']
        if not rec:
            continue
        big = [x for x in rec if x['d'] > 0.5]
        nm = [x for x in rec if cls(x['a']) != 'mist']
        E = r['E'] or (float('nan'),)*3
        L.append('| %s | %d | %d | %d | %s | %d | %s | %s | %d | %.6e | %.2e | %.2e | %d |' % (
            os.path.basename(rn), len(rec), len(big), sum(1 for x in big if cls(x['a']) == 'mist'), fmt(max(x['d'] for x in rec), 4),
            len(rec) - len(nm), fmt(max(x['d'] for x in nm), 4), fmt(sum(x['d'] for x in nm)/len(nm), 4),
            sum(1 for x in rec if x['cosG'] < 0), E[0], E[1], E[2], r['garbled']))

    L.append('\nPlanes in cells of class mist at the end, both rows: dist/h (positive outside the liquid), the minority fraction and d. Listed per cell where a run holds at most 20.\n')
    L.append('| run | planes in mist cells | farther than 1.5 h from the exact interface | median d | max d | cells (dist/h, minority fraction, d) |')
    L.append('|---|---|---|---|---|---|')
    for rn, r in data.items():
        ms_ = [x for x in r['rec'] if cls(x['a']) == 'mist']
        if not ms_:
            continue
        ds = sorted(x['d'] for x in ms_)
        cells = ''
        if len(ms_) <= 20:
            cells = ' '.join('(%s, %s, %s)' % (fmt(dist_h(r, x['c'])), fmt(min(x['a'], x['oma']), 2), fmt(x['d'], 2))
                             for x in sorted(ms_, key=lambda q: -q['d']))
        L.append('| %s | %d | %d | %s | %s | %s |' % (os.path.basename(rn), len(ms_), sum(1 for x in ms_ if abs(dist_h(r, x['c'])) > 1.5),
                                                 fmt(ds[len(ds)//2]), fmt(ds[-1]), cells))

    # ---- Q2
    L.append('\n## Q2: history of the cells with n . grad alpha < 0 (function object opposedNormal, Gauss linear gradient of alpha at the old time level)\n')
    L.append('cell-steps: the sum over the steps of the count. mist cells: cells with the new alpha in (1e-8, 1e-6]. low cells: (1e-6, 1e-2].\n')
    L.append('| run | steps | mean planes | steps with an opposed cell | opposed cell-steps | regular | sliver | mist | max per step | max minority volume in opposed cells / E_shape | mean mist cells | max mist cells | mean low cells | mean partial cells |')
    L.append('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    for rn, r in data.items():
        fo = r['fo']
        if not fo:
            continue
        n = len(fo)
        mv = max(x[7] for x in fo)
        es = r['E'][0] if r['E'] else float('nan')
        L.append('| %s | %d | %.1f | %d | %d | %d | %d | %d | %d | %s | %.2f | %d | %.2f | %.1f |' % (
            os.path.basename(rn), n, sum(x[1] for x in fo)/n, sum(1 for x in fo if x[2] > 0), sum(x[2] for x in fo),
            sum(x[3] for x in fo), sum(x[4] for x in fo), sum(x[5] for x in fo), max(x[2] for x in fo),
            fmt(mv/es), sum(x[9] for x in fo)/n, max(x[9] for x in fo), sum(x[10] for x in fo)/n,
            sum(x[11] for x in fo)/n))
    L.append('\nThe same from the reconstruction itself (DAVOF rows, `ringLinearDiagFlip`, least-squares gradient over the ring, one line per reconstruction):\n')
    L.append('| run | reconstructions | with an opposed cell | opposed cell-steps | gradient branch | fit branch | kept m_k | regular | sliver | mist | opposed to the other ring members (cell-steps) | kept m_k cells (cell-steps) | gradient zero |')
    L.append('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    for rn, r in data.items():
        fl = r['flip']
        if not fl:
            continue
        s = lambda k: int(sum(x.get(k, 0) for x in fl))
        L.append('| %s | %d | %d | %d | %d | %d | %d | %d | %d | %d | %d | %d | %d |' % (
            os.path.basename(rn), len(fl), sum(1 for x in fl if x['opposed'] > 0), s('opposed'), s('grad'), s('fit'), s('kept'),
            s('reg'), s('sliver'), s('mist'), s('oppRing'), s('keptAll'), s('gzero')))
    L.append('\nRows named `_V_`: the variant `ringLinearMemberPlaneArea true`. Rows of the groups q1 and q2 ran with the library 6b06e925, the others with the library of the variant build (header).')

    L.append('\nHistory in ten equal parts of the run: opposed cell-steps (regular + sliver / mist) and the mean count of mist cells, function object opposedNormal.\n')
    L.append('| run | ' + ' | '.join('%d' % (k + 1) for k in range(10)) + ' |')
    L.append('|---|' + '---|'*10)
    for rn, r in data.items():
        fo = r['fo']
        if not fo:
            continue
        n = len(fo)
        cells = []
        for k in range(10):
            seg = fo[k*n//10:(k + 1)*n//10]
            if not seg:
                cells.append('-')
                continue
            cells.append('%d / %d, %.1f' % (sum(x[3] + x[4] for x in seg), sum(x[5] for x in seg), sum(x[9] for x in seg)/len(seg)))
        L.append('| %s | %s |' % (os.path.basename(rn), ' | '.join(cells)))

    # ---- the opposed cells of the fit and kept branches (DAVOF rows): what they are
    L.append('\n## Opposed cells by branch over the whole run (FLIPC lines with cos(n, g) < 0)\n')
    L.append('| run | branch | lines | regular | sliver | mist | median alpha (minority) | max alpha (minority) | own m_k opposed (cos(m_k, g) < 0) | median m_k/h^2 | max m_k/h^2 | median members |')
    L.append('|---|---|---|---|---|---|---|---|---|---|---|---|')
    for rn, r in data.items():
        fa = [x for x in r['flipc_all'] if x['cosG'] < 0]
        for br in (1, 2, 3):
            xs = [x for x in fa if x['br'] == br]
            if not xs:
                continue
            am = sorted(min(x['a'], x['oma']) for x in xs)
            mk = sorted(x['mk'] for x in xs)
            nm = sorted(x['nmem'] for x in xs)
            L.append('| %s | %d | %d | %d | %d | %d | %s | %s | %d | %s | %s | %d |' % (
                os.path.basename(rn), br, len(xs), sum(1 for x in xs if cls(x['a']) == 'regular'),
                sum(1 for x in xs if cls(x['a']) == 'sliver'), sum(1 for x in xs if cls(x['a']) == 'mist'),
                fmt(am[len(am)//2]), fmt(am[-1]), sum(1 for x in xs if x['cosMG'] < 0), fmt(mk[len(mk)//2]), fmt(mk[-1]), nm[len(nm)//2]))

    L.append('\nCells whose normal is opposed to the sum of the other ring members\' m_j (FLIPC lines with cos(n, others) < 0), by class and branch:\n')
    L.append('| run | lines | regular | sliver | mist | gradient branch | fit branch | also opposed to grad alpha |')
    L.append('|---|---|---|---|---|---|---|---|')
    for rn, r in data.items():
        xs = [x for x in r['flipc_all'] if x['cosR'] < 0]
        if not xs:
            continue
        L.append('| %s | %d | %d | %d | %d | %d | %d | %d |' % (
            os.path.basename(rn), len(xs), sum(1 for x in xs if cls(x['a']) == 'regular'), sum(1 for x in xs if cls(x['a']) == 'sliver'),
            sum(1 for x in xs if cls(x['a']) == 'mist'), sum(1 for x in xs if x['br'] == 1), sum(1 for x in xs if x['br'] == 2),
            sum(1 for x in xs if x['cosG'] < 0)))

    # ---- phantom face fractions: interface cells of class mist with a large m_k
    L.append('\n## Mist cells that enter the ring fits as members (FLIPC lines of the write time: every interface cell of the end state)\n')
    L.append('A cell of class mist with an explicit cut is a ring member of its point neighbours with the weight g_j |m_j|.\n')
    L.append('| run | interface cells at the end | of class mist | mist with an explicit cut | their max m_k/h^2 | their max alpha_f | cells of class regular: median m_k/h^2 |')
    L.append('|---|---|---|---|---|---|---|')
    for rn, r in data.items():
        if not r['flipc_all']:
            continue
        tiend = max(x['ti'] for x in r['flipc_all'])
        # the last line of every cell printed at the end index: the end state
        end = {}
        for x in r['flipc_all']:
            if x['ti'] == tiend:
                end[x['c']] = x
        endc = [x for x in end.values() if x['c'] in set(q['c'] for q in r['rec'])]
        if not endc:
            continue
        mist = [x for x in endc if cls(x['a']) == 'mist']
        mc = [x for x in mist if x['cut'] == 1]
        reg = sorted(x['mk'] for x in endc if cls(x['a']) == 'regular')
        L.append('| %s | %d | %d | %d | %s | %s | %s |' % (
            os.path.basename(rn), len(endc), len(mist), len(mc), fmt(max([x['mk'] for x in mc] or [0])),
            fmt(max([max([f[3] for f in x['faces']] or [0]) for x in mc] or [0])), fmt(reg[len(reg)//2]) if reg else '-'))

    # ---- bounds (serial runs: the cell of the minimum)
    L.append('\n## The minimum of alpha over the run and opposed cells near it (serial runs only)\n')
    for rn, r in data.items():
        if not r['bmin'] or '_np1_' not in rn:
            continue
        k = min(range(len(r['bmin'])), key=lambda q: r['bmin'][q][1])
        t, v, c = r['bmin'][k]
        ti = k + 1
        N = int(round(1.0/r['h']))
        # blockMesh order of the one-cell-thick mesh: id = i + N k (checked on the FLIPC lines below)
        cx, cz = (c % N + 0.5)*r['h'], (c//N + 0.5)*r['h']
        ok = all(abs((x['id'] % N + 0.5)*r['h'] - x['c'][0]) < 1e-6 and abs((x['id']//N + 0.5)*r['h'] - x['c'][2]) < 1e-6
                 for x in r['flipc_all'])
        L.append('- %s: min alpha after a step %.4e at step %d (t = %.6f), cell %d at (%.6f, %.6f), dist/h %s (id to centre mapping holds on all FLIPC lines: %s).' % (
            os.path.basename(rn), v, ti, t, c, cx, cz, fmt(dist_h(r, (cx, 0, cz))), ok))
        near = [x for x in r['flipc_all'] if ti - 3 <= x['ti'] <= ti and (x['cosG'] < 0 or x['br'] == 3 or x['cosR'] < 0)]
        L.append('  Opposed or kept-m_k cells of the steps %d to %d: %d.' % (ti - 3, ti, len(near)))
        for x in near:
            L.append('  - step %d, cell (%.6f, %.6f), offset from the minimum cell (%+.0f, %+.0f) cells, alpha %s, branch %d, cos(n, g) %s' % (
                x['ti'], x['c'][0], x['c'][2], (x['c'][0] - cx)/r['h'], (x['c'][2] - cz)/r['h'], fmt(x['a']), x['br'], fmt(x['cosG'])))
        und = sorted(range(len(r['bmin'])), key=lambda q: r['bmin'][q][1])[:5]
        L.append('  The five lowest minima: ' + ', '.join('step %d: %.3e (cell %d)' % (q + 1, r['bmin'][q][1], r['bmin'][q][2]) for q in und))
    L.append('')
    open(out, 'w').write('\n'.join(L) + '\n')
    print('wrote', out, len(L), 'lines')


if __name__ == '__main__':
    main()
