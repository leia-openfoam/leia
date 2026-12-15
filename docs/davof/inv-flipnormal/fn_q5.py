#!/usr/bin/env python3
"""inv-flipnormal: the Q5 table (variant V against the stored KCXL and PLIC6 runs) and the dam-break window.

Usage: fn_q5.py OUT.md SPECFILE [DAMLOG]
SPECFILE: one line per case, blank-separated:
  case np kcxlSource plicSource variantRun kcxlReadoutRun plicReadoutRun   ('-' for none)
Sources are relative to $W, runs relative to $W/inv-flipnormal. Every number is read from
postProcessing/volumeFractionError, postProcessing/reconstructionError, postProcessing/opposedNormal and
log.davofAdvectorFoam. Nothing is typed by hand.
"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fn_tab

I = os.path.dirname(os.path.abspath(__file__))
W = os.path.dirname(I)


def last_row(path, sub):
    d = os.path.join(path, 'postProcessing', sub)
    if not os.path.isdir(d):
        return None, None
    for t in sorted(os.listdir(d)):
        for fn in sorted(os.listdir(os.path.join(d, t))):
            if fn.endswith('.dat'):
                hdr, last = None, None
                for line in open(os.path.join(d, t, fn)):
                    if line.startswith('# Time'):
                        hdr = line.lstrip('#').split()
                    elif not line.startswith('#') and line.strip():
                        last = line.split()
                return hdr, last
    return None, None


def summary(path):
    """E_shape, E_mass, E_bound, planes, d1, d2, dinf, min alpha and max alpha - 1 over the run, steps."""
    s = dict(E=None, Em=None, Eb=None, planes=None, d1=None, d2=None, dinf=None, amin=None, amax=None, steps=None, end=0)
    if path is None or not os.path.isdir(path):
        return None
    h, l = last_row(path, 'volumeFractionError')
    if l:
        s['E'], s['Em'], s['Eb'] = float(l[1]), float(l[2]), float(l[3])
    h, l = last_row(path, 'reconstructionError')
    if h and l:
        g = lambda k: float(l[h.index(k)]) if k in h and h.index(k) < len(l) else None
        s['planes'], s['d1'], s['d2'], s['dinf'] = g('nInterface'), g('LNormalDiff1'), g('LNormalDiff2'), g('LNormalDiffInf')
    log = os.path.join(path, 'log.davofAdvectorFoam')
    if os.path.isfile(log):
        n = 0
        with open(log, errors='replace') as f:
            for line in f:
                if line.startswith('Time = '):
                    n += 1
                elif line.startswith('End'):
                    s['end'] += 1
                elif 'After conservative bounding' in line:
                    m = re.search(r'min\(alpha\) = ([-0-9.e+]+)', line)
                    x = re.search(r'max\(alpha\) = 1 \+ ([-0-9.e+]+)', line)
                    if m:
                        v = float(m.group(1))
                        s['amin'] = v if s['amin'] is None else min(s['amin'], v)
                    if x:
                        v = float(x.group(1))
                        s['amax'] = v if s['amax'] is None else max(s['amax'], v)
        s['steps'] = n
    return s


def e(v, p=5):
    return '-' if v is None else ('%.' + str(p) + 'e') % v


def g(v, p=4):
    return '-' if v is None else ('%.' + str(p) + 'g') % v


def nonmist(r):
    if r is None or not r['rec']:
        return None
    nm = [x for x in r['rec'] if fn_tab.cls(x['a']) != 'mist']
    return dict(n=len(r['rec']), nmist=len(r['rec']) - len(nm), mx=max(x['d'] for x in nm),
                mean=sum(x['d'] for x in nm)/len(nm), rms=(sum(x['d']**2 for x in nm)/len(nm))**0.5,
                big=sum(1 for x in r['rec'] if x['d'] > 0.5), bigmist=sum(1 for x in r['rec'] if x['d'] > 0.5 and fn_tab.cls(x['a']) == 'mist'))


def main():
    out, spec = sys.argv[1], sys.argv[2]
    damlog = sys.argv[3] if len(sys.argv) > 3 else None
    rows = [l.split() for l in open(spec) if l.strip() and not l.startswith('#')]
    L = []
    L.append('\n## Q5: the variant V = KCXL + `ringLinearMemberPlaneArea true` against the stored KCXL and PLIC6 runs\n')
    L.append('KCXL and PLIC6: the stored run directories (sources). V: this investigation\'s run with the read-outs on. '
             'min alpha and max alpha - 1: the extremes of the lines "After conservative bounding" over the run. '
             'rms d and max d: LNormalDiff2 and LNormalDiffInf of the end state over every cell with a plane.\n')
    L.append('| case | ranks | E_shape KCXL | E_shape V | E_shape PLIC6 | V / KCXL | V / PLIC6 | KCXL / PLIC6 | E_mass V | E_mass KCXL | min alpha V | min alpha KCXL | min alpha PLIC6 | max alpha - 1 V | max alpha - 1 KCXL | planes V | planes KCXL | planes PLIC6 | steps V | steps KCXL | End V |')
    L.append('|' + '---|'*21)
    D = []
    for c in rows:
        case, np_, ks, ps, vr, kr, pr = c[:7]
        p = lambda x, base: None if x == '-' else os.path.join(base, x)
        K, P, V = summary(p(ks, W)), summary(p(ps, W)), summary(p(vr, I))
        D.append((case, np_, K, P, V, p(vr, I), p(kr, I), p(pr, I)))
        if V is None or V['E'] is None:
            L.append('| %s | %s | %s | MISSING | %s |' % (case, np_, e(K['E']) if K else '-', e(P['E']) if P else '-') + ' |'*16)
            continue
        r = lambda a, b: '-' if (a is None or b is None or a['E'] is None or b['E'] is None) else '%.4f' % (a['E']/b['E'])
        L.append('| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %d |' % (
            case, np_, e(K['E']) if K else '-', e(V['E']), e(P['E']) if P else '-', r(V, K), r(V, P), r(K, P),
            e(V['Em'], 2), e(K['Em'], 2) if K else '-', e(V['amin'], 2), e(K['amin'], 2) if K else '-', e(P['amin'], 2) if P else '-',
            e(V['amax'], 2), e(K['amax'], 2) if K else '-', g(V['planes']), g(K['planes']) if K else '-', g(P['planes']) if P else '-',
            g(V['steps']), g(K['steps']) if K else '-', V['end']))

    L.append('\nNormal error at the end, d = |n - n_exact|, over every cell with a plane (stored `error.dat`) and over the cells outside class mist (RECCELL lines of the read-out runs):\n')
    L.append('| case | ranks | rms d V | rms d KCXL | rms d PLIC6 | max d V | max d KCXL | max d PLIC6 | mean d (L1) V | KCXL | PLIC6 | cells with d > 0.5 (of class mist) V | KCXL | PLIC6 | non-mist: max d V | KCXL | PLIC6 | non-mist: rms d V | KCXL | PLIC6 | non-mist: mean d V | KCXL | PLIC6 |')
    L.append('|' + '---|'*23)
    RO = []
    for case, np_, K, P, V, vr, kr, pr in D:
        def rd(x):
            try:
                return fn_tab.read_run(x) if x and os.path.isdir(x) else None
            except Exception as ex:
                print('read_run failed', x, ex)
                return None
        rv, rk, rp = rd(vr), rd(kr), rd(pr)
        RO.append((case, np_, rv, rk, rp, V, K, P))
        nv, nk, npl = nonmist(rv), nonmist(rk), nonmist(rp)
        q = lambda s, k: g(s[k]) if s else '-'
        b = lambda s: ('%d (%d)' % (s['big'], s['bigmist'])) if s else '-'
        L.append('| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |' % (
            case, np_, q(V, 'd2'), q(K, 'd2'), q(P, 'd2'), q(V, 'dinf'), q(K, 'dinf'), q(P, 'dinf'), q(V, 'd1'), q(K, 'd1'), q(P, 'd1'),
            b(nv), b(nk), b(npl), q(nv, 'mx'), q(nk, 'mx'), q(npl, 'mx'), q(nv, 'rms'), q(nk, 'rms'), q(npl, 'rms'),
            q(nv, 'mean'), q(nk, 'mean'), q(npl, 'mean')))

    L.append('\nRead-outs over the run, V against KCXL (and PLIC6 for the function object). FO: function object opposedNormal '
             '(Gauss linear gradient at the old time level), opposed cell-steps as regular / sliver / mist. '
             'rec: the reconstruction read-out (least-squares gradient over the ring), opposed cell-steps as gradient / fit / kept m_k '
             'and, where the library prints it, the opposed cells whose own m_k is opposed.\n')
    L.append('| case | ranks | FO opposed V | FO opposed KCXL | FO opposed PLIC6 | mean mist cells V | KCXL | PLIC6 | mean low cells V | KCXL | PLIC6 | rec opposed V (grad / fit / kept, own m_k opposed) | rec opposed KCXL | rec by class V (reg / sliver / mist) | rec by class KCXL | opposed to other members V | KCXL |')
    L.append('|' + '---|'*17)
    for case, np_, rv, rk, rp, V, K, P in RO:
        def fo(r):
            if r is None or not r['fo']:
                return '-', '-', '-'
            f = r['fo']
            n = len(f)
            return ('%d (%d / %d / %d)' % (sum(x[2] for x in f), sum(x[3] for x in f), sum(x[4] for x in f), sum(x[5] for x in f)),
                    '%.2f' % (sum(x[9] for x in f)/n), '%.2f' % (sum(x[10] for x in f)/n))
        def rec(r):
            if r is None or not r['flip']:
                return '-', '-', '-'
            s = lambda k: int(sum(x.get(k, 0) for x in r['flip']))
            own = ('%d' % s('ownOpp')) if any('ownOpp' in x for x in r['flip']) else 'not printed'
            return ('%d (%d / %d / %d, %s)' % (s('opposed'), s('grad'), s('fit'), s('kept'), own),
                    '%d / %d / %d' % (s('reg'), s('sliver'), s('mist')), '%d' % s('oppRing'))
        a, b_, c_ = fo(rv), fo(rk), fo(rp)
        x, y = rec(rv), rec(rk)
        L.append('| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |' % (
            case, np_, a[0], b_[0], c_[0], a[1], b_[1], c_[1], a[2], b_[2], c_[2], x[0], y[0], x[1], y[1], x[2], y[2]))

    if damlog and os.path.isfile(damlog):
        L.append('\n## Q4: dam-break window (8 ranks, shared node, counts only)\n')
        L.append('Lines of the job log `%s`:\n' % os.path.basename(damlog))
        L.append('```')
        for line in open(damlog, errors='replace'):
            if re.match(r'^(job|md5|RESULT|STORED|FO|FLIP|DAM-DONE)', line):
                L.append(line.rstrip())
        L.append('```')
        L.append('\nHistory in ten equal parts of the window: opposed cell-steps (regular / sliver / mist), the mean count of cells with alpha in (1e-8, 1e-6], the mean count of planes.\n')
        L.append('| row | ' + ' | '.join('%d' % (k + 1) for k in range(10)) + ' |')
        L.append('|---|' + '---|'*10)
        dd = os.path.join(I, 'dam')
        for row in sorted(os.listdir(dd)) if os.path.isdir(dd) else []:
            fo = None
            pd = os.path.join(dd, row, 'postProcessing/opposedNormal')
            if os.path.isdir(pd):
                for t in sorted(os.listdir(pd)):
                    fo = os.path.join(pd, t, 'opposedNormal.dat')
            if not fo or not os.path.isfile(fo):
                continue
            f = [list(map(float, l.split()[:12])) for l in open(fo) if not l.startswith('#') and len(l.split()) >= 12]
            n = len(f)
            cells = []
            for k in range(10):
                seg = f[k*n//10:(k + 1)*n//10]
                cells.append('-' if not seg else '%d / %d / %d, %.1f, %.0f' % (
                    sum(x[3] for x in seg), sum(x[4] for x in seg), sum(x[5] for x in seg), sum(x[9] for x in seg)/len(seg),
                    sum(x[1] for x in seg)/len(seg)))
            L.append('| %s | %s |' % (row, ' | '.join(cells)))
    open(out, 'w').write('\n'.join(L) + '\n')
    print('wrote', out, len(L), 'lines')


if __name__ == '__main__':
    main()
