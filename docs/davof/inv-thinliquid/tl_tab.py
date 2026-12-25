#!/usr/bin/python3
# inv-thinliquid: tables from the stored fields (npz/<row>.npz, written by tl_post.py), the solver
# logs (runs/<row>/log.solver.*) and the job outputs (logs/*.out). No number is typed by hand.
# Usage: tl_tab.py I OUT.md      (I = $W/inv-thinliquid)
import sys, os, re, glob, datetime
import numpy as np

I, OUT = sys.argv[1], sys.argv[2]
W = os.path.dirname(I)
TIMES = ['0.1', '0.2', '0.24', '0.28', '0.3']
out = []
def P(s=''): out.append(s)

# ---------------------------------------------------------------- stored fields
npz = {os.path.basename(f)[:-4]: np.load(f) for f in sorted(glob.glob(I + '/npz/*.npz'))}
tags = list(npz)
ref1 = next(t for t in tags if int(npz[t]['res']) == 1)
M = npz[ref1]
own, nei = M['own'], M['nei']
nI = nei.size
C, V = M['Cpar'], M['Vp']
NC = V.size
X, Y, Z = C[:, 0], C[:, 1], C[:, 2]
def patch_cells(name):
    s, n = M['patch_' + name]
    return np.unique(own[s:s + n])
wallB = np.zeros(NC, bool); wallB[patch_cells('lowerWall')] = True
wallL = np.zeros(NC, bool); wallL[patch_cells('leftWall')] = True
LZ = 0.1022
zc = np.where((Z < 0.0064) | (Z > LZ - 0.0064), 1, np.where((Z < 0.0128) | (Z > LZ - 0.0128), 2, 0))
klay = np.minimum((Z/LZ*16).astype(int), 15)
tong = (X > 0.33) & (Y > 0.06)

def ringmax(a):
    o = a.copy()
    np.maximum.at(o, own[:nI], a[nei]); np.maximum.at(o, nei, a[own[:nI]])
    return o

def comps(mask):
    lab = np.where(mask, np.arange(NC), NC)
    f = mask[own[:nI]] & mask[nei]
    o, e = own[:nI][f], nei[f]
    while True:
        m = np.minimum(lab[o], lab[e])
        new = lab.copy()
        np.minimum.at(new, o, m); np.minimum.at(new, e, m)
        if (new == lab).all():
            return lab
        lab = new

def readout(d, t):
    a = d['a_' + t]; ke = d['ke_' + t]
    M1 = ringmax(a); M2 = ringmax(M1)
    band = (a >= 0.01) & (a <= 0.99)
    th1 = band & (M1 <= 0.99); th2 = band & (M2 <= 0.99)
    r = {}
    r['nBand'] = int(band.sum())
    r['nThin1'] = int(th1.sum()); r['vThin1'] = float((a*V)[th1].sum())
    r['nThin2'] = int(th2.sum()); r['vThin2'] = float((a*V)[th2].sum())
    r['vTongue'] = float((a*V)[tong].sum())
    h = a > 0.5
    r['xTip'] = float(X[h].max()); r['yTip'] = float(Y[h & (X > 0.33)].max()) if (h & (X > 0.33)).any() else 0.0
    h = a > 0.01
    r['xTip01'] = float(X[h].max()); r['yTip01'] = float(Y[h & (X > 0.33)].max()) if (h & (X > 0.33)).any() else 0.0
    r['KEg0'] = float(ke[a <= 1e-6].sum())
    r['KEgasPart'] = float(d['keg_' + t].sum())
    r['vAll'] = float((a*V).sum())
    r['th1'] = th1; r['th2'] = th2
    return r

def regions(d, t):
    a = d['a_' + t]
    ro = readout(d, t)
    liq = a >= 0.01
    lab = comps(liq)
    has = np.zeros(NC + 1, bool); has[lab[liq & (a > 0.99)]] = True
    det = liq & ~has[lab]
    ytip = ro['yTip']
    reg = np.full(NC, 6)                       # 6 column and free surface (x < 0.292)
    reg[X >= 0.292] = 5                        # 5 over and behind the obstacle, not tongue
    reg[wallB] = 4                             # 4 a face on the bottom wall or the obstacle
    reg[wallL] = 3                             # 3 a face on the left wall
    reg[tong] = 2                              # 2 tongue body
    reg[tong & (Y > ytip - 0.0192)] = 1        # 1 tongue tip: within three cells below yTip and above
    reg[det] = 0                               # 0 detached (no cell above 0.99 in its component of alpha >= 0.01)
    res = {}
    for key in ('th1', 'th2'):
        m = ro[key]; av = a*V
        res[key] = [float(av[m & (reg == k)].sum()) for k in range(7)]
        res[key + 'z'] = [float(av[m & (zc == k)].sum()) for k in (1, 2, 0)]
        res[key + 'k'] = [float(av[m & (klay == k)].sum()) for k in range(16)]
        res[key + 'n'] = [int((m & (reg == k)).sum()) for k in range(7)]
    return res

def L1(a, b, mask=None):
    d = np.abs(a - b)*V
    return float(d.sum() if mask is None else d[mask].sum())

# ---------------------------------------------------------------- logs
def parse_run(folder, logs=None):
    steps = []
    if logs is None:
        logs = sorted(glob.glob(folder + '/log.solver.[0-9]'))
    win = []
    for lg in logs:
        n0 = len(steps); pend = {}
        for line in open(lg, errors='replace'):
            if line.startswith('Courant Number mean') or line.startswith('Interface Courant Number mean'):
                try:    # printed before the step, with the time step of the step before
                    pend['aco' if line[0] == 'I' else 'co'] = float(line.split()[-1])
                except ValueError:
                    pass
            elif line.startswith('Time = '):
                steps.append({'t': float(line.split()[2]), 'pit': [], 'pres': []})
                steps[-1].update(pend); pend = {}
            elif not steps:
                continue
            elif 'Solving for p_rgh' in line:
                m = re.search(r'Initial residual = ([^,]+), Final residual = ([^,]+), No Iterations (\d+)', line)
                steps[-1]['pit'].append(int(m.group(3))); steps[-1]['pres'].append(float(m.group(1)))
            elif line.startswith('TPW ') or line.startswith('TLA '):
                tok = line.split()
                steps[-1][tok[0]] = line.rstrip('\n')
                for k, v in zip(tok[1::2], tok[2::2]):
                    try:
                        steps[-1][tok[0] + '.' + k] = float(v)
                    except ValueError:
                        pass
            elif line.startswith('TPH '):
                steps[-1]['TPH'] = line.rstrip('\n')
                # the part of the line that every version of tpFO prints (to KEliq)
                steps[-1]['TPHa'] = re.split(r' sweeps | coCls ', line)[0]
        win.append(len(steps) - n0)
    return steps, win

runs = {}
for f in sorted(glob.glob(I + '/runs/*')):
    if glob.glob(f + '/log.solver.[0-9]'):
        runs[os.path.basename(f)] = parse_run(f)
ext = {}
for name, f in (('tw_X_w', W + '/inv-twophase/runs/X_w'), ('tw_P_e0', W + '/inv-twophase/runs/P_e0'),
                ('tw_P_m3', W + '/inv-twophase/runs/P_m3')):
    if glob.glob(f + '/log.solver.[0-9]'):
        ext[name] = parse_run(f)

def sel(steps, t0, t1):
    return [s for s in steps if t0 < s['t'] <= t1 + 1e-12]

def tmean(steps, key, t0, t1):
    ss = [s for s in sel(steps, t0, t1) if key in s and 'TPW.dt' in s]
    if not ss:
        return float('nan')
    w = np.array([s['TPW.dt'] for s in ss]); v = np.array([s[key] for s in ss])
    return float((w*v).sum()/w.sum())

def fin(steps, t0, t1):
    ss = [s for s in sel(steps, t0, t1) if s['pit']]
    if not ss:
        return float('nan'), float('nan'), 0
    return (float(np.mean([s['pit'][-1] for s in ss])), float(np.mean([np.log10(s['pres'][-1]) for s in ss])),
            int(sum(sum(s['pit']) for s in ss)))

def cross(steps, thr):
    for s in steps:
        if 'TLA.asymZ' in s and abs(s['TLA.asymZ']) > thr:
            return s['t']
    return float('nan')

def same_lines(sa, sb, keys, tend=0.3):
    a = sel(sa, 0, tend); b = sel(sb, 0, tend)
    n = min(len(a), len(b)); first = None; cnt = 0
    for i in range(n):
        for k in tuple(keys) + ('pit', 'pres'):
            if a[i].get(k) != b[i].get(k) or a[i]['t'] != b[i]['t']:
                cnt += 1
                if first is None:
                    first = a[i]['t']
                break
    return len(a), len(b), cnt, first

def g(x, f='%.4g'):
    return 'nan' if x != x else f % x

# ---------------------------------------------------------------- header
res_lines = []
for f in sorted(glob.glob(I + '/logs/*.out')):
    for line in open(f, errors='replace'):
        if line.startswith('RESULT ') or line.startswith('WIN '):
            res_lines.append((os.path.basename(f), line.strip()))
P('# inv-thinliquid: tables')
P()
P('Generated by `docs/davof/inv-thinliquid/tl_tab.py` on %s from `$W/inv-thinliquid` (npz, runs, logs).'
  % datetime.datetime.now().strftime('%Y-%m-%d %H:%M'))
P('Branch `davof-inv-thinliquid`, binaries libleiaDavof.so dbf0bdea, davofInterIsoFoam 58b14668, 8 ranks, shared nodes.')
P('Volumes in 1e-6 m^3, lengths in m, energies in mJ at the gas density of 1 kg/m^3 unless stated.')
P()
P('## T0. Runs')
P()
P('| row | job output | steps per window | steps to 0.3 s | p_rgh iterations to 0.3 s | final-corrector iterations per step, 0.2 to 0.3 s | host |')
P('|---|---|---|---|---|---|---|')
for tag, (steps, win) in runs.items():
    host = ''; jf = ''
    for f, l in res_lines:
        m = re.match(r'RESULT (\S+) .* ok (\d) .* host (\S+) job (\d+)', l)
        if m and m.group(1) == tag:
            host = m.group(3); jf = (jf + ' ' + m.group(4) + ('' if m.group(2) == '1' else ' (unfinished)')).strip()
    s3 = sel(steps, 0, 0.3)
    P('| %s | %s | %s | %d (last t %s) | %d | %s | %s |' % (
        tag, jf, ' / '.join(map(str, win)), len(s3), g(steps[-1]['t'], '%.6g') if steps else '-',
        sum(sum(s['pit']) for s in s3), g(fin(steps, 0.2, 0.3)[0], '%.3f'), host))
P()

# ---------------------------------------------------------------- R0, D1, D2
P('## T1. Reproduction and determinism (step-by-step equality to 0.3 s)')
P()
P('Compared per step: the time, the p_rgh iterations and initial residuals of the three correctors, and the named read-out lines as strings (TPHa: the TPH line up to KEliq, which every version of `tpFO` prints).')
P()
P('| pair | lines compared | steps a / b | steps that differ | first difference at t | L1 of the pair at 0.24 / 0.28 / 0.3 s (1e-6 m^3) | over L1(C_P, C_X) |')
P('|---|---|---|---|---|---|---|')
allr = dict(runs); allr.update(ext)
for a, b, keys in (('C_Xw26', 'tw_X_w', ('TPH', 'TPW')), ('C_Pw26', 'tw_P_e0', ('TPHa',)),
                   ('C_P', 'C_P2', ('TPH', 'TPW', 'TLA')), ('C_X', 'C_X2', ('TPH', 'TPW', 'TLA')),
                   ('C_P', 'C_P3', ('TPH', 'TPW', 'TLA')), ('C_X', 'C_X3', ('TPH', 'TPW', 'TLA')),
                   ('F_X', 'F_X2', ('TPW', 'TLA')), ('F_P', 'F_P2', ('TPW', 'TLA')),
                   ('C_X', 'C_Xw26', ('TPH', 'TPW', 'TLA')), ('C_P', 'C_Pw26', ('TPH', 'TPW', 'TLA'))):
    if a in allr and b in allr and allr[a][0] and allr[b][0]:
        def whole(tag):     # a run whose last window did not end: its last step is cut and is left out
            lg = sorted(glob.glob(I + '/runs/' + tag + '/log.solver.[0-9]'))
            if lg and not any(l.startswith('End') for l in open(lg[-1], errors='replace')):
                return allr[tag][0][:-1]
            return allr[tag][0]
        sa_, sb_ = whole(a), whole(b)
        if not sa_ or not sb_:
            continue
        tend = min(0.3, sa_[-1]['t'], sb_[-1]['t'])
        na, nb, cnt, first = same_lines(sa_, sb_, keys, tend)
        l1 = []; rel = []
        for tt in ('0.24', '0.28', '0.3'):
            if a in npz and b in npz and 'a_' + tt in npz[a] and 'a_' + tt in npz[b]:
                v = L1(npz[a]['a_' + tt], npz[b]['a_' + tt]); l1.append(g(1e6*v))
                if 'C_P' in npz and 'C_X' in npz:
                    rel.append(g(v/L1(npz['C_P']['a_' + tt], npz['C_X']['a_' + tt]), '%.3g'))
        P('| %s, %s | %s to %s s | %d / %d | %d | %s | %s | %s |' % (a, b, ' '.join(keys), g(tend, '%.6g'), na, nb, cnt,
            '-' if first is None else g(first, '%.6g'), ' / '.join(l1) if l1 else '-', ' / '.join(rel) if rel else '-'))
# a window that a cancelled or timed-out job left unfinished against the same window run again by a later job
for pl in sorted(glob.glob(I + '/runs/*/log.partial.*')):
    tag = pl.split('/')[-2]; w = pl.split('.')[-2]
    full = '%s/runs/%s/log.solver.%s' % (I, tag, w)
    if not os.path.exists(full):
        continue
    sa = parse_run(None, [pl])[0]; sb = parse_run(None, [full])[0]
    sa = sa[:-1]                                # the last step of the unfinished log is incomplete
    if not any(l.startswith('End') for l in open(full, errors='replace')):
        sb = sb[:-1]
    n = min(len(sa), len(sb)); cnt = 0; first = None
    keys = ('TPW', 'TLA', 'pit', 'pres')
    for i in range(n):
        if any(sa[i].get(k) != sb[i].get(k) for k in keys) or sa[i]['t'] != sb[i]['t']:
            cnt += 1
            first = sa[i]['t'] if first is None else first
    if n:
        P('| %s window %s: unfinished job %s, the same window run again | TPW TLA from %s to %s s | %d / %d | %d | %s | - | - |' % (
            tag, w, pl.split('.')[-1], g(sa[0]['t'], '%.6g'), g(sa[n - 1]['t'], '%.6g'), len(sa), len(sb), cnt,
            '-' if first is None else g(first, '%.6g')))
P()

# ---------------------------------------------------------------- parent map
P('## T2. Restriction check (Q1-0)')
P()
P('| row | mesh | largest distance of the children\'s mean centre to the centre of the cell of h (m) | L1 against C_P at t = 0 (m^3) | liquid volume at t = 0 (1e-6 m^3) |')
P('|---|---|---|---|---|')
for t in tags:
    d = npz[t]
    dist = float(np.abs(d['Cpar'] - C).max())
    l0 = L1(d['a_0'], M['a_0']) if 'a_0' in d and 'a_0' in M else float('nan')
    P('| %s | %s | %.3g | %.3g | %.6f |' % (t, 'h' if int(d['res']) == 1 else 'h/%d' % int(d['res']), dist, l0,
                                         1e6*float((d['a_0']*V).sum()) if 'a_0' in d else float('nan')))
P()

have = lambda *ts: all(t in npz for t in ts)
def times_of(*ts):
    return [t for t in TIMES if all('a_' + t in npz[x] for x in ts)]

# ---------------------------------------------------------------- Q1 L1
if have('C_P', 'C_X'):
    refs = [r for r in ('F_P', 'F_X') if r in npz]
    P('## T3. Q1: L1 differences, sum |a - b| V over the cells of h (1e-6 m^3); fine fields restricted')
    P()
    for name, mask in (('all cells', None), ('tongue region (x > 0.33 m, y > 0.06 m)', tong), ('rest', ~tong)):
        P('### ' + name)
        P()
        hdr = ['t (s)', 'C_P, C_X'] + ['%s, R %s' % (c, r) for r in refs for c in ('C_P', 'C_X')]
        hdr += ['ratio C_X / C_P against R %s' % r for r in refs]
        if len(refs) == 2:
            hdr += ['R F_P, R F_X', '(R F_P, R F_X) / (C_P, C_X)']
        P('| ' + ' | '.join(hdr) + ' |'); P('|' + '---|'*len(hdr))
        for t in times_of('C_P', 'C_X', *refs):
            cp, cx = npz['C_P']['a_' + t], npz['C_X']['a_' + t]
            row = [t, g(1e6*L1(cp, cx, mask))]
            rat = []
            for r in refs:
                fr = npz[r]['a_' + t]
                lp, lx = L1(cp, fr, mask), L1(cx, fr, mask)
                row += [g(1e6*lp), g(1e6*lx)]; rat.append(g(lx/lp, '%.3f') if lp > 0 else 'nan')
            row += rat
            if len(refs) == 2:
                lf = L1(npz['F_P']['a_' + t], npz['F_X']['a_' + t], mask); lc = L1(cp, cx, mask)
                row += [g(1e6*lf), g(lf/lc, '%.3f') if lc > 0 else 'nan']
            P('| ' + ' | '.join(row) + ' |')
        P()

    # ------------------------------------------------------------ Q1 read-outs
    P('## T4. Q1: read-outs on the fields of h and on the restricted fields of h/2 (definitions of TPW, connectivity of h)')
    P()
    P('| t (s) | field | cells in [0.01, 0.99] | nThin1 | vThin1 | nThin2 | vThin2 | yTip | yTip01 | xTip | xTip01 | vTongue | KEg0 (R alpha <= 1e-6) | gas part of the kinetic energy | liquid volume |')
    P('|' + '---|'*15)
    RO = {}
    for t in times_of('C_P', 'C_X'):
        for r in ('C_P', 'C_X') + tuple(refs):
            if 'a_' + t not in npz[r]:
                continue
            ro = readout(npz[r], t); RO[(r, t)] = ro
            P('| %s | %s | %d | %d | %s | %d | %s | %.4f | %.4f | %.4f | %.4f | %s | %s | %s | %.4f |' % (
                t, ('R ' if r[0] == 'F' else '') + r, ro['nBand'], ro['nThin1'], g(1e6*ro['vThin1']), ro['nThin2'],
                g(1e6*ro['vThin2']), ro['yTip'], ro['yTip01'], ro['xTip'], ro['xTip01'], g(1e6*ro['vTongue'], '%.5g'),
                g(1e3*ro['KEg0']), g(1e3*ro['KEgasPart']), 1e6*ro['vAll']))
    P()
    P('Check of the script against the function object (row of h, field time against the TPW line of the same step):')
    P()
    P('| row | t | vThin1 script / TPW | vThin2 script / TPW | yTip script / TPW | KEg0 script / TPW |')
    P('|---|---|---|---|---|---|')
    for r in ('C_P', 'C_X'):
        for t in times_of(r):
            st = [s for s in runs[r][0] if abs(s['t'] - float(t)) < 1e-9 and 'TPW.vThin2' in s]
            if not st or (r, t) not in RO:
                continue
            s = st[-1]; ro = RO[(r, t)]
            P('| %s | %s | %.6g / %.6g | %.6g / %.6g | %.6g / %.6g | %.6g / %.6g |' % (
                r, t, ro['vThin1'], s['TPW.vThin1'], ro['vThin2'], s['TPW.vThin2'], ro['yTip'], s['TPW.yTip'],
                ro['KEg0'], s['TPW.KEg0']))
    P()

# ---------------------------------------------------------------- per-step table of all rows (Q1-5, Q1-6, Q1-7, Q3, Q4)
P('## T5. Per-step read-outs of each run on its own mesh (time-weighted means over 0.2 to 0.3 s; iterations as means per step)')
P()
P('| row | steps to 0.3 s | p_rgh iterations to 0.3 s | final corrector per step | log10 of its initial residual | vThin1 | vThin2 | nThin2 | KEg0 | yTip at 0.24 / 0.28 / 0.3 | xTip at 0.3 | |asymZ| > 1e-6 at t | > 1e-5 | > 1e-4 | largest |asymZ| to 0.3 s |')
P('|' + '---|'*15)
T5 = {}
for tag, (steps, win) in list(runs.items()) + list(ext.items()):
    s3 = sel(steps, 0, 0.3)
    if not s3 or s3[-1]['t'] < 0.3 - 1e-9:
        note = ' (to %s s)' % g(steps[-1]['t'], '%.4g') if steps else ''
    else:
        note = ''
    f = fin(steps, 0.2, 0.3)
    def at(t, k):
        st = [s for s in steps if abs(s['t'] - t) < 1e-9 and k in s]
        return st[-1][k] if st else float('nan')
    az = [abs(s['TLA.asymZ']) for s in s3 if 'TLA.asymZ' in s]
    T5[tag] = dict(steps=len(s3), pit=sum(sum(s['pit']) for s in s3), fin=f[0], v1=tmean(steps, 'TPW.vThin1', 0.2, 0.3),
                   v2=tmean(steps, 'TPW.vThin2', 0.2, 0.3), ke=tmean(steps, 'TPW.KEg0', 0.2, 0.3))
    P('| %s%s | %d | %d | %s | %s | %s | %s | %s | %s | %s / %s / %s | %s | %s | %s | %s | %s |' % (
        tag, note, len(s3), T5[tag]['pit'], g(f[0], '%.3f'), g(f[1], '%.3f'), g(1e6*T5[tag]['v1']), g(1e6*T5[tag]['v2']),
        g(tmean(steps, 'TPW.nThin2', 0.2, 0.3), '%.1f'), g(1e3*T5[tag]['ke']),
        g(at(0.24, 'TPW.yTip'), '%.4f'), g(at(0.28, 'TPW.yTip'), '%.4f'), g(at(0.3, 'TPW.yTip'), '%.4f'), g(at(0.3, 'TPW.xTip'), '%.4f'),
        g(cross(s3, 1e-6), '%.4f'), g(cross(s3, 1e-5), '%.4f'), g(cross(s3, 1e-4), '%.4f'), g(max(az) if az else float('nan'), '%.3g')))
P()
if 'tw_X_w' in ext:
    s = ext['tw_X_w'][0]; f = fin(s, 0.2, 0.32)
    P('Check of the reader against the tables of `twophase` (X_w over 0.2 to 0.32 s: vThin1 54.91, vThin2 23.48, KEg0 28.63 mJ, final corrector 15.64): '
      'vThin1 %s, vThin2 %s, KEg0 %s, final corrector %s.' % (g(1e6*tmean(s, 'TPW.vThin1', 0.2, 0.32)), g(1e6*tmean(s, 'TPW.vThin2', 0.2, 0.32)),
                                                          g(1e3*tmean(s, 'TPW.KEg0', 0.2, 0.32)), g(f[0], '%.3f')))
    P()

# ---------------------------------------------------------------- Q2
REGN = ['detached', 'tongue tip', 'tongue body', 'left wall', 'bottom wall and obstacle faces', 'over and behind the obstacle', 'column and free surface']
q2rows = [r for r in ('C_P', 'C_X', 'F_P', 'F_X', 'C_Pslip', 'C_Xslip') if r in npz]
if q2rows:
    P('## T6. Q2: thin liquid by region (liquid volume, 1e-6 m^3; regions exclusive in this order of priority)')
    P()
    for key, nm in (('th2', 'two rings'), ('th1', 'one ring')):
        P('### Thin liquid, no alpha > 0.99 within ' + nm)
        P()
        P('| t (s) | field | ' + ' | '.join(REGN) + ' | sum | z layer 1 (at the wall) | z layer 2 | z interior (12 layers) | share of layers 1 and 2 |')
        P('|' + '---|'*(len(REGN) + 7))
        for t in TIMES:
            for r in q2rows:
                if 'a_' + t not in npz[r]:
                    continue
                rg = regions(npz[r], t)
                tot = sum(rg[key]); z = rg[key + 'z']
                P('| %s | %s | ' % (t, ('R ' if r[0] == 'F' else '') + r) + ' | '.join(g(1e6*v, '%.3g') for v in rg[key]) +
                  ' | %s | %s | %s | %s | %s |' % (g(1e6*tot), g(1e6*z[0], '%.3g'), g(1e6*z[1], '%.3g'), g(1e6*z[2], '%.3g'),
                                                 g((z[0] + z[1])/tot, '%.3f') if tot > 0 else 'nan'))
        P()
    P('### z profile of the two-ring thin liquid (liquid volume per cell layer in z, 1e-6 m^3, layers 1 to 16)')
    P()
    P('| t (s) | field | ' + ' | '.join(str(k + 1) for k in range(16)) + ' |')
    P('|' + '---|'*18)
    for t in ('0.24', '0.28'):
        for r in q2rows:
            if 'a_' + t in npz[r]:
                rg = regions(npz[r], t)
                P('| %s | %s | ' % (t, ('R ' if r[0] == 'F' else '') + r) + ' | '.join(g(1e6*v, '%.3g') for v in rg['th2k']) + ' |')
    P()

# ---------------------------------------------------------------- tongue: thickness profile and a map
prof = [r for r in ('C_P', 'C_X', 'F_P', 'F_X') if r in npz]
if len(prof) >= 2:
    yv = np.unique(np.round(Y[tong], 6)); ny = yv.size
    yrow = np.searchsorted(yv, np.round(Y, 6)); yrow[~tong] = 0
    xv = np.unique(np.round(X[tong], 6)); nx = xv.size
    xcol = np.searchsorted(xv, np.round(X, 6)); xcol[~tong] = 0
    dxT = 0.146*(4 - 2.16438)/38; dyT = 0.146*(4 - 0.32876)/84; dzT = LZ/16
    nm = lambda r: ('R ' if r[0] == 'F' else '') + r
    P('## T6b. Q2: the tongue as a sheet. Horizontal thickness T(y, z) = sum over x of alpha dx in the tongue region (mm)')
    P()
    P('The tongue rises steeply, so the sum over x at fixed height measures its thickness. One cell is %.2f mm wide in x. '
      'L1T(a, b) = sum over y and z of |T_a - T_b| dy dz does not see a shift of the sheet in x.' % (1e3*dxT))
    P()
    for t in ('0.24', '0.28', '0.3'):
        rows = [r for r in prof if 'a_' + t in npz[r]]
        if len(rows) < 2:
            continue
        Ts = {}; Xc = {}
        for r in rows:
            a = npz[r]['a_' + t]
            idx = yrow[tong]*16 + klay[tong]
            Ts[r] = np.bincount(idx, weights=a[tong]*dxT, minlength=ny*16).reshape(ny, 16)
            Xc[r] = np.bincount(idx, weights=a[tong]*dxT*X[tong], minlength=ny*16).reshape(ny, 16)
        P('### t = %s s' % t)
        P()
        P('| y (m) | ' + ' | '.join('%s: mean over z (min to max)' % nm(r) for r in rows) + ' | ' + ' | '.join('x centre %s' % nm(r) for r in rows) + ' |')
        P('|' + '---|'*(1 + 2*len(rows)))
        for j in range(0, ny, 4):
            if max(Ts[r][j].max() for r in rows) <= 0:
                continue
            c1 = ['%.2f (%.2f to %.2f)' % (1e3*Ts[r][j].mean(), 1e3*Ts[r][j].min(), 1e3*Ts[r][j].max()) for r in rows]
            c2 = [g(Xc[r][j].sum()/Ts[r][j].sum(), '%.4f') if Ts[r][j].sum() > 0 else '-' for r in rows]
            P('| %.4f | ' % yv[j] + ' | '.join(c1) + ' | ' + ' | '.join(c2) + ' |')
        P()
        P('| pair | L1T (1e-6 m^3) | L1 of alpha in the tongue region (1e-6 m^3) |')
        P('|---|---|---|')
        for i, r1 in enumerate(rows):
            for r2 in rows[i + 1:]:
                P('| %s, %s | %s | %s |' % (nm(r1), nm(r2), g(1e6*float(np.abs(Ts[r1] - Ts[r2]).sum()*dyT*dzT)),
                                           g(1e6*L1(npz[r1]['a_' + t], npz[r2]['a_' + t], tong))))
        P()
        ylo, yhi = {'0.24': (0.20, 0.33), '0.28': (0.25, 0.42), '0.3': (0.25, 0.45)}[t]
        band = (yv > ylo) & (yv < yhi)
        P('Upper tongue: the rows of y in %.2f to %.2f m (%d rows). CV = standard deviation over mean of the z-mean T over these rows '
          '(0 for a sheet of constant thickness, large for separate clumps). Gap rows: rows with z-mean T below half a cell width.' % (ylo, yhi, int(band.sum())))
        P()
        P('| field | liquid volume of the tongue region where T < one cell width | where T < two cell widths | highest y with z-mean T > 1 mm | rows (y, z) with T > 0.1 mm | upper tongue: mean T (mm) | CV | gap rows | largest z-mean T (mm) |')
        P('|---|---|---|---|---|---|---|---|---|')
        for r in rows:
            T = Ts[r]
            top = yv[np.nonzero(T.mean(axis=1) > 1e-3)[0].max()] if (T.mean(axis=1) > 1e-3).any() else 0.0
            Tb = T.mean(axis=1)[band]
            P('| %s | %s | %s | %.4f | %d | %.2f | %.3f | %d | %.2f |' % (nm(r), g(1e6*float(T[T < dxT].sum()*dyT*dzT)), g(1e6*float(T[T < 2*dxT].sum()*dyT*dzT)),
                                              top, int((T > 1e-4).sum()), 1e3*Tb.mean(), Tb.std()/max(Tb.mean(), 1e-30), int((Tb < 0.5*dxT).sum()), 1e3*Tb.max()))
        P()
    t = '0.28'
    rows = [r for r in ('C_P', 'C_X', 'F_P', 'F_X') if r in npz and 'a_' + t in npz[r]]
    if rows:
        P('### Map of alpha in the tongue region at t = %s s, cell layer 8 of 16 in z (x from %.3f to %.3f m to the right, y upwards; blank alpha <= 1e-6, `.` < 0.01, `:` < 0.25, `o` < 0.5, `O` < 0.75, `0` <= 0.99, `#` above)' % (t, xv[0], xv[-1]))
        P()
        P('```')
        P('y       ' + ' | '.join(nm(r).ljust(nx) for r in rows))
        sel8 = tong & (klay == 7)
        grids = {}
        for r in rows:
            G = np.zeros((ny, nx)); G[yrow[sel8], xcol[sel8]] = npz[r]['a_' + t][sel8]; grids[r] = G
        def ch(v):
            return ' ' if v <= 1e-6 else '.' if v < 0.01 else ':' if v < 0.25 else 'o' if v < 0.5 else 'O' if v < 0.75 else '0' if v <= 0.99 else '#'
        for j in range(ny - 1, -1, -1):
            if max(grids[r][j].max() for r in rows) <= 1e-6:
                continue
            P('%.4f  ' % yv[j] + ' | '.join(''.join(ch(v) for v in grids[r][j]) for r in rows))
        P('```')
        P()
    # which Courant number limits the time step
    P('## T5b. Time step: which Courant number limits it (the files set `maxCo 0.5` and `maxAlphaCo 0.5`)')
    P()
    P('Per window: steps, p_rgh iterations, final-corrector iterations per step, mean over the steps of the largest Courant number (Co) and of the largest interface Courant number (aCo) as the solver prints them before the step, and the share of steps in which Co exceeds aCo (then a cell outside the interface band limits the time step).')
    P()
    P('| row | window | steps | p_rgh iterations | final corrector per step | mean max Co | mean max aCo | share of steps with Co > aCo |')
    P('|---|---|---|---|---|---|---|---|')
    for tag in ('C_P', 'C_X', 'C_Xw10', 'C_Xpc', 'C_K', 'F_P', 'F_X', 'F_Xw10'):
        if tag not in runs:
            continue
        for (t0, t1) in ((0.0, 0.1), (0.1, 0.2), (0.2, 0.26), (0.26, 0.3), (0.2, 0.3), (0.0, 0.3)):
            ss = [s for s in sel(runs[tag][0], t0, t1) if s['pit'] and 'co' in s and 'aco' in s]
            if not ss:
                continue
            co = np.array([s['co'] for s in ss]); aco = np.array([s['aco'] for s in ss])
            P('| %s | %g to %g s | %d | %d | %.3f | %.3f | %.3f | %.3f |' % (tag, t0, t1, len(ss), sum(sum(s['pit']) for s in ss),
              np.mean([s['pit'][-1] for s in ss]), co.mean(), aco.mean(), float((co > aco).mean())))
    P()
    # where the largest velocity is
    P('## T5c. Where the largest Courant rate is (stored fields on the cells of h)')
    P()
    P('Courant rate of a cell = |Ux|/dx + |Uy|/dy + |Uz|/dz (1/s) with the spacing of mesh h at the cell, the time step follows from 0.5 over its largest value. '
      'For a restricted h/2 field U is the volume mean over the eight children, so its rate is a lower bound and the spacing is that of h. '
      'Speed = sqrt(2 ke / V) with the stored kinetic energy per unit density.')
    P()
    P('| t (s) | field | largest rate (1/s) | 0.5 / rate (1e-4 s) | at x | y | z | alpha there | speed there (m/s) | largest rate over the cells with alpha > 0.5 | largest speed with alpha <= 1e-6 | largest speed with alpha > 0.5 | cells with a rate above half the largest: alpha <= 1e-6 / 1e-6 to 0.5 / above 0.5 |')
    P('|' + '---|'*13)
    dxc = np.where(X < 0.292, 0.146*2/46, np.where(X < 0.316, 0.146*0.16438/8, 0.146*(4 - 2.16438)/38))
    dyc = np.where(Y < 0.048, 0.146*0.32876/16, 0.146*(4 - 0.32876)/84)
    for t in ('0.2', '0.24', '0.28'):
        for r in ('C_P', 'C_X', 'C_Xw10', 'C_K', 'F_P', 'F_X', 'F_Xw10'):
            if r not in npz or 'U_' + t not in npz[r]:
                continue
            a = npz[r]['a_' + t]; U = npz[r]['U_' + t]; sp = np.sqrt(2*npz[r]['ke_' + t]/V)
            rate = np.abs(U[:, 0])/dxc + np.abs(U[:, 1])/dyc + np.abs(U[:, 2])/dzT
            k = int(rate.argmax()); hi = rate > 0.5*rate[k]
            P('| %s | %s | %.1f | %.2f | %.4f | %.4f | %.4f | %.3g | %.2f | %.1f | %.2f | %.2f | %d / %d / %d |' % (
                t, nm(r), rate[k], 1e4*0.5/rate[k], X[k], Y[k], Z[k], a[k], sp[k], rate[a > 0.5].max(),
                sp[a <= 1e-6].max(), sp[a > 0.5].max(), int((hi & (a <= 1e-6)).sum()), int((hi & (a > 1e-6) & (a <= 0.5)).sum()),
                int((hi & (a > 0.5)).sum())))
    P()
    # every stored row: the shape of the upper tongue and the thickness difference to the references
    P('## T6c. The upper tongue of every stored row (definitions of T6b; L1T in 1e-6 m^3)')
    P()
    refs6 = [r for r in ('F_P', 'F_X') if r in npz]
    hdr = ['t (s)', 'field', 'vThin2 of the field', 'upper tongue mean T (mm)', 'CV', 'gap rows', 'largest z-mean T (mm)', 'liquid volume where T < one cell width']
    hdr += ['L1T to R %s' % r for r in refs6] + ['L1T to C_P', 'L1T to C_X']
    P('| ' + ' | '.join(hdr) + ' |'); P('|' + '---|'*len(hdr))
    def thick(r, t):
        a = npz[r]['a_' + t]
        return np.bincount(yrow[tong]*16 + klay[tong], weights=a[tong]*dxT, minlength=ny*16).reshape(ny, 16)
    for t in ('0.24', '0.28', '0.3'):
        ylo, yhi = {'0.24': (0.20, 0.33), '0.28': (0.25, 0.42), '0.3': (0.25, 0.45)}[t]
        band = (yv > ylo) & (yv < yhi)
        TT = {r: thick(r, t) for r in tags if 'a_' + t in npz[r]}
        for r in tags:
            if r not in TT:
                continue
            T = TT[r]; Tb = T.mean(axis=1)[band]
            row = [t, nm(r), g(1e6*readout(npz[r], t)['vThin2']), '%.2f' % (1e3*Tb.mean()), '%.3f' % (Tb.std()/max(Tb.mean(), 1e-30)),
                   str(int((Tb < 0.5*dxT).sum())), '%.2f' % (1e3*Tb.max()), g(1e6*float(T[T < dxT].sum()*dyT*dzT))]
            for q in refs6 + ['C_P', 'C_X']:
                row.append(g(1e6*float(np.abs(T - TT[q]).sum()*dyT*dzT)) if q in TT else 'nan')
            P('| ' + ' | '.join(row) + ' |')
    P()

# ---------------------------------------------------------------- per-step regions (TLR lines)
def tlr(folder):
    rows = []
    for lg in sorted(glob.glob(folder + '/log.solver.[0-9]')):
        for line in open(lg, errors='replace'):
            if line.startswith('TLR '):
                tok = line.split()
                try:
                    rows.append({k: float(v) for k, v in zip(tok[1::2], tok[2::2])})
                except ValueError:      # a line that the output of another rank cut (a run that is still writing)
                    pass
    return rows
TLRK = ['T2', 'O2', 'L2', 'z1_2', 'z2_2', 'B2', 'Lw2', 'T1', 'O1', 'L1', 'z1_1', 'z2_1', 'B1', 'Lw1']
anyt = False
for tag in runs:
    rr = tlr(I + '/runs/' + tag)
    if not rr:
        continue
    if not anyt:
        P('## T7. Q2: per-step split of the thin liquid (line TLR), value at the listed times and first time above 1e-6 m^3 and 5e-6 m^3')
        P()
        P('Columns: two rings (2) and one ring (1). T tongue region, O x >= 0.292 m outside the tongue region, L x < 0.292 m, z1 the cell layer at a z side wall, z2 the second layer, B cells with a face on the bottom wall or the obstacle, Lw cells with a face on the left wall.')
        P()
        anyt = True
    P('### ' + tag)
    P()
    P('| t (s) | ' + ' | '.join(TLRK) + ' |'); P('|' + '---|'*(len(TLRK) + 1))
    for tt in (0.1, 0.14, 0.16, 0.18, 0.2, 0.22, 0.24, 0.26, 0.28, 0.3):
        st = [r for r in rr if abs(r['t'] - tt) < 1e-9]
        if st:
            P('| %s | ' % g(tt) + ' | '.join(g(1e6*st[-1][k], '%.3g') for k in TLRK) + ' |')
    for thr in (1e-6, 5e-6):
        P('| first above %s | ' % g(thr) + ' | '.join(g(next((r['t'] for r in rr if r[k] > thr), float('nan')), '%.4f') for k in TLRK) + ' |')
    P()

# ---------------------------------------------------------------- Q3 / Q4
def rank(v):
    o = np.argsort(v); r = np.empty(len(v)); r[o] = np.arange(len(v)); return r
q3 = [t for t in ('C_P', 'C_Pb6', 'C_Pb12', 'C_Ps8', 'C_K', 'C_KCX', 'C_X', 'C_Xga', 'C_Xw10', 'C_Xpc', 'C_Xb6', 'C_Xb12', 'C_Xs8',
                  'C_Pslip', 'C_Xslip') if t in T5]
if q3 and 'C_P' in T5:
    refs = [r for r in ('F_P', 'F_X') if r in npz]
    P('## T8. Q3 and Q4: one-variable rows on h (per-step means over 0.2 to 0.3 s; L1 against the restricted h/2 fields in 1e-6 m^3)')
    P()
    hdr = ['row', 'steps to 0.3 s', 'p_rgh iterations to 0.3 s', 'final corrector per step', 'vThin1', 'vThin2', 'vThin2 / C_P', 'vThin2 / C_X',
           'KEg0', 'yTip at 0.28', '|asymZ| > 1e-6 at', '> 1e-5 at']
    for r in refs:
        hdr += ['L1 to R %s at 0.24' % r, 'at 0.28', 'at 0.3']
    hdr += ['L1 to C_P at 0.28', 'L1 to C_X at 0.28']
    P('| ' + ' | '.join(hdr) + ' |'); P('|' + '---|'*len(hdr))
    for t in q3:
        steps = runs[t][0]; s3 = sel(steps, 0, 0.3); x = T5[t]
        st = [s for s in steps if abs(s['t'] - 0.28) < 1e-9 and 'TPW.yTip' in s]
        row = [t, str(x['steps']), str(x['pit']), g(x['fin'], '%.3f'), g(1e6*x['v1']), g(1e6*x['v2']),
               g(x['v2']/T5['C_P']['v2'], '%.2f'), g(x['v2']/T5['C_X']['v2'], '%.2f') if 'C_X' in T5 else 'nan', g(1e3*x['ke']),
               g(st[-1]['TPW.yTip'], '%.4f') if st else 'nan', g(cross(s3, 1e-6), '%.4f'), g(cross(s3, 1e-5), '%.4f')]
        for r in refs:
            for tt in ('0.24', '0.28', '0.3'):
                ok = t in npz and 'a_' + tt in npz[t] and 'a_' + tt in npz[r]
                row.append(g(1e6*L1(npz[t]['a_' + tt], npz[r]['a_' + tt])) if ok else 'nan')
        for c in ('C_P', 'C_X'):
            ok = t in npz and c in npz and 'a_0.28' in npz[t] and 'a_0.28' in npz[c]
            row.append(g(1e6*L1(npz[t]['a_0.28'], npz[c]['a_0.28'])) if ok else 'nan')
        P('| ' + ' | '.join(row) + ' |')
    P()
    dv = [t for t in q3 if t.startswith('C_X') or t in ('C_K', 'C_KCX')]
    dv = [t for t in dv if t != 'C_Xslip']
    if len(dv) >= 4:
        a = np.array([T5[t]['v2'] for t in dv]); b = np.array([T5[t]['fin'] for t in dv])
        rs = float(np.corrcoef(rank(a), rank(b))[0, 1])
        P('Spearman rank correlation of vThin2 with the final-corrector iterations per step over the %d DAVOF rows (%s): %.3f.' % (len(dv), ', '.join(dv), rs))
        P()
# ---------------------------------------------------------------- the rows on h/2 among themselves
fine = [r for r in ('F_P', 'F_X', 'F_Xw10') if r in npz]
if len(fine) >= 2:
    P('## T9. The rows on h/2: restricted read-outs and L1 among them (1e-6 m^3)')
    P()
    hdr = ['t (s)', 'field', 'vThin1', 'vThin2', 'yTip01', 'KEg0', 'liquid volume'] + ['L1 to R %s' % r for r in fine] + ['L1 to C_P', 'L1 to C_X']
    P('| ' + ' | '.join(hdr) + ' |'); P('|' + '---|'*len(hdr))
    for t in ('0.1', '0.2', '0.24', '0.28', '0.3'):
        for r in fine:
            if 'a_' + t not in npz[r]:
                continue
            ro = readout(npz[r], t)
            row = [t, 'R ' + r, g(1e6*ro['vThin1']), g(1e6*ro['vThin2']), '%.4f' % ro['yTip01'], g(1e3*ro['KEg0']), '%.4f' % (1e6*ro['vAll'])]
            for q in fine + ['C_P', 'C_X']:
                row.append(g(1e6*L1(npz[r]['a_' + t], npz[q]['a_' + t])) if q in npz and 'a_' + t in npz[q] else 'nan')
            P('| ' + ' | '.join(row) + ' |')
    P()
open(OUT, 'w').write('\n'.join(out) + '\n')
print('written', OUT, len(out), 'lines')
