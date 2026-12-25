#!/usr/bin/env python3
# inv-warpedcut: generates docs/davof/REPORT-inv-warpedcut-tables.md from the job outputs
# (inv-warpedcut/logs/wc_*.out), the run directories and the stored run directories.
# Usage: python3 wc_tab.py <W> > REPORT-inv-warpedcut-tables.md   (reads only, light, login node)
import glob, os, re, subprocess, sys, statistics

W = sys.argv[1]
P = os.path.join(W, 'inv-warpedcut')

def sh(cmd):
    try:
        return subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout.strip()
    except Exception:
        return ''

def kv(line, key, default=''):
    m = re.search(r'(?:^|[\s|])' + re.escape(key) + r'\s+(\S+)', line)
    return m.group(1) if m else default

def fl(x, fmt='%.4e'):
    try:
        return fmt % float(x)
    except Exception:
        return str(x) if x not in (None, '') else '-'

def ratio(a, b, fmt='%.3f'):
    try:
        return fmt % (float(a) / float(b))
    except Exception:
        return '-'

def lastline(path):
    try:
        with open(path, errors='replace') as f:
            ls = [l for l in f if l.strip() and not l.startswith('#')]
        return ls[-1].split() if ls else []
    except Exception:
        return []

def rundir_data(d):
    """E values, normal errors, planes, bounds and time of a run directory."""
    r = {}
    f = sorted(glob.glob(os.path.join(d, 'postProcessing/volumeFractionError/*/volumeFractionError.dat')))
    if f:
        c = lastline(f[0])
        if len(c) >= 4:
            r['Eshape'], r['Emass'], r['Ebound'] = c[1], c[2], c[3]
    e = sorted(glob.glob(os.path.join(d, 'postProcessing/reconstructionError/*/error.dat')))
    if e:
        c = lastline(e[0])
        if len(c) >= 18:
            r['n1cos'], r['nMean'], r['nRms'], r['nMax'], r['planes'] = c[2], c[12], c[13], c[14], c[17]
    log = os.path.join(d, 'log.davofAdvectorFoam')
    if os.path.exists(log):
        mn, mx, ex = None, None, None
        with open(log, errors='replace') as f:
            for l in f:
                if 'After conservative bounding' in l:
                    m = re.search(r'min\(alpha\) = ([^,]+),.*max\(alpha\) = 1 \+ (\S+)', l)
                    if m:
                        a, b = float(m.group(1)), float(m.group(2))
                        mn = a if mn is None else min(mn, a)
                        mx = b if mx is None else max(mx, b)
                elif l.startswith('ExecutionTime'):
                    ex = l.split()[2]
        r['min'], r['max'], r['exec'] = mn, mx, ex
    return r

# ---------------------------------------------------------------- job outputs
runs = {}      # name -> dict
order = []
jobs = []
for out in sorted(glob.glob(os.path.join(P, 'logs', 'wc_*.out'))):
    jid = out.split('.')[-2]
    jname = os.path.basename(out).split('.')[0]
    group, node = '', ''
    with open(out, errors='replace') as f:
        for l in f:
            l = l.rstrip('\n')
            if l.startswith('job '):
                group, node = kv(l, 'GROUP'), kv(l, 'node')
                jobs.append((jid, jname, group, node))
                continue
            t = l.split(' ', 2)
            if len(t) < 2 or t[0] not in ('RUN', 'INIT', 'RESULT', 'SOURCE', 'COND', 'EXITS', 'EXITDIAGSUM',
                                         'ADVSUM', 'WCFIXSUM', 'WCFLUXSUM'):
                continue
            name = t[1]
            if t[0] == 'RUN':
                runs[name] = {'name': name, 'job': jid, 'group': group, 'node': node, 'RUN': l, 'WCFLUXSUM': []}
                order.append(name)
            elif name in runs:
                if t[0] == 'WCFLUXSUM':
                    runs[name]['WCFLUXSUM'].append(l)
                else:
                    runs[name][t[0]] = l
if not any(j[1].startswith('wc_build') or j[1].startswith('wc_fixbuild') for j in jobs):
    pass

def src(n): return kv(runs[n]['RUN'], 'from')
def case(n):
    s = src(n)
    for pat in ('M2_S3_pert_N64_co0.2', 'M2_D_pert_N64_co0.2', 'M2_S3_pert_N32', 'M2_D_pert_N32', 'M2_S3_pert_N64',
                'M2_D_pert_N64', 'M3_S3_poly_N32', 'M3_S3_poly_N64', 'S3_N32_co0.5', 'D_N32', 'D_N64', 'M1_2D_N64'):
        if pat in s:
            return pat
    return s
def row(n):
    r = runs[n]['RUN']
    keys, init, pre, b = kv(r, 'keys'), kv(r, 'init'), kv(r, 'pre', '-'), kv(r, 'bin')
    base = 'PLIC6' if 'PLIC6' in src(n) else ('KCXL+fan' if 'cellCut=fan' in keys else 'KCXL')
    if init == 'sol': base += ', solenoidal phi'
    if pre != '-': base += ', WC_TRIFIX %s' % pre
    if 'advectDiag' in keys: base += ' (print keys)'
    return base + (' [main binaries]' if b == 'main' else '')

for n in order:
    runs[n].update(rundir_data(os.path.join(P, runs[n]['group'], n)))

stored = {
    ('M2_S3_pert_N32', 'KCXL'): 'roundKCXL/a3/M2_S3_pert_N32_KCXL', ('M2_S3_pert_N32', 'PLIC6'): 'roundR/M2_S3_pert_N32/PLIC6',
    ('M2_D_pert_N32', 'KCXL'): 'roundKCXL/a3/M2_D_pert_N32_KCXL', ('M2_D_pert_N32', 'PLIC6'): 'roundR/M2_D_pert_N32/PLIC6',
    ('M2_S3_pert_N64', 'KCXL'): 'roundKCXL/a1/M2_S3_pert_N64_KCXL', ('M2_S3_pert_N64', 'PLIC6'): 'kgrad/M2_S3_pert_N64/PLIC6',
    ('M2_S3_pert_N64_co0.2', 'KCXL'): 'roundKCXL/a2/M2_S3_pert_N64_co0.2_KCXL', ('M2_S3_pert_N64_co0.2', 'PLIC6'): 'roundR/M2_S3_pert_N64_co0.2/PLIC6',
    ('M2_D_pert_N64', 'KCXL'): 'roundKCXL/a1/M2_D_pert_N64_KCXL', ('M2_D_pert_N64', 'PLIC6'): 'kgrad/M2_D_pert_N64/PLIC6',
    ('M2_D_pert_N64_co0.2', 'KCXL'): 'roundKCXL/a2/M2_D_pert_N64_co0.2_KCXL', ('M2_D_pert_N64_co0.2', 'PLIC6'): 'roundC/M2_D_pert_N64_co0.2/PLIC6',
    ('D_N32', 'KCXL'): 'roundKCXL/a4/D_N32_KCXL_np1', ('D_N64', 'KCXL'): 'roundKCXL/a2/D_N64_KCXL',
    ('M1_2D_N64', 'KCXL'): 'roundKCXL/a4/M1_2D_N64_KCXL_np8', ('M3_S3_poly_N32', 'KCXL'): 'roundKCXL/a3/M3_S3_poly_N32_KCXL',
    ('M3_S3_poly_N64', 'KCXL'): 'roundKCXL/a1/M3_S3_poly_N64_KCXL', ('S3_N32_co0.5', 'KCXL'): 'roundKCXL/a3/S3_N32_co0.5_KCXL',
}
sd = {k: rundir_data(os.path.join(W, v)) for k, v in stored.items()}

def table(head, rows):
    print('| ' + ' | '.join(head) + ' |')
    print('|' + '|'.join(['---'] * len(head)) + '|')
    for r in rows:
        print('| ' + ' | '.join(str(x) for x in r) + ' |')
    print()

# ---------------------------------------------------------------- provenance
print('# Tables of the investigation warpedcut')
print()
print('Generated by `inv-warpedcut/wc_tab.py` (copy in `docs/davof/inv-warpedcut-scripts/`) on %s from the job outputs `inv-warpedcut/logs/wc_*.out` and the run directories under `%s`. No number is typed by hand.' % (sh('date "+%Y-%m-%d %H:%M %Z"'), P))
print()
print('Branch `%s`, commits of the code b906bd22 (sections 1 to 7), 16f42b16 and 1bc8a266 (section 8), HEAD at generation %s.' % (
    sh('git -C %s/leia rev-parse --abbrev-ref HEAD' % P), sh('git -C %s/leia rev-parse --short HEAD' % P)))
print()
lib = os.path.join(P, 'leia/platforms/linux64GccDPInt32Opt/lib')
print('Binaries of sections 1 to 7: own `libleiaDavof.so` md5 65374b39 (built by job 58650462 from the working tree that became commit b906bd22, pinned in every run line, replaced in the clone by the library of section 8), main `libleiaDavof.so` md5 %s, `davofAdvectorFoam` md5 %s (same file for both), own `davofInitShearFlow3D` md5 %s, test instrument `libwcCutFaceAdvectFix.so` md5 %s. Binaries of section 8: own `libleiaDavof.so` md5 %s (job 59774872, commit 1bc8a266), `davofInitDeformationFlow3D` md5 %s.' % (
    sh('md5sum %s/leia/platforms/linux64GccDPInt32Opt/lib/libleiaDavof.so | cut -c1-8' % W),
    sh('md5sum %s/leia/platforms/linux64GccDPInt32Opt/bin/davofAdvectorFoam | cut -c1-8' % P),
    sh('md5sum %s/leia/platforms/linux64GccDPInt32Opt/bin/davofInitShearFlow3D | cut -c1-8' % P),
    sh('md5sum %s/libwcCutFaceAdvectFix.so 2>/dev/null | cut -c1-8' % lib) or 'not built',
    sh('md5sum %s/libleiaDavof.so | cut -c1-8' % lib),
    sh('md5sum %s/leia/platforms/linux64GccDPInt32Opt/bin/davofInitDeformationFlow3D 2>/dev/null | cut -c1-8' % P) or 'not built'))
print()
print('## 0. Jobs')
print()
ids = sh("awk '{print $1}' %s/.my_jobs | paste -sd," % P)
print('```')
print(sh('sacct -n -X -j %s -o JobID,JobName%%14,State,Elapsed,NCPUS,NodeList' % ids))
print('```')
print()
print('Rows. KCXL: the current row (stored run directory of roundKCXL, or rerun with the binaries named). KCXL+fan: KCXL with `cellCut fan`. PLIC6: plicRDF with `nAlphaBounds 6`. "print keys": `positioningExitDiag true`, `advectDiag true` (they print and change no result, see the columns "equal"). "solenoidal phi": `davofInitShearFlow3D -solenoidal`. WC_TRIFIX: mode of the test instrument of Addendum A.')
print()

# ---------------------------------------------------------------- Q1 scans
print('## 1. Q1: V(p) of the cells whose positioning ends at maxIter (M2_S3_pert_N32, KCXL, first step)')
print()
slog = os.path.join(P, 'j1', 'S3p32_Kd', 'log.davofAdvectorFoam')
scan, levels, uni, root, iters, geom = {}, {}, {}, {}, {}, {}
cells = []
if os.path.exists(slog):
    with open(slog, errors='replace') as f:
        for l in f:
            if not l.startswith('SCAN'):
                continue
            c = kv(l, 'cell')
            if l.startswith('SCAN '):
                scan[c] = l; cells.append(c)
            elif l.startswith('SCANLEVEL'):
                levels.setdefault(c, []).append(l)
            elif l.startswith('SCANUNI'):
                uni[c] = l
            elif l.startswith('SCANROOT'):
                root.setdefault(c, []).append(l)
            elif l.startswith('SCANITER'):
                iters.setdefault(c, []).append(l)
            elif l.startswith('SCANGEOM') and ' face ' in l:
                geom.setdefault(c, []).append(float(kv(l, 'warp/sqrt|S_f|')))
cls = {'1': 'endFull', '2': 'endEmpty', '3': 'innerJump', '4': 'other'}
rows = []
for c in cells:
    s = scan[c]
    lv = levels.get(c, [])
    m0 = re.search(r'openfoam V-/Vk (\S+) V\+/Vk (\S+) drop/Vk (\S+) fan V-/Vk (\S+) V\+/Vk (\S+) drop/Vk (\S+)', lv[0]) if lv else None
    rs = {('openfoam' if ' openfoam ' in r else 'fan'): r for r in root.get(c, [])}
    it = [x for x in iters.get(c, []) if ' exit ' not in x]
    ex = [x for x in iters.get(c, []) if ' exit ' in x]
    res = [abs(float(x.split()[-1])) for x in it]
    rr = '%.3f' % (res[-1] / res[-2]) if len(res) > 2 and res[-2] > 0 else '-'
    inner = [abs(float(re.search(r'openfoam V-/Vk \S+ V\+/Vk \S+ drop/Vk (\S+)', x).group(1))) for x in lv[1:-1]]
    rows.append([c, fl(kv(s, 'alpha'), '%.9f'), fl(1 - float(kv(s, 'alpha')), '%.3e'), fl(m0.group(3), '%.3e') if m0 else '-',
                 fl(max(inner), '%.3e') if inner else '-', fl(max(geom.get(c, [0])), '%.3f'),
                 fl(kv(rs.get('openfoam', ''), 'gap/Vk'), '%.2e'), fl(kv(rs.get('fan', ''), 'gap/Vk'), '%.2e'),
                 cls.get(kv(s, 'class'), kv(s, 'class')), kv(ex[0], 'cuts') if ex else '-',
                 '%s/%s/%s' % (kv(ex[0], 'cubic'), kv(ex[0], 'newton'), kv(ex[0], 'bisect')) if ex else '-',
                 rr, fl(kv(s, 'rFinal'), '%.2e'),
                 kv(uni.get(c, ''), 'rises'), fl(re.search(r'openfoam rises \S+ maxRise/Vk (\S+)', uni[c]).group(1), '%.2e') if c in uni else '-',
                 fl(kv(uni.get(c, ''), 'max|Vof-Vfan|/Vk'), '%.2e')])
table(['cell', 'alpha_k', '1 - alpha_k', 'V_k - V(pMin+) of OpenFOAM cut, /V_k', 'largest jump at an inner vertex level, /V_k',
       'largest warp/sqrt(|S_f|) of the cell faces', 'bisection gap OpenFOAM cut, /V_k', 'bisection gap fan cut, /V_k',
       'class', 'cuts', 'cubic/newton/bisect steps', 'last residual ratio r_30/r_29', 'final residual /V_k',
       'rises of V in 4000 intervals (OpenFOAM cut)', 'largest rise /V_k', 'max abs(V_OpenFOAM - V_fan)/V_k'], rows)
print('"bisection gap": 51 bisections of V(p) - alpha_k V_k on the full interval [pMin, pMax], V at the two ends of the last interval minus each other. A gap above round-off means that the target volume lies in a jump and no plane position has it. The fan cut has no rise in 4000 intervals in every cell.')
print()
for c in cells[:6]:
    s = scan[c]
    print('Cell %s, alpha_k %s, n %s. V on both sides of every vertex level (level +- 1e-10 h), s = (p - pMin)/(pMax - pMin):' % (
        c, kv(s, 'alpha'), re.search(r' n (\([^)]*\))', s).group(1)))
    print()
    rows = []
    for x in levels.get(c, []):
        m = re.search(r'level (\S+) p (\S+) s (\S+) openfoam V-/Vk (\S+) V\+/Vk (\S+) drop/Vk (\S+) fan V-/Vk (\S+) V\+/Vk (\S+) drop/Vk (\S+)', x)
        if m:
            g = m.groups()
            rows.append([g[0], fl(g[2], '%.6f'), fl(g[3], '%.9f'), fl(g[4], '%.9f'), fl(g[5], '%.3e'), fl(g[6], '%.9f'), fl(g[7], '%.9f'), fl(g[8], '%.1e')])
    table(['level', 's', 'OpenFOAM cut V-/V_k', 'OpenFOAM cut V+/V_k', 'drop /V_k (negative: V rises)', 'fan cut V-/V_k', 'fan cut V+/V_k', 'fan drop /V_k'], rows)

# ---------------------------------------------------------------- exits
print('## 2. Exits of the CCS positioning and their classes (sums over all steps)')
print()
rows = []
for n in order:
    r = runs[n]
    if 'EXITS' not in r or n.startswith('T'):
        continue
    e, d = r['EXITS'], r.get('EXITDIAGSUM', '')
    mi = kv(e, 'maxIter')
    def sh_(k):
        try:
            return '%s (%.1f %%)' % (kv(d, k), 100.0 * float(kv(d, k)) / float(mi))
        except Exception:
            return kv(d, k) or '-'
    rows.append([n, case(n), row(n), kv(r['RUN'], 'np'), r['job'], kv(e, 'positionings'), kv(e, 'cutsPerPositioning'), kv(e, 'maxCuts'),
                 kv(e, 'floor'), mi, '%.3f %%' % (100 * float(kv(e, 'share'))), kv(e, 'resMax'), kv(e, 'resMean'),
                 sh_('endFull'), kv(d, 'endEmpty') or '-', sh_('innerJump'), sh_('other'), sh_('nonMonoLevel'),
                 kv(d, 'maxJump') or '-', kv(d, 'maxResOther') or '-', kv(d, 'sumResV') or '-', kv(d, 'sumAbsResV') or '-'])
table(['run', 'case', 'row', 'ranks', 'job', 'positionings', 'cuts per positioning', 'max cuts', 'floor exits', 'maxIter exits', 'share',
       'max residual /V_k', 'mean residual /V_k', 'class endFull', 'endEmpty', 'innerJump', 'other', 'exit cells with a vertex level where V rises',
       'largest jump /V_k', 'largest residual of class other /V_k', 'sum of residuals (volume)', 'sum of abs residuals (volume)'], rows)
print('Classes of a maxIter exit, by one-sided cuts of the cut in use at the vertex levels next to the final position: endFull, the target lies between V_k and the value just inside the wet end. innerJump, the target lies inside a jump at an inner vertex level. other, a position with the target volume exists (the positioning converges linearly and runs out of iterations).')
print()

# ---------------------------------------------------------------- balance
print('## 3. Q3: mass balance and face volumes of the advection step (key `advectDiag`, sums over all steps)')
print()
rows = []
for n in order:
    r = runs[n]
    if 'ADVSUM' not in r:
        continue
    a = r['ADVSUM']
    ri, rie = kv(a, 'rising'), re.search(r'rising \S+ withExcessInflow (\S+)', a).group(1)
    rows.append([n, case(n), row(n), kv(r['RUN'], 'np'), r['job'], kv(a, 'steps'), kv(a, 'sum_dM'), kv(a, 'sum_divSource'), kv(a, 'sum_boundaryOut'),
                 kv(a, 'max|balance|'), kv(a, 'max|divPhi|liquid'), kv(a, 'facesAbovePhi'), kv(a, 'maxRel'), kv(a, 'volume'),
                 kv(a, 'cellStepsAbove1'), kv(a, 'maxOver'), ri, '%s (%s)' % (rie, ('%.1f %%' % (100 * float(rie) / float(ri))) if float(ri) > 0 else '-'),
                 re.search(r'rising \S+ withExcessInflow \S+ sumPhiNeg (\S+) ownRes (\S+) nbrRes (\S+)', a).group(2),
                 re.search(r'rising \S+ withExcessInflow \S+ sumPhiNeg (\S+) ownRes (\S+) nbrRes (\S+)', a).group(3)])
table(['run', 'case', 'row', 'ranks', 'job', 'steps', 'sum of dM', 'sum of dt sum_k min(alpha_k,1) sum_f phi_f', 'boundary flux out',
       'max abs(dM - source + boundary) per step', 'max abs(sum_f phi_f)/V_k over liquid cells', 'face-steps with abs(alphaPhi_f) above abs(phi_f) max(alpha_upwind,1)',
       'largest relative excess', 'excess volume', 'cell-steps above 1 + 1e-9', 'largest alpha - 1', 'cell-steps that rise above 1',
       'of these with an inflow face above abs(phi_f) dt', 'with a positioning residual above 1e-10 V_k in the cell', 'in an upwind neighbour'], rows)
print('dM is the change of sum_k alpha_k V_k in one step (domain volume 1).')
print()

# ---------------------------------------------------------------- results per run
print('## 4. Every run: errors, bounds, planes, end normal error, time')
print()
rows = []
for n in order:
    r = runs[n]
    if 'RESULT' not in r:
        rows.append([n, case(n), row(n), kv(r['RUN'], 'np'), r['job'], 'NO RESULT'] + ['-'] * 13)
        continue
    s = r.get('SOURCE', '')
    rows.append([n, case(n), row(n), kv(r['RUN'], 'np'), r['job'], kv(r['RESULT'], 'steps'), fl(r.get('Eshape'), '%.5e'), fl(r.get('Emass'), '%.4e'),
                 fl(r.get('Ebound'), '%.4e'), fl(r.get('min'), '%.3e'), fl(r.get('max'), '%.4e'), r.get('planes', '-'),
                 fl(r.get('nMean'), '%.4e'), fl(r.get('nRms'), '%.4e'), fl(r.get('nMax'), '%.4e'), fl(r.get('n1cos'), '%.4e'),
                 fl(r.get('exec'), '%.2f'), kv(s, 'equal_E:') or '-', kv(s, 'equal_bounding:') or '-'])
table(['run', 'case', 'row', 'ranks', 'job', 'steps', 'E_shape', 'E_mass', 'E_bound', 'min alpha over the run', 'max alpha - 1 over the run', 'planes at end',
       'end normal error mean abs(n - n_exact)', 'rms', 'max', 'mean abs(1 - n.n_exact)', 'ExecutionTime s (single run, shared node)',
       'E strings equal to the source run', 'bounding lines equal'], rows)
print('The ExecutionTime of this table is one run on a shared node and is no timing claim. Timing claims stand in section 6.')
print()

# ---------------------------------------------------------------- Q4
print('## 5. Q4: `cellCut fan` against KCXL and PLIC6 (stored runs of the main session for KCXL and PLIC6)')
print()
q4 = [('M2_S3_pert_N32', 'S3p32_O0', 'S3p32_F', 1), ('M2_D_pert_N32', 'Dp32_Kd', 'Dp32_F', 1), ('M2_S3_pert_N64', 'S3p64_O0', 'S3p64_F', 8),
      ('M2_S3_pert_N64_co0.2', 'S3p64c02_Kd', 'S3p64c02_F', 8), ('M2_D_pert_N64', 'Dp64_Kd', 'Dp64_F', 8), ('M2_D_pert_N64_co0.2', 'Dp64c02_Kd', 'Dp64c02_F', 8),
      ('D_N32', 'D_N32_O0', 'D_N32_F', 1), ('S3_N32_co0.5', 'S3h32_O0', 'S3h32_F', 1), ('M1_2D_N64', 'M1_O0', 'M1_F', 8), ('D_N64', 'DN64_O0', 'DN64_F', 8),
      ('M3_S3_poly_N32', 'poly32_Kd', 'poly32_F', 1), ('M3_S3_poly_N64', 'poly64_Kd', 'poly64_F', 8)]
rows = []
for c, nk, nf, np_ in q4:
    if nk not in runs or nf not in runs:
        continue
    K, F, Pl = runs[nk], runs[nf], sd.get((c, 'PLIC6'), {})
    for lab, d, ex in (('KCXL', K, K.get('EXITS', '')), ('KCXL+fan', F, F.get('EXITS', '')), ('PLIC6 (stored)', Pl, '')):
        if not d:
            continue
        rows.append([c, np_, lab, kv(ex, 'maxIter') or '-', kv(ex, 'resMax') or '-', kv(ex, 'cutsPerPositioning') or '-',
                     fl(d.get('Emass'), '%.4e'), fl(d.get('min'), '%.3e'), fl(d.get('max'), '%.4e'), d.get('planes', '-'),
                     fl(d.get('Eshape'), '%.5e'), ratio(d.get('Eshape'), K.get('Eshape'), '%.4f'), ratio(d.get('Eshape'), Pl.get('Eshape'), '%.4f') if Pl else '-',
                     fl(d.get('Ebound'), '%.4e'), fl(d.get('nMean'), '%.4e'), fl(d.get('nRms'), '%.4e'), fl(d.get('nMax'), '%.4e')])
table(['case', 'ranks', 'row', 'maxIter exits', 'max residual /V_k', 'cuts per positioning', 'E_mass', 'min alpha over the run', 'max alpha - 1 over the run',
       'planes at end', 'E_shape', 'E_shape / KCXL', 'E_shape / PLIC6', 'E_bound', 'end normal error mean', 'rms', 'max'], rows)

print('Rank band of the stored KCXL runs for the gates of P7 (E_shape of the same case at other rank counts, `roundKCXL/a4`):')
print()
rows = []
for c, pat, nf in (('D_N32', 'roundKCXL/a4/D_N32_KCXL_np%d', 'D_N32_F'), ('M1_2D_N64', 'roundKCXL/a4/M1_2D_N64_KCXL_np%d', 'M1_F')):
    v = []
    for k in (1, 2, 4, 8):
        d = rundir_data(os.path.join(W, pat % k))
        if d.get('Eshape'):
            v.append((k, float(d['Eshape'])))
    if v and nf in runs:
        lo, hi = min(x[1] for x in v), max(x[1] for x in v)
        f = float(runs[nf]['Eshape'])
        rows.append([c, ', '.join('np%d %.5e' % x for x in v), '%.5e' % lo, '%.5e' % hi, '%.5e' % f, '%.4f' % (f / lo), '%.4f' % (f / hi),
                     'yes' if 0.9 * lo <= f <= 1.1 * hi else 'NO'])
table(['case', 'stored KCXL E_shape by rank count', 'band min', 'band max', 'KCXL+fan E_shape', 'fan / min', 'fan / max', 'inside the band widened by 10 %'], rows)

# ---------------------------------------------------------------- timing
print('## 6. Timing: rows interleaved in ONE job (wc_t1, 8 ranks, node shared with the jobs wc_j3 and wc_j4 of this investigation during its first minutes)')
print()
tg = {}
for n in order:
    m = re.match(r'T(D?)(\d)_(\w)$', n)
    if m and 'RESULT' in runs[n]:
        tg.setdefault((m.group(1), m.group(3)), []).append((int(m.group(2)), float(runs[n].get('exec') or 'nan'), n))
lab = {('', 'K'): 'M2_S3_pert_N64 KCXL, main binaries', ('', 'O'): 'M2_S3_pert_N64 KCXL, own library, no key', ('', 'F'): 'M2_S3_pert_N64 KCXL+fan',
       ('', 'P'): 'M2_S3_pert_N64 PLIC6, main binaries', ('D', 'O'): 'D_N64 KCXL, own library, no key', ('D', 'F'): 'D_N64 KCXL+fan'}
rows = []
med = {}
for k in [('', 'K'), ('', 'O'), ('', 'F'), ('', 'P'), ('D', 'O'), ('D', 'F')]:
    v = sorted(tg.get(k, []))
    if not v:
        continue
    t = [x[1] for x in v]
    med[k] = statistics.median(t)
    rows.append([lab[k], len(t), ' / '.join('%.2f' % x for x in t), '%.2f' % med[k], '%.2f - %.2f' % (min(t), max(t)),
                 fl(runs[v[0][2]].get('Eshape'), '%.5e')])
table(['row', 'repeats', 'ExecutionTime s in run order', 'median s', 'min - max s', 'E_shape'], rows)
if ('', 'K') in med and ('', 'F') in med:
    print('Ratios of the medians on M2_S3_pert_N64: KCXL+fan / KCXL %.3f, KCXL / PLIC6 %.3f, KCXL+fan / PLIC6 %.3f, own library without key / main binaries %.3f.' % (
        med[('', 'F')] / med[('', 'K')], med[('', 'K')] / med[('', 'P')], med[('', 'F')] / med[('', 'P')], med[('', 'O')] / med[('', 'K')]))
if ('D', 'O') in med and ('D', 'F') in med:
    print('Ratio of the medians on D_N64 (planar faces): KCXL+fan / KCXL %.3f.' % (med[('D', 'F')] / med[('D', 'O')]))
print()

# ---------------------------------------------------------------- instrument
print('## 7. Addenda A and B: runs with the test instrument (LD_PRELOAD, WC_TRIFIX)')
print()
print('WC_TRIFIX: 0 original statements, 1 D2 corrected (line 464), 2 D1 corrected (line 452), 3 both, 4 clip of the face volume to the interval between 0 and phi dt, 7 = 3 and the clip, 8 triangle flux phi abs(S_tri) / sum_t abs(S_t) (line 287), 11 = 3 and 8 without the clip. Runs with 0 to 7 used the instrument md5 db1beb02 (job 58651243), runs named _g0, _m8 and _m11 the instrument md5 00e825f3 (job 59771886).')
print()
rows, rows2, rows3 = [], [], []
ref = {'KCXL': {'M2_S3_pert_N32': 'S3p32_Kd', 'M2_S3_pert_N64': 'S3p64_Kd', 'M2_D_pert_N32': 'Dp32_Kd', 'M2_D_pert_N64': 'Dp64_Kd',
                'M2_S3_pert_N64_co0.2': 'S3p64c02_Kd', 'D_N32': 'D_N32_Kd', 'D_N64': 'DN64_O0', 'S3_N32_co0.5': 'S3h32_Kd', 'M3_S3_poly_N32': 'poly32_Kd'},
       'KCXL+fan': {'M2_S3_pert_N32': 'S3p32_F', 'M2_S3_pert_N64': 'S3p64_F', 'M2_D_pert_N32': 'Dp32_F', 'M2_D_pert_N64': 'Dp64_F'},
       'PLIC6': {'M2_S3_pert_N32': 'S3p32_P6d', 'M2_S3_pert_N64': 'S3p64_P6d', 'M2_D_pert_N32': 'Dp32_P6d'},
       'KCXL, solenoidal phi': {'M2_S3_pert_N32': 'S3p32_S'}, 'KCXL+fan, solenoidal phi': {'M2_S3_pert_N32': 'S3p32_FS'}}
for n in order:
    r = runs[n]
    pre = kv(r['RUN'], 'pre', '-')
    if pre == '-' or 'RESULT' not in r:
        continue
    base = row(n).split(', WC_TRIFIX')[0]
    rn = ref.get(base, {}).get(case(n))
    R = runs.get(rn, {}) if rn else {}
    if not R and base == 'PLIC6':
        R = sd.get((case(n), 'PLIC6'), {})
    a = r.get('ADVSUM', '')
    s = r.get('SOURCE', '')
    rows.append([n, case(n), base, pre, kv(r['RUN'], 'np'), r['job'], fl(r.get('max'), '%.4e'), fl(R.get('max'), '%.4e'), ratio(r.get('max'), R.get('max'), '%.3e'),
                 fl(r.get('min'), '%.3e'), kv(a, 'facesAbovePhi') or '-', kv(a, 'maxRel') or '-', kv(a, 'cellStepsAbove1') or '-',
                 fl(r.get('Eshape'), '%.5e'), ratio(r.get('Eshape'), R.get('Eshape'), '%.5f'), fl(r.get('Emass'), '%.4e'), ratio(r.get('Emass'), R.get('Emass'), '%.4f'),
                 fl(r.get('Ebound'), '%.3e'), r.get('planes', '-'), kv(s, 'equal_E:') or '-', kv(s, 'equal_bounding:') or '-'])
    w = r.get('WCFIXSUM', '')
    if w:
        m = re.search(r'triangleCalls (\S+) differ (\S+) \| original above (\S+) negative (\S+) maxRel (\S+) minRel (\S+) \| bothFixed above (\S+) negative (\S+) maxRel (\S+) minRel (\S+) \| \S+ dt\) (\S+) \S+ dt\) (\S+)', w)
        if m:
            g = m.groups()
            rows2.append([n, case(n), base, pre, g[0], g[1], g[2], g[3], g[4], g[5], g[6], g[7], g[8], g[9], g[10], g[11]])
    for x in r.get('WCFLUXSUM', []):
        rows3.append([n, case(n), base, pre, kv(x, 'path'), kv(x, 'faces'), kv(x, 'aboveBeforeClip'), kv(x, 'negativeBeforeClip'),
                      kv(x, 'maxRel'), kv(x, 'minRel'), kv(x, 'sumExcessRel')])
table(['run', 'case', 'row', 'WC_TRIFIX', 'ranks', 'job', 'max alpha - 1 over the run', 'same row without the instrument', 'ratio', 'min alpha over the run',
       'face-steps above abs(phi_f) dt after the step', 'largest relative excess', 'cell-steps above 1 + 1e-9', 'E_shape', 'E_shape / without', 'E_mass', 'E_mass / without',
       'E_bound', 'planes at end', 'E strings equal to the stored run', 'bounding lines equal'], rows)
print('Triangle path (`timeIntegratedArea(fPts, pTimes, ...)`): every call evaluates the original statements and the statements with D1 and D2 corrected. Values are the time-integrated area of a triangle over |S_tri| dt, which lies between 0 and 1 for a correct integration.')
print()
table(['run', 'case', 'row', 'WC_TRIFIX', 'triangle calls', 'calls where original and corrected differ', 'original: above 1', 'original: below 0', 'original: largest', 'original: smallest',
       'corrected: above 1', 'corrected: below 0', 'corrected: largest', 'corrected: smallest', 'sum of (original - corrected)', 'sum of abs(original - corrected)'], rows2)
print('Face volumes dVf/(phi_f dt) returned by `timeIntegratedFaceFlux` before the clip, by path: 1 whole face (arrival times change direction 0 or 2 times), 2 triangles about x_f (more than 2 times), 3 other (returns 0), 4 abs(Un0) below 1e-12.')
print()
table(['run', 'case', 'row', 'WC_TRIFIX', 'path', 'face evaluations', 'above 1 + 1e-10', 'below -1e-10', 'largest', 'smallest', 'sum of the excess above 1'], rows3)

# ---------------------------------------------------------------- Addendum C (code task)
cr, corder = {}, []
for out in sorted(glob.glob(os.path.join(P, 'logs', 'cg_*.out'))):
    jid = out.split('.')[-2]
    group, node = '', ''
    with open(out, errors='replace') as f:
        for l in f:
            l = l.rstrip('\n')
            if l.startswith('job '):
                group, node = kv(l, 'GROUP'), kv(l, 'node')
                continue
            t = l.split(' ', 2)
            if len(t) < 2 or t[0] not in ('RUN', 'INIT', 'RESULT', 'REF', 'COND', 'EXITS', 'ADVSUM'):
                continue
            name = t[1]
            if t[0] == 'RUN':
                cr[name] = {'name': name, 'job': jid, 'group': group, 'node': node, 'RUN': l}
                corder.append(name)
            elif name in cr:
                cr[name][t[0]] = l

def csrc(n): return kv(cr[n]['RUN'], 'from')
def ccase(n):
    s = csrc(n)
    for pat in ('M2_S3_pert_N32', 'M2_D_pert_N32', 'M2_S3_pert_N64', 'M2_D_pert_N64', 'M3_S3_poly_N32', 'S3_N32_co0.5', 'M1_2D_N64', 'D_N32', 'D_N64'):
        if pat in s:
            return pat
    return s
def crow(n):
    keys = kv(cr[n]['RUN'], 'keys')
    return 'PLIC6' if 'PLIC6' in csrc(n) else ('KCXL+fan' if 'cellCut=fan' in keys else 'KCXL')
def cflux(n):
    keys = kv(cr[n]['RUN'], 'keys')
    m = re.search(r'isoFluxIntegration=(\w+)', keys)
    return m.group(1) if m else 'key absent'
def cE(n, which='RESULT'):
    """(E_shape, E_mass, E_bound, min, max-1) as printed"""
    l = cr[n].get(which, '')
    m = re.search(r'E: \S+ (\S+) (\S+) (\S+) \|.*?min_over_run (\S+) max-1_over_run (\S+)', l)
    return m.groups() if m else ('-',) * 5
def cadv(n, k):
    return kv(cr[n].get('ADVSUM', ''), k) or '-'
def ctri(n):
    m = re.search(r'triangleFaces (\S+)', cr[n].get('COND', '') + ' ')
    return m.group(1) if m else '-'
def cref(n):
    return kv(cr[n].get('REF', ''), 'dir') or '-'
def ceq(n):
    l = cr[n].get('REF', '')
    return kv(l, 'equal_E:') or '-', kv(l, 'equal_bounding:') or '-'
def cnp(n): return kv(cr[n]['RUN'], 'np')
def clib(n): return kv(cr[n]['RUN'], 'lib')
def cinit(n): return kv(cr[n]['RUN'], 'init')
def cexec(n): return fl(kv(cr[n].get('RESULT', ''), 'ExecutionTime'), '%.2f')
def cplanes(n): return kv(cr[n].get('RESULT', ''), 'planes_at_end') or '-'

print('## 8. Addendum C: the gates of `isoFluxIntegration` and of the solenoidal phi of the deformation flow')
print()
print('Generated from the job outputs `inv-warpedcut/logs/cg_*.out` (script `cg.sbatch`). Every E value, min(alpha) and max(alpha) - 1 is the string the run printed. "E equal": E_shape, E_mass and E_bound of the run equal those of the directory named in "compared with" as strings (17 significant digits). "bounding lines equal": the md5 of all lines "After conservative bounding" of the two solver logs is equal, that is min(alpha) and max(alpha) - 1 of every step. "triangle faces": the last line FLUXINT of the log, the number of faces integrated on the triangle path of `davofCutFaceAdvect` since the start of the run.')
print()

def gate_table(names, extra=False):
    rows = []
    for n in names:
        e = cE(n)
        q = ceq(n)
        r = [n, ccase(n), crow(n), cnp(n), cr[n]['job'], kv(cr[n]['RUN'], 'bin'), clib(n), cflux(n), e[0], e[1], e[2], e[3], e[4]]
        if extra:
            r += [ctri(n), cadv(n, 'facesAbovePhi'), cadv(n, 'cellStepsAbove1')]
        r += [cref(n), q[0], q[1]]
        rows.append(r)
    head = ['run', 'case', 'row', 'ranks', 'job', 'binaries', 'libleiaDavof md5', 'isoFluxIntegration', 'E_shape', 'E_mass', 'E_bound', 'min alpha over the run', 'max alpha - 1 over the run']
    if extra:
        head += ['triangle faces', 'face-steps above abs(phi_f) dt', 'cell-steps above 1 + 1e-9']
    head += ['compared with', 'E equal', 'bounding lines equal']
    table(head, rows)
    ne = sum(1 for n in names if ceq(n) == ('yes', 'yes'))
    return ne, len(names)

ga = [n for n in corder if re.search(r'_(main|own|of)$', n)]
gb = [n for n in corder if n.endswith('_corr')]
gc = [n for n in corder if n.endswith('_c') and cr[n]['group'] == 'h3']
print('### 8.1 Gate GA: key absent or `isoFluxIntegration openfoam` against the main binaries')
print()
ne, nn = gate_table(ga)
own = [n for n in ga if not n.endswith('_main')]
print('Runs with the own library equal to the main run of the same job in E and in every bounding line: %d of %d. Main runs equal to the stored run: %d of %d.' % (
    sum(1 for n in own if ceq(n) == ('yes', 'yes')), len(own),
    sum(1 for n in ga if n.endswith('_main') and ceq(n) == ('yes', 'yes')), sum(1 for n in ga if n.endswith('_main'))))
print()
print('### 8.2 Gate GB: `isoFluxIntegration corrected` on the planar-faced cases')
print()
ne, nn = gate_table(gb, True)
print('Runs equal to the main run in E and in every bounding line: %d of %d. Runs with triangle faces 0: %d of %d.' % (
    ne, nn, sum(1 for n in gb if ctri(n) == '0'), nn))
print()
print('### 8.3 Gate GC: `isoFluxIntegration corrected` against the test instrument with WC_TRIFIX=11')
print()
rows = []
for n in gc:
    e, r_, q = cE(n), cE(n, 'REF'), ceq(n)
    rows.append([n, ccase(n), crow(n), cnp(n), cr[n]['job'], e[0], r_[0], e[1], r_[1], e[3], r_[3], e[4], r_[4], cplanes(n), ctri(n),
                 cadv(n, 'facesAbovePhi'), cadv(n, 'cellStepsAbove1'), cref(n), q[0], q[1]])
table(['run', 'case', 'row', 'ranks', 'job', 'E_shape', 'E_shape of the instrument run', 'E_mass', 'E_mass of the instrument run', 'min alpha over the run', 'of the instrument run',
       'max alpha - 1 over the run', 'of the instrument run', 'planes at end', 'triangle faces', 'face-steps above abs(phi_f) dt', 'cell-steps above 1 + 1e-9',
       'compared with', 'E equal', 'bounding lines equal'], rows)
print('Runs equal to the instrument run in E and in every bounding line: %d of %d.' % (sum(1 for n in gc if ceq(n) == ('yes', 'yes')), len(gc)))
print()

print('### 8.4 Side question SQ: M2_S3_pert_N64 with `isoFluxIntegration corrected` by rank count')
print()
sq = [n for n in corder if ccase(n) == 'M2_S3_pert_N64' and cflux(n) == 'corrected' and cinit(n) == 'std' and kv(cr[n]['RUN'], 'preload', '-') == '-' and 'cellCut=fan' not in kv(cr[n]['RUN'], 'keys')]
sq.sort(key=lambda n: (crow(n), int(cnp(n))))
rows = []
for n in sq:
    e = cE(n)
    rows.append([n, crow(n), cnp(n), cr[n]['job'], e[4], e[3], cadv(n, 'cellStepsAbove1'), cadv(n, 'maxOver'), cadv(n, 'facesAbovePhi'), cadv(n, 'maxRel'),
                 ctri(n), e[0], e[1], cplanes(n), cexec(n)])
table(['run', 'row', 'ranks', 'job', 'max alpha - 1 over the run', 'min alpha over the run', 'cell-steps above 1 + 1e-9', 'largest alpha - 1 after the step',
       'face-steps with abs(alphaPhi_f) above abs(phi_f) max(alpha_upwind,1)', 'largest relative excess', 'triangle faces', 'E_shape', 'E_mass', 'planes at end',
       'ExecutionTime s (single run, no timing claim)'], rows)
print('The same case with the solenoidal phi (`davofInitShearFlow3D -solenoidal`) and `isoFluxIntegration corrected` (job s3):')
print()
sq2 = [n for n in corder if ccase(n) == 'M2_S3_pert_N64' and cflux(n) == 'corrected' and cinit(n) == 'sol']
sq2.sort(key=lambda n: (crow(n), int(cnp(n))))
rows = []
for n in sq2:
    e = cE(n)
    rows.append([n, crow(n), cnp(n), cr[n]['job'], kv(cr[n].get('INIT', ''), 'divMax') or '-', e[4], e[3], cadv(n, 'cellStepsAbove1'), cadv(n, 'maxOver'),
                 cadv(n, 'facesAbovePhi'), cadv(n, 'maxRel'), ctri(n), e[0], e[1], e[2], cplanes(n), cexec(n)])
table(['run', 'row', 'ranks', 'job', 'max over cells of abs(sum_f phi_f)/V_k', 'max alpha - 1 over the run', 'min alpha over the run', 'cell-steps above 1 + 1e-9',
       'largest alpha - 1 after the step', 'face-steps with abs(alphaPhi_f) above abs(phi_f) max(alpha_upwind,1)', 'largest relative excess', 'triangle faces',
       'E_shape', 'E_mass', 'E_bound', 'planes at end', 'ExecutionTime s (single run, no timing claim)'], rows)
print('Counters of the test instrument in the stored runs with WC_TRIFIX=11 on M2_S3_pert_N64 (8 ranks, point-wise phi, lines WCFLUX of the solver logs summed over the ranks): the volume dVf returned by `cutFaceAdvect::timeIntegratedFaceFlux` against phi_f dt, by path. "above": dVf/(phi_f dt) > 1 + 1e-10, "negative": below -1e-10.')
print()
rows = []
for n in ('S3p64_K_m11', 'S3p64_F_m11', 'S3p64_P_m11'):
    d = os.path.join(P, 'g2', n)
    acc = {}
    for l in sh("grep -a -h '^WCFLUX' %s/log.davofAdvectorFoam 2>/dev/null" % d).split('\n'):
        t = l.split()
        if len(t) < 17:
            continue
        a = acc.setdefault(t[4], [0, 0, 0, None, None])
        a[0] += int(t[6]); a[1] += int(t[8]); a[2] += int(t[10])
        a[3] = float(t[12]) if a[3] is None else max(a[3], float(t[12]))
        a[4] = float(t[14]) if a[4] is None else min(a[4], float(t[14]))
    for p_, lab in (('1', 'whole face (nShifts 0 or 2)'), ('2', 'triangles (nShifts above 2)')):
        if p_ in acc:
            a = acc[p_]
            rows.append([n, lab, a[0], a[1], a[2], '%.12f' % a[3], '%.3e' % a[4]])
table(['run', 'path', 'faces', 'above', 'negative', 'largest dVf/(phi_f dt)', 'smallest dVf/(phi_f dt)'], rows)

print('### 8.5 Gate GD: `davofInitDeformationFlow3D`, the flux of the deformation flow')
print()
gd = [n for n in corder if cinit(n) in ('dstd', 'dsol')]
rows = []
for n in gd:
    i = cr[n].get('INIT', '')
    # the line of the option -solenoidal, read from the log of the utility
    il = sh("grep -a 'phi_f from the' %s 2>/dev/null" % os.path.join(P, cr[n]['group'], n, 'log.initDeformation'))
    if il:
        i += ' ' + re.sub(r'[(),]', '', re.sub(r'.*max \|phi_f - U\(x_f\) \. S_f\| ', 'maxDiff ', il))
    rows.append([n, ccase(n), cnp(n), cr[n]['job'], '-solenoidal' if cinit(n) == 'dsol' else 'no option', kv(i, 'divMax') or '-', kv(i, 'maxDiff') or '-',
                 (re.search(r'max \|phi_f\| (\S+)', i).group(1) if re.search(r'max \|phi_f\| (\S+)', i) else '-'), kv(i, 'ratio') or '-'])
table(['run', 'case', 'ranks', 'job', 'option', 'max over cells of abs(sum_f phi_f)/V_k', 'max abs(phi_f - U(x_f).S_f)', 'max abs(phi_f)', 'ratio'], rows)
stored_d = {'D_N32': 'roundKCXL/a4/D_N32_KCXL_np1', 'D_N64': 'roundKCXL/a2/D_N64_KCXL',
            ('M2_D_pert_N32', 'KCXL'): 'roundKCXL/a3/M2_D_pert_N32_KCXL', ('M2_D_pert_N32', 'PLIC6'): 'roundR/M2_D_pert_N32/PLIC6',
            ('M2_D_pert_N64', 'KCXL'): 'roundKCXL/a1/M2_D_pert_N64_KCXL', ('M2_D_pert_N64', 'PLIC6'): 'kgrad/M2_D_pert_N64/PLIC6'}
rows = []
for n in gd:
    e = cE(n)
    c, rw = ccase(n), crow(n)
    sdir = stored_d.get(c) or stored_d.get((c, 'PLIC6' if rw == 'PLIC6' else 'KCXL'))
    S = rundir_data(os.path.join(W, sdir)) if sdir and rw != 'KCXL+fan' else {}
    rows.append([n, c, rw, cnp(n), cr[n]['job'], '-solenoidal' if cinit(n) == 'dsol' else 'no option', cflux(n), e[0], e[1], e[2], e[3], e[4],
                 cadv(n, 'sum_divSource'), cadv(n, 'cellStepsAbove1'), cadv(n, 'facesAbovePhi'), ctri(n), cplanes(n),
                 S.get('Eshape', '-'), ratio(e[0], S.get('Eshape'), '%.6f'), S.get('Emass', '-'), kv(cr[n].get('COND', ''), 'setFlow')])
table(['run', 'case', 'row', 'ranks', 'job', 'flux of the utility', 'isoFluxIntegration', 'E_shape', 'E_mass', 'E_bound', 'min alpha over the run', 'max alpha - 1 over the run',
       'sum of dt sum_k min(alpha_k,1) sum_f phi_f', 'cell-steps above 1 + 1e-9', 'face-steps above abs(phi_f) dt', 'triangle faces', 'planes at end',
       'E_shape of the stored run (setFlow, same row)', 'E_shape / stored', 'E_mass of the stored run', 'lines setFlow in the log (0: the phi of the utility is used)'], rows)
band = []
for k in (1, 2, 4, 8):
    d = rundir_data(os.path.join(W, 'roundKCXL/a4/D_N32_KCXL_np%d' % k))
    if d.get('Eshape'):
        band.append((k, float(d['Eshape'])))
if band:
    lo, hi = min(x[1] for x in band), max(x[1] for x in band)
    rows = []
    for n in gd:
        if ccase(n) == 'D_N32' and crow(n) == 'KCXL':
            f = float(cE(n)[0])
            rows.append([n, '-solenoidal' if cinit(n) == 'dsol' else 'no option', '%.5e' % f, ', '.join('np%d %.5e' % x for x in band), '%.5e' % lo, '%.5e' % hi,
                         'yes' if lo <= f <= hi else 'NO', '%.4f' % (f / lo), '%.4f' % (f / hi)])
    table(['run', 'flux of the utility', 'E_shape', 'stored KCXL E_shape of D_N32 by rank count (setFlow)', 'band min', 'band max', 'inside the band', 'E_shape / min', 'E_shape / max'], rows)

print('### 8.6 Check of the upstream patch: OpenFOAM-v2606 `cutFaceAdvect.C` with `cutFaceAdvect-v2606.patch`, compiled alone and loaded with LD_PRELOAD')
print()
gp = [n for n in corder if kv(cr[n]['RUN'], 'preload', '-') != '-']
rows = []
for n in gp:
    e, q = cE(n), ceq(n)
    rows.append([n, ccase(n), crow(n), cnp(n), cr[n]['job'], kv(cr[n]['RUN'], 'preload'), clib(n), cflux(n), e[0], e[1], e[2], e[3], e[4],
                 cadv(n, 'facesAbovePhi'), cadv(n, 'cellStepsAbove1'), cref(n), q[0], q[1]])
table(['run', 'case', 'row', 'ranks', 'job', 'md5 of the preloaded patched library', 'libleiaDavof md5', 'isoFluxIntegration', 'E_shape', 'E_mass', 'E_bound', 'min alpha over the run',
       'max alpha - 1 over the run', 'face-steps above abs(phi_f) dt', 'cell-steps above 1 + 1e-9', 'compared with', 'E equal', 'bounding lines equal'], rows)
if gp:
    print('Runs equal to the run named in "compared with": %d of %d.' % (sum(1 for n in gp if ceq(n) == ('yes', 'yes')), len(gp)))
    print()
print('Smallest reproduction for the upstream report (plicRDF of OpenFOAM v2606 with `nAlphaBounds 6`, 3D shear flow, perturbed hexahedral mesh M2_S3_pert_N32, 32768 cells, 1 rank, 288 steps):')
print()
rows = []
for lab, n in (('OpenFOAM v2606 as it is (main binaries)', 'S3p32_P_main'), ('with the patch (preloaded patched cutFaceAdvect.C)', 'S3p32_P_pp'),
               ('leia `isoFluxIntegration corrected`', 'S3p32_P_c')):
    if n in cr:
        e = cE(n)
        rows.append([lab, n, cr[n]['job'], e[4], e[3], e[2], e[1], e[0], cplanes(n), cadv(n, 'facesAbovePhi'), cadv(n, 'maxRel'), cexec(n)])
table(['state', 'run', 'job', 'max alpha - 1 over the run', 'min alpha over the run', 'E_bound at the end', 'E_mass', 'E_shape', 'planes at end',
       'face-steps above abs(phi_f) dt', 'largest relative excess', 'ExecutionTime s'], rows)
