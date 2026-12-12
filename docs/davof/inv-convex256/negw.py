#!/usr/bin/env python3
"""NEGW line statistics of inv-convex256. Usage: negw.py log [x0 x1 z0 z1 t0 t1] [--list]"""
import sys, statistics as st
log = sys.argv[1]
box = [float(x) for x in sys.argv[2:8]] if len(sys.argv) >= 8 else None
lst = '--list' in sys.argv
rows = []
for line in open(log, errors='replace'):
    i = line.find('NEGW ')
    if i < 0:
        continue
    f = line[i + 5:].split()
    try:
        r = dict(ti=int(f[0]), t=float(f[1]), x=float(f[2]), z=float(f[4]), a=float(f[5]), nm=int(f[6]), nopp=int(f[7]),
                 lop=float(f[8]), wmin=float(f[9]), aLC=float(f[10]), aLM=float(f[11]), aCM=float(f[12]), aLL=float(f[13]),
                 mk=float(f[14]), clip=int(f[15]), th=float(f[16]))
    except (IndexError, ValueError):
        continue
    if box and not (box[0] <= r['x'] < box[1] and box[2] <= r['z'] < box[3] and box[4] <= r['t'] < box[5]):
        continue
    rows.append(r)
n = len(rows)
print('%s box %s: lines %d' % (log, box, n))
if n == 0:
    sys.exit()
def q(k):
    v = sorted(r[k] for r in rows)
    return 'median %.3g p90 %.3g max %.3g' % (v[len(v) // 2], v[int(0.9 * (len(v) - 1))], v[-1])
print('  with an opposed member: %.1f %%' % (100.0 * sum(1 for r in rows if r['nopp'] > 0) / n))
print('  alpha in (0.02, 0.98): %.1f %%' % (100.0 * sum(1 for r in rows if 0.02 < r['a'] < 0.98) / n))
for k, d in [('nm', 'members'), ('lop', '|qbar|/sigma'), ('wmin', 'min weight * W'), ('aLC', 'angle linear-clipped deg'),
             ('aLM', 'angle linear-ring mean deg'), ('aCM', 'angle clipped-ring mean deg'), ('aLL', 'angle linear-limited deg'), ('mk', '|m_k|/V^(2/3)')]:
    print('  %-28s %s' % (d, q(k)))
big = [r for r in rows if r['aLC'] > 10]
print('  lines with angle linear-clipped > 10 deg: %d (%.1f %%), of them with an opposed member %d' % (len(big), 100.0 * len(big) / n, sum(1 for r in big if r['nopp'] > 0)))
if lst:
    for r in rows:
        print('  ti %5d t %.4f x %.4f z %.4f a %.3f nm %2d nopp %d lop %.2f wmin %.3f LC %.1f LM %.1f CM %.1f LL %.1f mk %.3f clip %d th %.3f' % (
            r['ti'], r['t'], r['x'], r['z'], r['a'], r['nm'], r['nopp'], r['lop'], r['wmin'], r['aLC'], r['aLM'], r['aCM'], r['aLL'], r['mk'], r['clip'], r['th']))
