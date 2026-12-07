#!/usr/bin/env python3
"""inv-balance: interface cells per rank (pure Python, no numpy on the compute nodes).

Interface cell = surfCellTol < alpha < 1 - surfCellTol with surfCellTol 1e-8 (the alphaOnly
selection of the current row and plicRDF's surface-cell test).

  rb_count.py proc CASE ROWTAG OUT.tsv [GLOBDIR]
      per processor and written time of a decomposed case: number of interface cells;
      with GLOBDIR also writes GLOBDIR/<ROWTAG>_<time>.idx (global cell ids of the interface cells,
      via cellProcAddressing).
  rb_count.py cand CELLDECOMP NDOM IDXGLOB CANDTAG OUT.tsv
      per domain of a cellDecomposition labelList (decomposePar -cellDist) and per .idx file.
  rb_count.py weight CASE0 IDXFILE W OUTFIELD
      writes a volScalarField (1 everywhere, W in the cells of IDXFILE) for decomposePar's weightField.
Output rows: tag  time  rank  ninterface
"""
import os, sys, glob, re

TOL = 1e-8


def read_list(path):
    """First ascii list 'N\\n(\\n...\\n)' after the header (labelList or internalField)."""
    with open(path) as f:
        txt = f.read()
    m = re.search(r'internalField\s+uniform\s+([^;]+);', txt)
    if m:
        return None, float(m.group(1))
    m = re.search(r'\n(\d+)\s*\n\(\n', txt)
    if not m:
        raise RuntimeError('no list in ' + path)
    n = int(m.group(1))
    body = txt[m.end():]
    vals = body.split('\n', n)[:n]
    return vals, None


def times_of(d):
    out = []
    for e in os.listdir(d):
        try:
            float(e)
            out.append(e)
        except ValueError:
            pass
    return sorted(out, key=float)


def mode_proc(case, tag, out, globdir=None):
    procs = sorted(glob.glob(os.path.join(case, 'processor*')), key=lambda p: int(p.rsplit('processor', 1)[1]))
    times = times_of(procs[0])
    addr = {}
    rows = []
    glob_idx = {t: [] for t in times}
    for p in procs:
        r = int(p.rsplit('processor', 1)[1])
        if globdir:
            a, _ = read_list(os.path.join(p, 'constant/polyMesh/cellProcAddressing'))
            addr = a
        for t in times:
            f = os.path.join(p, t, 'alpha.water')
            if not os.path.exists(f):
                continue
            vals, uni = read_list(f)
            if vals is None:
                n = 1 if TOL < uni < 1 - TOL else 0
                rows.append((tag, t, r, 0 if n == 0 else -1))
                continue
            idx = [i for i, v in enumerate(vals) if TOL < float(v) < 1 - TOL]
            rows.append((tag, t, r, len(idx)))
            if globdir:
                glob_idx[t].extend(addr[i] for i in idx)
    with open(out, 'a') as f:
        for row in rows:
            f.write('%s\t%s\t%d\t%d\n' % row)
    if globdir:
        os.makedirs(globdir, exist_ok=True)
        for t, ids in glob_idx.items():
            with open(os.path.join(globdir, '%s_%s.idx' % (tag, t)), 'w') as f:
                f.write('\n'.join(str(i) for i in ids) + '\n')


def mode_cand(cd, ndom, idxglob, tag, out):
    dist, _ = read_list(cd)
    dist = [int(v) for v in dist]
    with open(out, 'a') as f:
        for fi in sorted(glob.glob(idxglob)):
            t = os.path.basename(fi)[:-4].rsplit('_', 1)[1]
            row = os.path.basename(fi)[:-4].rsplit('_', 1)[0]
            cnt = [0] * ndom
            for line in open(fi):
                line = line.strip()
                if line:
                    cnt[dist[int(line)]] += 1
            for r, c in enumerate(cnt):
                f.write('%s:%s\t%s\t%d\t%d\n' % (tag, row, t, r, c))


def mode_weight(case0, idxfile, w, outfield):
    owner, _ = read_list(os.path.join(case0, 'constant/polyMesh/owner'))
    # number of cells from the owner file header note
    with open(os.path.join(case0, 'constant/polyMesh/owner')) as fh:
        head = fh.read(2000)
    m = re.search(r'nCells:\s*(\d+)', head)
    ncell = int(m.group(1))
    vals = ['1'] * ncell
    for line in open(idxfile):
        line = line.strip()
        if line:
            vals[int(line)] = str(w)
    with open(outfield, 'w') as f:
        f.write('FoamFile\n{\n    version 2.0;\n    format ascii;\n    class volScalarField;\n    object %s;\n}\n'
                % os.path.basename(outfield))
        f.write('dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar>\n%d\n(\n' % ncell)
        f.write('\n'.join(vals))
        f.write('\n)\n;\nboundaryField\n{\n    ".*"\n    {\n        type calculated;\n        value uniform 1;\n    }\n}\n')


if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'proc':
        mode_proc(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5] if len(sys.argv) > 5 else None)
    elif m == 'cand':
        mode_cand(sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5], sys.argv[6])
    elif m == 'weight':
        mode_weight(sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5])
