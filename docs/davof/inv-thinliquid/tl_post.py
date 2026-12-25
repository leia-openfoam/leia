#!/usr/bin/python3
# inv-thinliquid: fields of one row on the indexing of the stored mesh (145 152 cells).
# A run on the mesh with RES times the cells per direction is restricted by volume averaging
# over the RES^3 children of every stored cell (blockMesh numbers the cells block after block,
# x fastest, then y, then z, so the parent of a child follows from its index; the script checks
# it with the cell centres: the volume-weighted mean centre of the children is stored as Cpar).
# Usage: tl_post.py CASE RES OUT.npz
import sys, re, os
try:
    import numpy as np
except ImportError:
    # the compute nodes' /usr/bin/python3 has no numpy: run again with an environment that has it
    alt = os.path.expanduser('~/miniconda3/envs/lband-snakemake/bin/python')
    os.execv(alt, [alt] + sys.argv)

case, res, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
BLK = [(46, 16, 16), (38, 16, 16), (46, 84, 16), (8, 84, 16), (38, 84, 16)]
NC = sum(a*b*c for a, b, c in BLK)


def read_field(path, ncomp, n_expected):
    b = open(path, 'rb').read()
    binary = re.search(rb'format\s+binary', b[:b.index(b'}')]) is not None
    i = b.find(b'internalField')
    if i < 0:
        i = b.index(b'\nvalue') + 1
    j = b.index(b'\n', i)
    line = b[i:j]
    if b'nonuniform' not in line:
        v = np.array(re.sub(rb'[();]', b' ', line.split(b'uniform')[1]).split(), dtype=float)
        return np.tile(v, (n_expected, 1)) if ncomp > 1 else np.full(n_expected, v[0])
    m = re.compile(rb'(\d+)\s*\(').search(b, i)
    n = int(m.group(1)); s = m.end()
    assert n == n_expected, (path, n, n_expected)
    if binary:
        a = np.frombuffer(b, dtype='<f8', count=n*ncomp, offset=s)
    else:
        e = b.index(b'\n)', s)
        a = np.array(re.sub(rb'[()]', b' ', b[s:e]).split(), dtype=float)
        assert a.size == n*ncomp, (path, a.size)
    return a.reshape(n, ncomp).copy() if ncomp > 1 else a.copy()


def read_labels(path):
    b = open(path, 'rb').read()
    b = b[b.index(b'}') + 1:]
    m = re.search(rb'\n(\d+)\s*\n?\(', b)
    n = int(m.group(1)); s = m.end(); e = b.index(b')', s)
    a = np.array(b[s:e].split(), dtype=np.int64)
    assert a.size == n, (path, a.size, n)
    return a


def parent_map(r):
    par = []; offc = 0
    for (nx, ny, nz) in BLK:
        l = np.arange(nx*ny*nz*r**3)
        fx, fy = nx*r, ny*r
        i = l % fx; j = (l // fx) % fy; k = l // (fx*fy)
        par.append(offc + (i // r) + nx*((j // r) + ny*(k // r)))
        offc += nx*ny*nz
    return np.concatenate(par)


nf = NC*res**3
par = parent_map(res)
C = read_field(f'{case}/geom/C', 3, nf)
# cell volumes: uniform in every block (simpleGrading 1), from the blockMeshDict's vertices
XB = [(0, 2), (2.16438, 4), (0, 2), (2, 2.16438), (2.16438, 4)]
YB = [(0, 0.32876), (0, 0.32876), (0.32876, 4), (0.32876, 4), (0.32876, 4)]
Va = np.concatenate([np.full(nx*ny*nz*res**3,
                             0.146**3*(x1 - x0)*(y1 - y0)*0.7/(nx*ny*nz*res**3))
                     for (nx, ny, nz), (x0, x1), (y0, y1) in zip(BLK, XB, YB)])
if os.path.exists(f'{case}/geom/V'):
    V = read_field(f'{case}/geom/V', 1, nf)
    print('volumes: max relative difference of the file V to the block formula', float(np.abs(V/Va - 1).max()))
else:
    V = Va
    print('volumes from the block formula (no file V)')
Vp = np.bincount(par, weights=V, minlength=NC)
Cp = np.stack([np.bincount(par, weights=V*C[:, d], minlength=NC)/Vp for d in range(3)], axis=1)
o = {'res': res, 'Vp': Vp, 'Cpar': Cp}
if res == 1:
    o['own'] = read_labels(f'{case}/constant/polyMesh/owner')
    o['nei'] = read_labels(f'{case}/constant/polyMesh/neighbour')
    bt = open(f'{case}/constant/polyMesh/boundary').read()
    bt = bt[bt.index('(', bt.index('}')):]
    for name, body in re.findall(r'(\w+)\s*\{([^{}]*)\}', bt):
        nF = int(re.search(r'nFaces\s+(\d+);', body).group(1))
        sF = int(re.search(r'startFace\s+(\d+);', body).group(1))
        o['patch_' + name] = np.array([sF, nF])
times = []
for t in ('0', '0.1', '0.2', '0.24', '0.28', '0.3'):
    fa = f'{case}/{t}/alpha.water'
    if not os.path.exists(fa):
        continue
    a = read_field(fa, 1, nf)
    fu = f'{case}/{t}/U'
    U = read_field(fu, 3, nf) if os.path.exists(fu) else np.zeros((nf, 3))
    ke = 0.5*(U*U).sum(axis=1)*V
    ac = np.clip(a, 0.0, 1.0)
    o['a_' + t] = np.bincount(par, weights=a*V, minlength=NC)/Vp
    o['ke_' + t] = np.bincount(par, weights=ke, minlength=NC)
    o['keg_' + t] = np.bincount(par, weights=(1 - ac)*ke, minlength=NC)
    o['keg0_' + t] = np.bincount(par, weights=np.where(a <= 1e-6, ke, 0.0), minlength=NC)
    o['U_' + t] = np.stack([np.bincount(par, weights=V*U[:, d], minlength=NC)/Vp for d in range(3)], axis=1)
    amin = np.full(NC, np.inf); np.minimum.at(amin, par, a)
    amax = np.full(NC, -np.inf); np.maximum.at(amax, par, a)
    o['amin_' + t] = amin; o['amax_' + t] = amax
    # native totals of the run's own mesh
    o['nat_' + t] = np.array([(a*V).sum(), ((1 - ac)*ke).sum(), ke[a <= 1e-6].sum(),
                              np.count_nonzero((a >= 0.01) & (a <= 0.99)), a.min(), a.max() - 1])
    times.append(t)
o['times'] = np.array(times)
np.savez_compressed(out, **o)
print('tl_post', case, 'res', res, 'times', times, 'vAll', [float(o['nat_' + t][0]) for t in times],
      'Vsum', float(Vp.sum()))
