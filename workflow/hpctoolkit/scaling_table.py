#!/usr/bin/env python3
"""Time of the parts of the solver, one line for each profiled run (STATUS.md 11.49 item 154).

    scaling_table.py <case dir with hpctoolkit-database and log.<solver>> ...

Every sample belongs to the innermost function of its call path that a pattern of PARTS names, and to "waiting" if it lies
inside the MPI library. Time in s, summed over the ranks, whole run. Clock: time of the steps 6 to the last, from the log."""
import glob, os, re, sys
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hpcdb_report as H
PARTS = [("lines", r"gradientLine\w*::(trace|follow|march|advance|walk)"), ("search other", r"gradientLine\w*Locator|movedPoint\w*"),
         ("interface fit", r"tangentialInterfaceFit"), ("curvature, geometry fit", r"[cC]urvature|cubicLatticeHessian|GeometryFit"),
         ("transport of psi", r"slAdvection|pointValueScheme|FootIntegrator|cubicLattice|slReconstruction|slScheme"),
         ("volume fractions", r"detrixheAslam|phaseIndicator|donorPlane|massFlux|rhoLENT"),
         ("mesh adaptation", r"dynamicFvMesh|RefineBalance|refinementHistory|hexRef|fvMeshDistribute|polyTopoChange|mapFields|updateMesh|multiDirRefinement|[mM]eshTransfer|fvMeshSubset"),
         ("linear solvers", r"GAMGSolver|PCG|PBiCG|smoothSolver|lduMatrix|fvMatrix<.*>::solve|DICPrecond"),
         ("output", r"::write\w*\(|regIOobject::write|functionObject")]
RX = [(n, re.compile(p)) for n, p in PARTS]
names = [n for n, _ in PARTS] + ["other"]
def read(d):
    m = H.Meta(os.path.join(d, "hpctoolkit-database/meta.db")); prof = H.read_profiles(os.path.join(d, "hpctoolkit-database/profile.db"), m)
    mn = next(k for k, _ in m.metrics if k.startswith("REALTIME")); mid = m.metrics[(mn, "function")] if (mn, "function") in m.metrics else None
    ex = m.metrics[(mn, "execution")]; part, mpi = {}, {}
    def cls(c):
        todo = []
        while c and c in m.parent and c not in part:
            todo.append(c); c = m.parent[c]
        for x in reversed(todo):
            p = m.parent[x]; part[x] = part.get(p, "other"); mpi[x] = mpi.get(p, False)
            if m.kind[x] == "function":
                mpi[x] = mpi[x] or H.is_mpi(m.module[x])
                for n, r in RX:
                    if r.search(m.name[x]): part[x] = n; break
    work, wait, tot = defaultdict(float), defaultdict(float), []
    kids = defaultdict(list)
    for c, p in m.parent.items(): kids[p].append(c)
    for ident, vals, idx in prof:
        if ident.get('THREAD', (0, 0))[0]: continue               # helper threads of the MPI library
        v = {c: a for c, a in H.per_ctx(vals, idx, ex).items() if c in m.parent}; t = 0
        for c, a in v.items():                       # own time: inclusive time minus the inclusive time of the children
            s = a - sum(v.get(k, 0) for k in kids[c])
            if s > 1e-9: cls(c); (wait if mpi[c] else work)[part[c]] += s; t += s
        tot.append(t)
    log = glob.glob(os.path.join(d, "log.leia*Foam"))[0]
    e = [float(x) for x in re.findall(r"^ExecutionTime = ([\d.]+) s", open(log, errors="replace").read(), re.M)]
    return dict(work=work, wait=wait, ranks=len(tot), total=sum(tot), clock=e[-1] - e[4], steps=len(e) - 5)
if __name__ == "__main__":
    for d in sys.argv[1:]:
        r = read(d); print(f"{os.path.basename(os.path.dirname(d.rstrip('/')))}: ranks {r['ranks']}, clock {r['clock']:.2f} s for {r['steps']} steps, sum over ranks {r['total']:.1f} s, waiting {sum(r['wait'].values()):.1f} s")
        for n in names: print(f"   {n:26s} work {r['work'][n]:8.2f}  waiting {r['wait'][n]:7.2f}")
