#!/usr/bin/env python3
"""Tables of round F (docs/davof/REPORT-fan.md): cellCut fan on the matrix, perturbed cases in the new setup,
twelve bounding passes, timing. Reads the run directories of roundF, the job outputs roundF/logs/rf_*.out, the stored
runs (roundKCXL, roundKC, roundP5, ...) and queue.txt. No verdicts, no number typed by hand, a missing run is '-'.
usage: rf_tab.py OUT.md   (text files only, seconds of run time, login node)"""
import glob, os, re, sys, datetime, statistics, subprocess

W = "/work/scratch/tm83tomy/davof/agents/iterlin"
P = W + "/roundF"
OUT = sys.argv[1]
today = datetime.date.today().isoformat()


def f(x, p=6):
    return ("%." + str(p) + "g") % x if x is not None else "-"


def ratio(a, b, p=4):
    return f(a / b, p) if a is not None and b else "-"


def sh(cmd):
    try:
        return subprocess.run(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True).stdout.strip()
    except Exception:
        return "-"


def table(head, rows):
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for r in rows:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    out.append("")
    return out


def last(path):
    try:
        return open(path).read().strip().split("\n")[-1]
    except Exception:
        return None


def positioning(s):
    """the rule of the EXITS line of rf.sbatch, applied to the text of a log"""
    N = 0; C = 0.0; M = 0; R = 0.0; Q = 0.0; Fl = 0; X = 0; L = 0
    for line in s.split("\n"):
        if "positioning ccs:" not in line:
            continue
        t = re.sub(r".*positioning ccs: ", "", line, count=1)
        n = float(re.sub(r" positionings.*", "", t, count=1) or 0)
        c = re.sub(r" .*", "", re.sub(r".*cuts per cell ", "", t, count=1), count=1)
        m = re.sub(r",.*", "", re.sub(r".*\(max ", "", t, count=1), count=1)
        r = re.sub(r" .*", "", re.sub(r".*residual max ", "", t, count=1), count=1)
        q = re.sub(r",.*", "", re.sub(r".* mean ", "", t, count=1), count=1)
        fl = re.sub(r",.*", "", re.sub(r".*floor exits ", "", t, count=1), count=1)
        x = re.sub(r",.*", "", re.sub(r".*maxIter exits ", "", t, count=1), count=1)
        try:
            N += n; C += float(c) * n; M = max(M, float(m)); R = max(R, float(r)); Q += float(q) * n
            Fl += float(fl); X += float(x); L += 1
        except ValueError:
            pass
    if not L or not N:
        return None
    return {"lines": L, "N": int(N), "cuts": C / N, "maxCuts": M, "floor": int(Fl), "maxIter": int(X), "share": X / N, "resMax": R, "resMean": Q / N}


def pos_cells(d):
    p = positioning(rdlog(d))
    if not p:
        return ["-"] * 5
    return ["%.4f" % p["cuts"], p["maxIter"], "%.5f" % p["share"], "%.3e" % p["resMax"], p["N"]]


def rdlog(d, logname="log.davofAdvectorFoam"):
    try:
        return open(d + "/" + logname, errors="replace").read()
    except Exception:
        return ""


def read_run(d):
    if not d:
        return None
    R = {"dir": d}
    fs = glob.glob(d + "/postProcessing/volumeFractionError/*/volumeFractionError.dat")
    R["E"] = R["Em"] = R["Eb"] = None
    R["Es"] = ("-", "-", "-")
    if fs:
        l = last(sorted(fs)[0]).split()
        R["E"] = float(l[1]); R["Em"] = float(l[2]); R["Eb"] = float(l[3])
        R["Es"] = (l[1], l[2], l[3])
    s = rdlog(d)
    if not fs and not s:
        return None
    ex = re.findall(r"^ExecutionTime = (\S+) s", s, re.M)
    R["exec"] = float(ex[-1]) if ex else None
    R["steps"] = len(re.findall(r"^Time = ", s, re.M))
    b = re.findall(r"After conservative bounding: min\(alpha\) = (\S+), max\(alpha\) = 1 \+ (\S+)", s)
    R["amin"] = min(float(x[0]) for x in b) if b else None
    R["amax1"] = max(float(x[1]) for x in b) if b else None
    R["planes"] = R["planes0"] = None
    R["nd"] = {}
    es = sorted(glob.glob(d + "/postProcessing/reconstructionError/*/error.dat"))
    if es:
        hdr, first, data = None, None, None
        for line in open(es[0]):
            if line.startswith("# Time"):
                hdr = line.split()
            elif not line.startswith("#") and line.strip():
                if first is None:
                    first = line.split()
                data = line.split()
        if hdr and data:
            if "nInterface" in hdr:
                R["planes"] = int(float(data[hdr.index("nInterface") - 1]))
                R["planes0"] = int(float(first[hdr.index("nInterface") - 1]))
            for k in ("LNormalDiff1", "LNormalDiff2", "LNormalDiffInf"):
                if k in hdr:
                    R["nd"][k] = data[hdr.index(k) - 1]
    return R


def num(x, p=8):
    return f(x, p)


# ------------------------------------------------------------------ queue, jobs, job outputs
QUEUE = {}   # job -> (ntasks, [spec dicts])
SPEC = {}    # run name -> spec dict (first definition)
for line in open(P + "/queue.txt"):
    t = line.rstrip("\n").split("|")
    if len(t) < 3:
        continue
    lst = []
    for sp in t[2].split():
        n, src, np_, keys, init, ref = sp.split(":")
        d = {"name": n, "src": src, "np": int(np_), "keys": keys, "init": init, "ref": ref, "job": t[0]}
        lst.append(d)
        SPEC.setdefault(n, d)
    QUEUE[t[0]] = (int(t[1]), lst)

JOBS = []  # (id, label, group) from .my_jobs
for line in open(W + "/.my_jobs"):
    t = line.split()
    if len(t) >= 3 and t[2] == "roundF" and t[1].startswith("rf_"):
        JOBS.append((t[0], t[1][3:]))

REC = {}      # run name -> list of records, ascending job id
JOBINFO = {}  # job id -> dict
for jid, label in JOBS:
    fn = glob.glob("%s/logs/rf_%s.%s.out" % (P, label, jid))
    info = {"id": jid, "label": label, "out": fn[0] if fn else None, "first": "-", "md5": None, "lines": []}
    JOBINFO[jid] = info
    if not fn:
        continue
    lines = open(fn[0], errors="replace").read().split("\n")
    info["lines"] = lines
    m = re.search(r"^job (\d+) GROUP (\S+) node (\S+) (.*?) cpu (.*?) load (\S+ \S+ \S+) ntasks (\d+)", "\n".join(lines[:3]), re.M)
    info["first"] = lines[0] if lines else "-"
    if m:
        info["group"], info["node"], info["date"], info["cpu"], info["load"] = m.group(2), m.group(3), m.group(4), m.group(5), m.group(6)
    for l in lines:
        if l.startswith("md5 lib"):
            info["md5"] = l
            break
    runload = {}
    for l in lines:
        mm = re.match(r"^RUN (\S+) .* load (\S+);", l)
        if mm:
            runload[mm.group(1)] = mm.group(2)
    grp = info.get("group", label)
    cur = {}
    for l in lines:
        t = l.split()
        if len(t) < 2:
            continue
        if t[0] in ("RUN", "DIFFCHECK", "RESULT", "REF", "COND", "EXITS", "ADVSUM", "INIT") or (t[0] == "SKIP"):
            nm = t[1].rstrip(":")
            r = cur.get(nm)
            if r is None:
                r = {"name": nm, "job": label, "id": jid, "group": grp, "dir": "%s/%s/%s" % (P, grp, nm), "load": runload.get(nm)}
                cur[nm] = r
            r.setdefault(t[0], []).append(l)
    for nm, r in cur.items():
        REC.setdefault(nm, []).append(r)
    info["recs"] = cur


def resfield(r, key, cast=str):
    """field of the RESULT line"""
    if not r or "RESULT" not in r:
        return None
    m = re.search(key, r["RESULT"][-1])
    return cast(m.group(1)) if m else None


def rc_of(r):
    v = resfield(r, r"rc=(\d+)", int)
    return v


def run(name):
    """primary record of a run: the last one with RESULT and rc 0, else the last with RESULT, else None"""
    rs = [r for r in REC.get(name, []) if "RESULT" in r]
    ok = [r for r in rs if rc_of(r) == 0]
    if ok:
        return ok[-1]
    return rs[-1] if rs else None


def Erun(name):
    r = run(name)
    if not r:
        return None
    d = read_run(r["dir"])
    if d is not None:
        d["rec"] = r
    return d


def refline(r):
    """parse the REF line: (E strings of the reference, equal_E, equal_bounding, ref dir)"""
    if not r or "REF" not in r:
        return None
    l = r["REF"][-1]
    m = re.search(r"REF \S+ dir (\S+) E: (\S+) (\S+) (\S+) (\S+) \|.*equal_E: (\S+) equal_bounding: (\S+)", l)
    if not m:
        return ("MISSING" if "MISSING" in l else l, None, None, None)
    return (m.group(1), m.group(3, 4, 5), m.group(6), m.group(7))


def resE(r):
    m = re.search(r"E: (\S+) (\S+) (\S+) (\S+) \|", r["RESULT"][-1]) if r and "RESULT" in r else None
    return m.group(2, 3, 4) if m else ("-", "-", "-")


def adv(r, key, cast=float):
    if not r or "ADVSUM" not in r:
        return None
    m = re.search(key + r" (\S+)", r["ADVSUM"][-1])
    return cast(m.group(1)) if m else None


def tri(r):
    if not r or "COND" not in r:
        return None
    m = re.search(r"triangleFaces (\S*)", r["COND"][-1])
    return m.group(1) if m and m.group(1) else "-"


md = []
commit = sh("git -C %s/leia rev-parse HEAD" % W)
branch = sh("git -C %s/leia rev-parse --abbrev-ref HEAD" % W)
md1 = next((i["md5"] for i in JOBINFO.values() if i["md5"] and i["label"] != "build"), "-")
md.append("# Round F (cellCut fan on the matrix, perturbed cases in the new setup, twelve passes, timing): tables\n")
md.append("Generated by rf_tab.py from the run directories in %s and the job outputs in %s/logs. No verdicts. A missing run is `-`.\n" % (P, P))
md.append("Date: %s. Branch %s, commit %s (at table generation). Binary line of the jobs: `%s`.\n" % (today, branch, commit, md1))

# ------------------------------------------------------------------ 1. jobs
md.append("## 1. Jobs\n")
sac = {}
ids = ",".join(j[0] for j in JOBS)
for l in sh("sacct -n -P -X -j %s -o JobID,State,Elapsed,NodeList" % ids).split("\n"):
    t = l.split("|")
    if len(t) >= 4:
        sac[t[0]] = t
rows = []
for jid, label in JOBS:
    i = JOBINFO[jid]
    s = sac.get(jid, [jid, "-", "-", "-"])
    rows.append([label, jid, s[1], s[2], s[3], i.get("cpu", "-"), i.get("load", "-"), i.get("date", "-")])
md += table(["job", "id", "state", "elapsed", "node", "cpu model", "load at job start (1, 5, 15 min)", "start"], rows)

# ------------------------------------------------------------------ 2. checks
md.append("## 2. Checks\n")
nok = nfail = nskip = nfailw = 0
bad_rc = []
for i in JOBINFO.values():
    for l in i["lines"]:
        if l.startswith("DIFFCHECK"):
            if " OK " in l:
                nok += 1
            else:
                nfail += 1
        if l.startswith("SKIP"):
            nskip += 1
        if "FAIL" in l and not l.startswith("DIFFCHECK"):
            nfailw += 1
        mm = re.match(r"^RESULT (\S+) rc=(\d+)", l)
        if mm and mm.group(2) != "0":
            bad_rc.append("%s (job %s, id %s) rc=%s" % (mm.group(1), i["label"], i["id"], mm.group(2)))
md.append("DIFFCHECK OK: %d. DIFFCHECK FAIL: %d. SKIP lines: %d. Other lines with FAIL: %d. Runs with rc not 0: %s.\n" % (nok, nfail, nskip, nfailw, "; ".join(bad_rc) if bad_rc else "0"))
rows = []
for jid, label in JOBS:
    if label not in QUEUE and not re.match(r"^[A-Z]\d+[a-z]*$", label):
        continue
    i = JOBINFO[jid]
    base = re.sub(r"[a-z]+$", "", label)
    nexp = len(QUEUE[base][1]) if base in QUEUE else None
    nres = sum(1 for l in i["lines"] if l.startswith("RESULT"))
    done = any(l.startswith("RF-DONE") for l in i["lines"])
    nrc = sum(1 for l in i["lines"] if re.match(r"^RESULT \S+ rc=0 ", l))
    nrun = sum(1 for l in i["lines"] if l.startswith("RUN "))
    rows.append([label, jid, nexp if (nexp is not None and label in QUEUE) else "-", nrun, nres, nrc, "yes" if done else "no", sum(1 for l in i["lines"] if l.startswith("SKIP")), sum(1 for l in i["lines"] if "FAIL" in l)])
md.append("Jobs with a letter after the number repeat runs of the job without it (B6b, B6c: the runs B6 did not reach before its time limit. T1b to T4b: the one repeat of the timing jobs). A job without RUN lines never started (cancelled while pending).\n")
md += table(["job", "id", "runs in queue.txt", "RUN lines", "RESULT lines", "of them rc=0", "RF-DONE", "SKIP", "lines with FAIL"], rows)

REFC = ["run", "reference", "E_shape run", "E_shape ref", "E_mass run", "E_mass ref", "E_bound run", "E_bound ref", "equal_E", "equal_bounding"]


def gate_rows(names):
    rows = []
    for n in names:
        r = run(n)
        if not r:
            rows.append([n] + ["-"] * 9); continue
        rf = refline(r)
        if not rf:
            rows.append([n, "-"] + ["-"] * 8); continue
        es = resE(r)
        if rf[1] is None:
            rows.append([n, rf[0]] + ["-"] * 8); continue
        # reference E_shape, E_mass, E_bound: REF line carries t E_shape E_mass E_bound
        m = re.search(r"E: (\S+) (\S+) (\S+) (\S+) \|", r["REF"][-1])
        rs = m.group(2, 3, 4)
        diff = rf[2] != "yes"
        rows.append([n, rf[0], es[0], rs[0] if diff or True else "-", es[1], rs[1], es[2], rs[2], rf[2], rf[3]])
    return rows


md.append("### Gate G0 (Stage 0, keys off, 12 runs of s0a, s0b)\n")
g0 = [s["name"] for j in ("s0a", "s0b") for s in QUEUE[j][1]]
md += table(REFC, gate_rows(g0))
md.append("### Gate G1 (Part A runs with a REF line, equal to the investigation's runs)\n")
g1 = [s["name"] for j in ("A1", "A2", "A3", "A4") for s in QUEUE[j][1] if s["ref"] != "-"]
md += table(REFC, gate_rows(g1))
md.append("### Gate G2 (Part B runs with a REF line, equal to the code task's runs)\n")
g2 = [s["name"] for j in ("B1", "B2", "B3", "B4", "B5", "B6", "B7", "B8") for s in QUEUE[j][1] if s["ref"] != "-"]
md += table(REFC, gate_rows(g2))
md.append("### Gate G3 (timing runs without print key against the Part B runs on 8 ranks with advectDiag)\n")
rows = []
for case in ("M2_S3_pert_N64", "M2_D_pert_N64"):
    for row in ("Kc", "Fc", "Pc"):
        b = run("%s_%s_np8" % (case, row))
        for a in [r for r in REC.get("%s_%s_r1" % (case, row), []) if "RESULT" in r] or [None]:
            ea, eb = resE(a), resE(b)
            ma = resfield(a, r"bounding_md5 (\S+)"); mb = resfield(b, r"bounding_md5 (\S+)")
            eq = "-" if not (a and b) else ("yes" if ea == eb and ma == mb else "NO")
            rows.append(["%s_%s" % (case, row), "%s_r1 (job %s)" % (row, a["job"] if a else "-"), "%s_np8 (job %s)" % (row, b["job"] if b else "-"), "%s %s %s" % ea if a else "-", "%s %s %s" % eb if b else "-", ma or "-", mb or "-", eq])
md += table(["case and row", "timing run", "Part B run", "E_shape E_mass E_bound timing", "E_shape E_mass E_bound Part B", "bounding md5 timing", "bounding md5 Part B", "equal (3 strings and md5)"], rows)

# ------------------------------------------------------------------ Part A
md.append("## 3. Part A: cellCut fan on the lower rungs, stored setup\n")
md.append("KCXL and plicRDF are stored runs (roundKCXL, roundKC, roundP5), F is a run of this round (the KCXL source with `cellCut fan`, same rank count). Mesh type: `pert` in the name perturbed hexahedral, `poly` polyhedral, else hexahedral. min alpha and max alpha - 1: extremes over all log lines `After conservative bounding`. Planes: column nInterface of the first and last data line of error.dat. Positioning: parsed from the log lines `positioning ccs:` with the rule of the EXITS line of rf.sbatch.\n")
cases = []
for line in open(W + "/roundKC/cases.tsv"):
    t = line.rstrip("\n").split("\t")
    if len(t) >= 7:
        cases.append(dict(tag=t[0], np=int(t[2]), plic=t[4], src=t[6]))
BAND = ["M1_2D_N64", "M1_2D_N128", "M1_2D_N64_co0.2", "M1_2D_N128_co0.2", "D_N32", "D_N32_co0.2"]


def mesh(t):
    return "perturbed hexahedral" if "pert" in t else ("polyhedral" if "poly" in t else "hexahedral")


lines = []
for c in cases:
    lines.append((c["tag"], c["np"], c))
    if c["tag"] == "D2_T8_N256" and c["np"] != 1:
        lines.append((c["tag"], 1, c))
    if c["tag"] == "D2_T8_N256" and c["np"] == 1:
        lines.append((c["tag"], 4, c))
A = []
for t, n, c in lines:
    sp = SPEC.get("%s_F_np%d" % (t, n))
    kd = sp["src"] if sp else (c["src"] if n == c["np"] else None)
    A.append(dict(tag=t, np=n, K=read_run(W + "/" + kd) if kd else None, F=Erun("%s_F_np%d" % (t, n)), Pl=read_run(W + "/" + c["plic"]), kd=kd))
r1, r2, r3, r4, r5 = [], [], [], [], []
for a in A:
    K, F_, Pl = a["K"], a["F"], a["Pl"]
    Ek, Ef, Ep = (K or {}).get("E"), (F_ or {}).get("E"), (Pl or {}).get("E")
    r1.append([a["tag"], mesh(a["tag"]), a["np"], num(Ek), num(Ef), num(Ep), ratio(Ef, Ek, 5), ratio(Ef, Ep, 5), ratio(Ek, Ep, 5)])
    g = lambda d, k: d.get(k) if d else None
    r2.append([a["tag"], a["np"], f(g(K, "Em"), 4), f(g(F_, "Em"), 4), f(g(K, "amin"), 4), f(g(F_, "amin"), 4), f(g(K, "amax1"), 4), f(g(F_, "amax1"), 4)])
    r3.append([a["tag"], a["np"], g(K, "planes0") if K else "-", g(K, "planes") if K else "-", g(F_, "planes0") if F_ else "-", g(F_, "planes") if F_ else "-", g(Pl, "planes0") if Pl else "-", g(Pl, "planes") if Pl else "-", ratio(g(F_, "planes"), g(K, "planes"), 4)])
    r4.append([a["tag"], a["np"]] + pos_cells(K["dir"] if K else None) + pos_cells(F_["dir"] if F_ else None))
    r5.append([a["tag"], a["np"]] + ["%s / %s / %s" % tuple(d["nd"].get(k, "-") for k in ("LNormalDiff1", "LNormalDiff2", "LNormalDiffInf")) if d else "-" for d in (K, F_, Pl)])
md.append("### A1. E_shape\n")
md += table(["case", "mesh", "ranks", "E_shape KCXL (stored)", "E_shape F", "E_shape plicRDF (stored)", "F / KCXL", "F / plicRDF", "KCXL / plicRDF"], r1)
md.append("### A2. E_mass, min alpha, max alpha - 1\n")
md += table(["case", "ranks", "E_mass KCXL", "E_mass F", "min alpha KCXL", "min alpha F", "max alpha - 1 KCXL", "max alpha - 1 F"], r2)
md.append("### A3. Planes (nInterface) at the first and the last step\n")
md += table(["case", "ranks", "KCXL first", "KCXL last", "F first", "F last", "plicRDF first", "plicRDF last", "F / KCXL at the end"], r3)
md.append("### A4. Positioning (CCS), KCXL (stored log) and F\n")
md += table(["case", "ranks", "cuts per positioning KCXL", "exits at maxIter KCXL", "share KCXL", "largest residual KCXL", "positionings KCXL", "cuts per positioning F", "exits at maxIter F", "share F", "largest residual F", "positionings F"], r4)
md.append("### A5. Normal error, last line of error.dat: LNormalDiff1 / LNormalDiff2 / LNormalDiffInf\n")
md += table(["case", "ranks", "KCXL", "F", "plicRDF"], r5)

md.append("### A6. Bands over 1, 2, 4, 8 ranks (six cases)\n")
md.append("KCXL: stored runs (roundKCXL/a4, s0). F: this round. plicRDF: stored band (roundP5/a2/<case>_PLIC6_np<n>) where it exists (D_N32, M1_2D_N128 at Co 0.5), else the single stored value of the case in every column. Spread = (max - min) / min.\n")
rows = []
bandmax = {}
for t in BAND:
    c = [c for c in cases if c["tag"] == t][0]
    Ps = read_run(W + "/" + c["plic"])["E"]
    Pb = {}
    for n in (1, 2, 4, 8):
        r = read_run("%s/roundP5/a2/%s_PLIC6_np%d" % (W, t, n)) if t in ("D_N32", "M1_2D_N128") else None
        if r and r["E"] is not None:
            Pb[n] = r["E"]
    Kv, Fv, Pv = {}, {}, {}
    for n in (1, 2, 4, 8):
        sp = SPEC.get("%s_F_np%d" % (t, n))
        k = read_run(W + "/" + sp["src"]) if sp else None
        if k and k["E"] is not None:
            Kv[n] = k["E"]
        fr = Erun("%s_F_np%d" % (t, n))
        if fr and fr["E"] is not None:
            Fv[n] = fr["E"]
        Pv[n] = Pb.get(n, Ps)
    for lab, v in (("KCXL (stored)", Kv), ("F", Fv), ("plicRDF (stored)", Pv)):
        if v:
            lo, hi = min(v.values()), max(v.values())
            rows.append([t, lab] + [num(v[n]) if n in v else "-" for n in (1, 2, 4, 8)] + [num(lo), num(hi), f((hi - lo) / lo, 4)])
        else:
            rows.append([t, lab] + ["-"] * 7)
    bandmax[t] = (max(Kv.values()) if Kv else None, max(Fv.values()) if Fv else None, max(Pv.values()))
md += table(["case", "row", "E_shape 1 rank", "2 ranks", "4 ranks", "8 ranks", "min", "max", "spread"], rows)
md += table(["case", "band max F / band max plicRDF", "band max KCXL / band max plicRDF"], [[t, ratio(bandmax[t][1], bandmax[t][2], 5), ratio(bandmax[t][0], bandmax[t][2], 5)] for t in BAND])

# ------------------------------------------------------------------ Part B
md.append("## 4. Part B: perturbed cases in the new setup (corrected flux integration, phi from a vector potential)\n")
BC32 = ["M2_S3_pert_N32", "M2_D_pert_N32"]
BC64 = ["M2_S3_pert_N64", "M2_D_pert_N64"]
BC02 = ["M2_S3_pert_N64_co0.2", "M2_D_pert_N64_co0.2"]
ROWS = ("Pc", "Kc", "Fc")
STO = {1: 1, 2: 1, 4: 1, 8: 1}
rows = []
RB = {}
for case in BC32 + BC64:
    for n in (1, 2, 4, 8):
        for row in ROWS:
            nm = "%s_%s_np%d" % (case, row, n)
            d = Erun(nm)
            RB[nm] = d
for case in BC32 + BC64 + BC02:
    for n in ((1, 2, 4, 8) if case not in BC02 else (8,)):
        for row in ROWS:
            nm = "%s_%s_np%d" % (case, row, n)
            if nm not in RB:
                RB[nm] = Erun(nm)
            d = RB[nm]
            r = d["rec"] if d else None
            g = lambda k: d.get(k) if d else None
            rows.append([case, row, n, g("steps") if d else "-", num(g("E")), f(g("Em"), 4), f(g("Eb"), 4), f(g("amin"), 4), f(g("amax1"), 4), g("planes0") if d else "-", g("planes") if d else "-", tri(r) or "-", f(adv(r, "cellStepsAbove1", float), 6) if r else "-", f(adv(r, "maxOver"), 4) if r else "-"])
md.append("### B1. Per case, row and rank count (the two Co 0.2 cases on 8 ranks)\n")
md += table(["case", "row", "ranks", "steps", "E_shape", "E_mass", "E_bound", "min alpha", "max alpha - 1", "planes first", "planes last", "triangleFaces", "cellStepsAbove1", "maxOver"], rows)

md.append("### B2. Rank dependence per case: min, max and spread of E_shape over 1, 2, 4, 8 ranks\n")
rows, rows2 = [], []
for case in BC32 + BC64:
    mm = {}
    for row in ROWS:
        v = [RB["%s_%s_np%d" % (case, row, n)]["E"] for n in (1, 2, 4, 8) if RB["%s_%s_np%d" % (case, row, n)] and RB["%s_%s_np%d" % (case, row, n)]["E"] is not None]
        if v:
            mm[row] = (min(v), max(v), len(v))
            rows.append([case, row, len(v), num(min(v)), num(max(v)), f((max(v) - min(v)) / min(v), 4)])
        else:
            rows.append([case, row, 0, "-", "-", "-"])
    # stored: the stored rank count of the case, source directories of the specs
    stn = 1 if "N32" in case else 8
    kS, pS = SPEC.get("%s_Kc_np%d" % (case, stn)), SPEC.get("%s_Pc_np%d" % (case, stn))
    kr, pr = (read_run(W + "/" + kS["src"]) if kS else None), (read_run(W + "/" + pS["src"]) if pS else None)
    rows2.append([case, ratio(mm["Kc"][1], mm["Pc"][0], 4) if "Kc" in mm and "Pc" in mm else "-", ratio(mm["Fc"][1], mm["Pc"][0], 4) if "Fc" in mm and "Pc" in mm else "-",
                  " / ".join(ratio((RB["%s_Fc_np%d" % (case, n)] or {}).get("E"), (RB["%s_Kc_np%d" % (case, n)] or {}).get("E"), 5) for n in (1, 2, 4, 8)),
                  num((kr or {}).get("E")), num((pr or {}).get("E")), stn])
md += table(["case", "row", "rank counts run", "min E_shape", "max E_shape", "spread"], rows)
md.append("Ratios of the band extremes and Fc / Kc per rank count (1 / 2 / 4 / 8 ranks). Stored E_shape of KCXL and plicRDF are the old setup (point-wise phi, OpenFOAM's flux integration) at the stored rank count.\n")
md += table(["case", "max(Kc) / min(Pc)", "max(Fc) / min(Pc)", "Fc / Kc at 1 / 2 / 4 / 8 ranks", "E_shape KCXL stored", "E_shape plicRDF stored", "stored ranks"], rows2)
md.append("Planes at the last step, Fc / Kc, per rank count (1 / 2 / 4 / 8 ranks, the Co 0.2 cases on 8 ranks).\n")
rowsp = []
for case in BC32 + BC64 + BC02:
    ns = (1, 2, 4, 8) if case not in BC02 else (8,)
    rowsp.append([case, " / ".join(ratio((RB.get("%s_Fc_np%d" % (case, n)) or {}).get("planes"), (RB.get("%s_Kc_np%d" % (case, n)) or {}).get("planes"), 4) for n in ns)])
md += table(["case", "planes Fc / planes Kc"], rowsp)

md.append("### B3. Positioning (CCS) of Kc and Fc\n")
rows = []
for case in BC32 + BC64 + BC02:
    for n in ((1, 2, 4, 8) if case not in BC02 else (8,)):
        for row in ("Kc", "Fc"):
            d = RB.get("%s_%s_np%d" % (case, row, n)) or Erun("%s_%s_np%d" % (case, row, n))
            rows.append([case, row, n] + pos_cells(d["dir"] if d else None))
md += table(["case", "row", "ranks", "cuts per positioning", "exits at maxIter", "share", "largest residual", "positionings"], rows)
md.append("### B4. Normal error, last line of error.dat: LNormalDiff1 / LNormalDiff2 / LNormalDiffInf\n")
rows = []
for case in BC32 + BC64 + BC02:
    for n in ((1, 2, 4, 8) if case not in BC02 else (8,)):
        rows.append([case, n] + ["%s / %s / %s" % tuple(d["nd"].get(k, "-") for k in ("LNormalDiff1", "LNormalDiff2", "LNormalDiffInf")) if d else "-" for d in [RB.get("%s_%s_np%d" % (case, row, n)) for row in ROWS]])
md += table(["case", "ranks", "Pc", "Kc", "Fc"], rows)
md.append("### B5. Polyhedral check (job B9, stored setup plus corrected flux integration and advectDiag)\n")
rows = []
for s in QUEUE["B9"][1]:
    r = run(s["name"])
    rf = refline(r)
    rows.append([s["name"], tri(r) or "-", rf[2] if rf else "-", rf[3] if rf else "-"])
md += table(["run", "triangleFaces", "equal_E", "equal_bounding"], rows)

# ------------------------------------------------------------------ Part C
md.append("## 5. Part C: twelve bounding passes on M2_S3_pert_N64\n")
C = "M2_S3_pert_N64"
rows = []
for n in (1, 2, 4, 8):
    base = {}
    for row, nm in (("Pc", "%s_Pc_np%d"), ("Pc12", "%s_Pc12_np%d"), ("Kc", "%s_Kc_np%d"), ("Kc12", "%s_Kc12_np%d"), ("Fc", "%s_Fc_np%d"), ("Fc12", "%s_Fc12_np%d")):
        d = Erun(nm % (C, n))
        base[row] = d
        r = d["rec"] if d else None
        g = lambda k: d.get(k) if d else None
        r6 = base.get(row[:2]) if row.endswith("12") else None
        rows.append([n, row, num(g("E")), f(g("Em"), 4), f(g("amin"), 4), f(g("amax1"), 4), f(adv(r, "cellStepsAbove1"), 6) if r else "-", f(adv(r, "maxOver"), 4) if r else "-", ratio(g("E"), r6["E"], 5) if (r6 and d) else "-"])
md += table(["ranks", "row", "E_shape", "E_mass", "min alpha", "max alpha - 1", "cellStepsAbove1", "maxOver", "E_shape twelve / six passes"], rows)
md.append("Point-wise phi: Pc12std (this round, twelve passes) next to the six-pass runs of the code task (read from their logs and error files).\n")
CODE = {1: "inv-warpedcut/s1/S3p64_P_c1", 2: "inv-warpedcut/s2/S3p64_P_c2", 4: "inv-warpedcut/s2/S3p64_P_c4", 8: "inv-warpedcut/h3/S3p64_P_c"}
rows = []
for n in (1, 2, 4, 8):
    d = Erun("%s_Pc12std_np%d" % (C, n))
    cd = read_run(W + "/" + CODE[n])
    r = d["rec"] if d else None
    g = lambda x, k: x.get(k) if x else None
    rows.append([n, num(g(d, "E")), f(g(d, "Em"), 4), f(g(d, "amin"), 4), f(g(d, "amax1"), 4), f(adv(r, "cellStepsAbove1"), 6) if r else "-", f(adv(r, "maxOver"), 4) if r else "-",
                 CODE[n], num(g(cd, "E")), f(g(cd, "Em"), 4), f(g(cd, "amin"), 4), f(g(cd, "amax1"), 4), ratio(g(d, "E"), g(cd, "E"), 5)])
md += table(["ranks", "Pc12std E_shape", "E_mass", "min alpha", "max alpha - 1", "cellStepsAbove1", "maxOver", "code-task run (six passes)", "E_shape", "E_mass", "min alpha", "max alpha - 1", "Pc12std / six passes"], rows)

# ------------------------------------------------------------------ Part T
md.append("## 6. Part T: timing (8 ranks, rows interleaved three times per job)\n")
md.append("ExecutionTime of the solver log (s). Spread = (max - min) / median. Load = first value of /proc/loadavg printed in the RUN line of each repeat, in the order r1, r2, r3 of the row.\n")
tj = [(jid, lab) for jid, lab in JOBS if re.match(r"^T\d+[a-z]*$", lab)]
for jid, lab in tj:
    i = JOBINFO[jid]
    if not i.get("recs"):
        continue
    md.append("### Job %s (id %s), node %s, cpu %s, load at job start %s\n" % (lab, jid, i.get("node", "-"), i.get("cpu", "-"), i.get("load", "-")))
    recs = i.get("recs", {})
    rowsd = {}
    for nm, r in recs.items():
        m = re.match(r"^(.*)_([KFP]c?)_r(\d)$", nm)
        if m and "RESULT" in r:
            rowsd.setdefault((m.group(1), m.group(2)), []).append((int(m.group(3)), r))
    rows, med, rep = [], {}, {}
    for (case, row), v in sorted(rowsd.items()):
        v.sort(key=lambda x: x[0])
        ts = [resfield(r, r"ExecutionTime (\S+)", float) for _, r in v]
        cl = [resfield(r, r"ClockTime (\S+)", float) for _, r in v]
        rep[(case, row[0])] = dict((k, t) for (k, _), t in zip(v, ts) if t is not None)
        ts = [x for x in ts if x is not None]
        if not ts:
            continue
        m_ = statistics.median(ts)
        med[(case, row[0])] = m_
        rows.append([case, row, len(ts), " / ".join(f(x, 6) for x in ts), " / ".join(f(x, 6) for x in cl), f(m_, 6), f(min(ts), 6), f(max(ts), 6), f((max(ts) - min(ts)) / m_, 4), " / ".join(str(r.get("load")) for _, r in v), " / ".join(str(resfield(r, r"host (\S+)")) for _, r in v), " / ".join("rc=%s" % rc_of(r) for _, r in v)])
    md += table(["case", "row", "repeats", "ExecutionTime", "ClockTime", "median", "min", "max", "(max - min) / median", "load in RUN lines", "host", "rc"], rows)
    cs = sorted(set(c for c, _ in med))
    md.append("Ratios of the medians, then the ratio of each repeat (r1 / r2 / r3: the rows of one repeat ran one after the other) with its spread (max - min) / median.\n")
    rr = []
    for c in cs:
        line = [c]
        for a, b in (("F", "K"), ("F", "P"), ("K", "P")):
            line.append(ratio(med.get((c, a)), med.get((c, b)), 4))
            pr = [rep[(c, a)][k] / rep[(c, b)][k] for k in sorted(rep.get((c, a), {})) if k in rep.get((c, b), {}) and rep[(c, b)][k]]
            line.append(" / ".join(f(x, 4) for x in pr) if pr else "-")
            line.append(f((max(pr) - min(pr)) / statistics.median(pr), 3) if pr else "-")
        rr.append(line)
    md += table(["case", "F / K of medians", "F / K per repeat", "spread", "F / P of medians", "F / P per repeat", "spread", "K / P of medians", "K / P per repeat", "spread"], rr)

open(OUT, "w").write("\n".join(md) + "\n")
print("wrote", OUT, len(md), "lines")
