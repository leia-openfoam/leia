#!/usr/bin/env python3
"""Error rates of a review round by part, type and evidence, and the update lines for `kb.py add`.

  groups.py round-NN            the shares of each verdict, and the groups with more than two times the mean
  groups.py round-NN --fixes    the draft lines (updates, edges, checks) that the findings ask for, to stdout;
                                a confidence rises only for the ids after --raise
"""
import collections as C
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import kb  # noqa: E402

WRONG = ("wrong_detail", "unsupported", "evidence_missing")
rnd = sys.argv[1]
raise_ok = set(sys.argv[sys.argv.index("--raise") + 1].split(",")) if "--raise" in sys.argv else set()
claims, edges = kb.load_graph()
by = {c["id"]: c for c in claims}
found = {}
for p in sorted(glob.glob(os.path.join(HERE, rnd, "reviewer-*.jsonl"))):
    for r in kb.read_jsonl(p):
        found[r["id"]] = r
if "--fixes" in sys.argv:
    ok = []
    have = {(e["from"], e["to"], e["type"]) for e in edges}
    for cid, r in found.items():
        c = by[cid]
        fix = r.get("fix") if isinstance(r.get("fix"), dict) else {}
        new = {k: v for k, v in fix.items() if v is not None and k in kb.ORDER and v != c.get(k)}
        want = r.get("confidence_should_be")
        if isinstance(want, int) and c.get("confidence") is not None and want < c["confidence"]:
            new["confidence"] = want
        elif isinstance(want, int) and c.get("confidence") is not None and want > c["confidence"]:
            if cid in raise_ok:
                new["confidence"] = want
            print(f"{'RAISED' if cid in raise_ok else 'NOT RAISED (needs two measured supports; --raise <ids>)'} {cid} {c['confidence']} -> {want}: {r.get('confidence_reason')}", file=sys.stderr)
        value = new.get("confidence", c.get("confidence")) or 0
        if value >= kb.HOLD and c["type"] in ("negative", "mechanism") and c["status"] == "holds" and not c.get("basis") \
                and r.get("confidence_reason"):
            new["basis"] = kb.cut(r["confidence_reason"], 200)
        if new:
            why = r["reason"] if set(new) - {"confidence"} else r.get("confidence_reason") or r["reason"]
            print(json.dumps({"update": cid, "set": new, "why": kb.cut(why, 320), "round": rnd}, ensure_ascii=False))
        else:
            ok.append(cid)
        e = r.get("missing_edge")
        for e in e if isinstance(e, list) else [e] if e else []:
            if (e["from"], e["to"], e["type"]) not in have:
                have.add((e["from"], e["to"], e["type"]))
                print(json.dumps(e, ensure_ascii=False))
    print(json.dumps({"checked": ok, "round": rnd}))
    sys.exit()
n = len(found)
tot = C.Counter(r["verdict"] for r in found.values())
bad = sum(tot[v] for v in WRONG)
print(f"{rnd}: {n} claims; " + ", ".join(f"{k} {v}" for k, v in tot.most_common()))
print(f"wrong detail or unsupported {100 * bad / n:.1f} %, overstated {100 * tot['overstated'] / n:.1f} %, "
      f"missing edges {sum(bool(r.get('missing_edge')) for r in found.values())}")
mean = (n - tot["ok"]) / n
groups = C.defaultdict(list)
for cid, r in found.items():
    c = by[cid]
    keys = ["part " + c["method"] + "/" + c["part"], "type " + c["type"], "status " + c["status"], "month " + c["date"][:7],
            "evidence " + c["evidence"][0].split()[0].split("/")[0], "rated_by " + c["rated_by"]]
    v = c.get("confidence")
    keys += ["confidence " + ("none" if v is None else f"{v // 20 * 20}-{v // 20 * 20 + 19}")]
    keys += [f"source {' '.join(e.split()[:2])}" for e in c["evidence"] if e.startswith(("STATUS", "METHOD"))][:1]
    for k in keys:
        groups[k].append(r["verdict"])
for k, vs in sorted(groups.items()):
    b = sum(v != "ok" for v in vs)
    flag = "  <-- more than two times the mean" if len(vs) >= 5 and b / len(vs) > 2 * mean else ""
    print(f"  {k}: {b} of {len(vs)} not ok, {sum(v in WRONG for v in vs)} wrong, {vs.count('overstated')} overstated{flag}")
