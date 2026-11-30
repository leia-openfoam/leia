#!/usr/bin/env python3
"""Table tab:wall-symbol of the sl-amr pre-print from the logs of the two symbol scripts.

Input (stdout of the scripts in docs/analysis-amplification-sl/sympy/, unchanged):
  wall_face_unknowns.py --layers 6 --waves 12                          -> wall_face_unknowns_K6.log
  wall_face_unknowns.py --layers 12 --waves 12 --variants faceUnknownsTensorI2 -> ..._K12.log
  wall_face_unknowns.py --layers 24 --waves 12 --variants faceUnknownsTensorI2 -> ..._K24.log
  wall_edges_corners.py --K 6 --waves 12                               -> wall_edges_corners_K6.log
Output: wall_symbol.csv (every number), wall_symbol.tex (booktabs tabular, no float).

Usage: make_wall_symbol_table.py <log directory> <output directory>
"""
import re, sys, os

logdir, outdir = sys.argv[1], sys.argv[2]
CO_LO, CO_HI, CO_SMALL, CO_ONE = 0.1, 0.75, 0.0164, 1.0
ENTRY = re.compile(r"Co ([0-9.]+): ([+-][0-9.]+e[+-][0-9]+)(?: ex ([0-9.]+e[+-][0-9]+))?")

def parse(path):
    """{block: {"K": K, "waves": N, "rows": {direction: {Co: (growth, exactness or None)}},
       "exact": summary exactness or None}}"""
    out = {}; block = None; K = None; waves = None
    for line in open(path):
        m = re.match(r"slab K = (\d+) layers, (\d+)\^2", line)
        if m: K, waves = int(m.group(1)), int(m.group(2)); continue
        m = re.match(r"=== (\w+)(?:: K = (\d+))?", line)
        if m:
            block = m.group(1)
            out[block] = {"K": int(m.group(2)) if m.group(2) else K, "waves": waves,
                          "rows": {}, "exact": None}
            continue
        m = re.match(r"\s+(\w+): exactness ([0-9.e+-]+) ", line)
        if m: out[m.group(1)]["exact"] = float(m.group(2)); continue
        m = re.match(r"(\w+): largest exactness error ([0-9.e+-]+),", line)
        if m: out[m.group(1)]["exact"] = float(m.group(2)); continue
        if block and line.startswith("  ") and "Co " in line:
            name = line[:line.index("Co ")].strip()
            out[block]["rows"][name] = {float(c): (float(g), float(e) if e else None)
                                        for c, g, e in ENTRY.findall(line)}
    return out

def summary(b):
    rows = b["rows"]
    ex = b["exact"]
    if ex is None:
        ex = max(e for r in rows.values() for g, e in r.values())
    def worst(sel):
        return max(((g, d, c) for d, r in rows.items() for c, (g, e) in r.items() if sel(c)))
    return dict(exact_error=ex, mid=worst(lambda c: CO_LO - 1e-12 <= c <= CO_HI + 1e-12),
                small=worst(lambda c: abs(c - CO_SMALL) < 1e-9),
                one=worst(lambda c: abs(c - CO_ONE) < 1e-9))

wall6 = parse(os.path.join(logdir, "wall_face_unknowns_K6.log"))
wall12 = parse(os.path.join(logdir, "wall_face_unknowns_K12.log"))
wall24 = parse(os.path.join(logdir, "wall_face_unknowns_K24.log"))
ec = parse(os.path.join(logdir, "wall_edges_corners_K6.log"))

# (label of the paper, variant of the script, region, block)
FIT, TEN = "least-squares fit", "tensor interpolant"
SHORT = {"inflow faces (standard)": "inflow faces (standard)", "zero-gradient face values": "zero-gradient copies", "advected boundary values": "advected values"}
table = [
    ((FIT, "inflow faces (standard)"), "inflowOnly", "wall", wall6["inflowOnly"]),
    ((FIT, "zero-gradient face values"), "zeroGradient", "wall", wall6["zeroGradient"]),
    ((FIT, "advected boundary values"), "faceUnknowns", "wall", wall6["faceUnknowns"]),
    ((TEN, "advected boundary values; inner cells read wall faces"),
     "faceUnknownsTensorI", "wall", wall6["faceUnknownsTensorI"]),
    ((TEN, "advected boundary values"), "faceUnknownsTensorI2", "wall", wall6["faceUnknownsTensorI2"]),
    ((TEN, "advected boundary values"), "faceUnknownsTensorI2", "wall", wall12["faceUnknownsTensorI2"]),
    ((TEN, "advected boundary values"), "faceUnknownsTensorI2", "wall", wall24["faceUnknownsTensorI2"]),
    ((TEN, "advected boundary values"), "faceUnknownsTensorI2", "edge", ec["edge"]),
    ((TEN, "advected boundary values"), "faceUnknownsTensorI2", "corner", ec["corner"]),
]

EXACT_TOL = 1e-12        # the criterion P1 / P6a of the scripts
rows = []
for label, variant, region, b in table:
    s = summary(b)
    rows.append(dict(label=label, variant=variant, region=region, layers=b["K"],
                     exact="yes" if s["exact_error"] <= EXACT_TOL else "no",
                     exact_error=s["exact_error"],
                     g_mid=s["mid"][0], dir_mid=s["mid"][1], co_mid=s["mid"][2],
                     g_small=s["small"][0], dir_small=s["small"][1],
                     g_one=s["one"][0], dir_one=s["one"][1]))

os.makedirs(outdir, exist_ok=True)
import csv
with open(os.path.join(outdir, "wall_symbol.csv"), "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["wall_cell", "wall_data", "script_variant", "region", "layers",
                "exact_for_quadratic", "exactness_error",
                "growth_max_Co_0.1_to_0.75", "direction_of_max", "Co_of_max",
                "growth_max_Co_0.0164", "direction_Co_0.0164",
                "growth_max_Co_1", "direction_Co_1"])
    for r in rows:
        w.writerow([r["label"][0], r["label"][1], r["variant"], r["region"], r["layers"],
                    r["exact"], f"{r['exact_error']:.2e}", f"{r['g_mid']:+.2e}", r["dir_mid"],
                    f"{r['co_mid']:g}", f"{r['g_small']:+.2e}", r["dir_small"],
                    f"{r['g_one']:+.2e}", r["dir_one"]])

EPS = 1e-14              # at or below: round-off of the eigenvalue computation
def num(g):
    if abs(g) <= EPS: return r"$< 10^{-14}$"
    m, e = f"{g:.1e}".split("e")
    return rf"${m}\times10^{{{int(e)}}}$"

paper = [r for r in rows if r["variant"] != "faceUnknownsTensorI"]
with open(os.path.join(outdir, "wall_symbol.tex"), "w") as f:
    f.write("% Generated by make_wall_symbol_table.py from the output of\n"
            "%   docs/analysis-amplification-sl/sympy/wall_face_unknowns.py --layers 6 --waves 12\n"
            "%   the same with --layers 12 (and 24) --waves 12 --variants faceUnknownsTensorI2\n"
            "%   docs/analysis-amplification-sl/sympy/wall_edges_corners.py --K 6 --waves 12\n"
            "% Every number is in wall_symbol.csv. Do not edit by hand.\n")
    f.write("\\begin{tabular}{@{}lllrcrr@{}}\n\\toprule\n"
            " & & & & & \\multicolumn{2}{c}{largest growth factor $-\\,1$} \\\\\n"
            "\\cmidrule(lr){6-7}\n"
            "wall cell & values on the wall & region & layers & exact & "
            "$0.1 \\le \\Co \\le 0.75$ & $\\Co = 0.0164$ \\\\\n\\midrule\n")
    last = None
    for r in paper:
        key = (r["label"], r["variant"])
        c1, c2 = (r["label"][0], SHORT[r["label"][1]]) if key != last else ("", "")
        if key != last and r["variant"] == "faceUnknownsTensorI2": f.write("\\midrule\n")
        last = key
        f.write(f"{c1} & {c2} & {r['region']} & {r['layers']} & {r['exact']} & "
                f"{num(r['g_mid'])} & {num(r['g_small'])} \\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n")
print(open(os.path.join(outdir, "wall_symbol.csv")).read())
print(open(os.path.join(outdir, "wall_symbol.tex")).read())
