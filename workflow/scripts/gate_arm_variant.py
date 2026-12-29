#!/usr/bin/env python3
"""Derive one study config per rung from a rendered gate arm, with some tokens replaced.

The arm of the gate keeps its name and its finished rungs. The derived study differs from
the rendered config in its name, in N_CELLS (one rung) and in the tokens of --set, and in
nothing else; a token that the rendered config does not hold is an error.

    gate_arm_variant.py --summary-root studies/methodGate2D_summary --candidates OM1+OM1K0 \
        --arm translating --rungs 200,142 --set VE_TRACE_LOCATOR=gradientLineStiffExact \
        --suffix Stiff --out studies/methodGate2D_summary/variants

Writes <out>/<study><suffix>N<rung>.yaml and prints the paths, rung by rung. Used for the
translating arm of the 2D gate (STATUS 11.49 item 135).

--rungs all keeps the ladder of the arm in one study <study><suffix>. --add sets tokens that
the rendered config does not hold (item 143, the kinematic arms); a token that the case does
not render is an error, because foam_param drops it without a message.
"""
import argparse
import os
import sys

import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import foam_param  # noqa: E402

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("summary-root", "candidates", "arm", "rungs", "suffix", "out"):
        ap.add_argument("--" + a, required=True)
    ap.add_argument("--set", default="")
    ap.add_argument("--add", default="")
    o = ap.parse_args()
    new = dict(s.split("=", 1) for s in o.set.split(",") if s)
    add = dict(s.split("=", 1) for s in o.add.split(",") if s)
    os.makedirs(o.out, exist_ok=True)
    for n in o.rungs.split(","):
        for c in o.candidates.split("+"):
            src = os.path.join(o.summary_root, c, "configs", o.arm + ".yaml")
            with open(src) as f:
                cfg = yaml.safe_load(f)
            axes = cfg["axes_override"]
            if n != "all":
                if n not in [str(x) for x in axes["N_CELLS"]]:
                    raise SystemExit(f"{src}: no rung N_CELLS {n}")
                axes["N_CELLS"] = [n]
            rendered = foam_param.referenced_tokens(os.path.join(REPO, "cases", cfg["case"]))
            for k, v in new.items():
                if k not in axes:
                    raise SystemExit(f"{src}: the arm does not hold the token {k}")
                axes[k] = [v]
            for k, v in add.items():
                if k in axes:
                    raise SystemExit(f"{src}: the arm holds the token {k}; use --set")
                if k not in rendered:
                    raise SystemExit(f"{src}: case {cfg['case']} does not render the token {k}")
                axes[k] = [v]
            cfg["study_name"] += o.suffix + ("" if n == "all" else f"N{n}")
            dst = os.path.join(o.out, cfg["study_name"] + ".yaml")
            with open(dst, "w") as f:
                f.write(f"# DERIVED by workflow/scripts/gate_arm_variant.py from {src}, --set '{o.set}' --add '{o.add}'. Do not edit.\n")
                yaml.safe_dump(cfg, f, sort_keys=False)
            print(dst)


if __name__ == "__main__":
    main()
