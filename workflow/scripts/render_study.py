#!/usr/bin/env python3
"""Render the cases of one study config into a folder, without Snakemake (2026-12-27, STATUS.md 11.49 item 90).

The same functions as workflow/Snakefile (foam_param.build_token_grid, foam_param.expand, materialize.materialize), so a
case rendered here is the case that the workflow renders. For a machine where a driver script starts the solver.

Usage: render_study.py --config config/<study>.yaml --out <dir> [--set TOKEN=value ...] [--np N]
  --set replaces the values of one token (one value); a token that no template names is an ERROR, not a no-op.
Prints one line per case: <dir> <the tokens that vary>.
"""
import argparse
import os
import sys

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import foam_param      # noqa: E402
import materialize     # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--config", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--set", action="append", default=[])
ap.add_argument("--np", type=int)
a = ap.parse_args()

cfg = yaml.safe_load(open(a.config))
case, mesh = cfg["case"], cfg["mesh"]
over = dict(cfg.get("axes_override") or {})
base = os.path.join(REPO, "cases", case)
named = set(foam_param.referenced_tokens(base))
for tok in list(named):
    named.update(foam_param._DERIVED_INPUTS.get(tok, ()))
for kv in a.set:
    k, v = kv.split("=", 1)
    over[k] = [v]
unknown = sorted(set(over) - named)
if unknown:
    sys.exit(f"render_study: no template of cases/{case} names {unknown}: the arm would be a no-op")
axes, const, _ = foam_param.build_token_grid(
    os.path.join(REPO, "cases", f"{case}.parameter"), os.path.join(REPO, "cases", "default.parameter"), base,
    axes_override=over, collapse_other_axes=cfg.get("collapse_other_axes", False))
name = os.path.basename(case)
dims = 2 if name.endswith("2D") else 3
for i, tokens in enumerate(foam_param.expand(axes, const)):
    out = os.path.join(a.out, f"{name}_{i:05d}")
    materialize.materialize(base, tokens, out, a.np or cfg["np"], mesh, cfg["mode"], dims, name, i)
    print(out, " ".join(f"{k}={tokens[k]}" for k in axes))
