#!/usr/bin/env python3
"""Check the non-orthogonal corrector rules of materialize.py (no OpenFOAM run).

Two parts, exit code 1 if one fails:

1. Render `stationaryDroplet3D` (a case that reads N_NON_ORTHOGONAL_CORRECTORS)
   on every mesh kind with the values 0, 1, 3, 8, and `2Dvortex` (a case that
   does not read it) on hex and perturbed. Expected:
   - perturbed: the value is raised to 8 (the floor of 2026-07-30, restored
     2026-12-01 after ac77c4aa had made it unreachable);
   - poly, hexRefined, polyRefined, a dynamic mesh: a value below 1 is refused
     (CLAUDE.md, "A refined mesh is non-orthogonal", 2026-12-01), other values
     render unchanged;
   - hex: every value renders unchanged;
   - a case without the token: no change on any mesh.
2. Expand the token grid of every committed config/**/*.yaml whose case reads
   the token, and list the variations on a non-orthogonal mesh with a value
   below 1 (the refusal is inert only if this list is empty).

    python3 workflow/scripts/check_nonorthogonal_floor.py [--out DIR]

STATUS 11.48.
"""
import argparse
import contextlib
import glob
import io
import json
import os
import re
import sys
import tempfile

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import foam_param    # noqa: E402
import materialize   # noqa: E402

CASES = os.path.join(REPO, "cases")
TOKEN = "N_NON_ORTHOGONAL_CORRECTORS"


def token_grid(case, mesh, override, collapse=True):
    poly = mesh in ("poly", "polyRefined")
    param = os.path.join(CASES, f"{case}_poly.parameter" if poly else f"{case}.parameter")
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        axes, constants, _ = foam_param.build_token_grid(
            param, os.path.join(CASES, "default.parameter"), os.path.join(CASES, case),
            axes_override=override, collapse_other_axes=collapse)
        return foam_param.expand(axes, constants)


def rendered_correctors(case_dir):
    with open(os.path.join(case_dir, "system", "fvSolution")) as fh:
        return re.findall(r"nNonOrthogonalCorrectors\s+(-?\d+)", fh.read())


def check_render(out):
    arms = [
        ("stationaryDroplet3D", 3, "hex", {}),
        ("stationaryDroplet3D", 3, "perturbed", {}),
        ("stationaryDroplet3D", 3, "poly", {}),
        ("stationaryDroplet3D", 3, "hexRefined", {"REFINE_LEVELS": ["1"]}),
        ("stationaryDroplet3D", 3, "polyRefined", {"REFINE_LEVELS": ["1"]}),
        ("stationaryDroplet3D", 3, "hex", {"DYNAMIC_MESH": ["blastAMRgraded"],
                                           "REFINE_LEVELS": ["2"]}),
        ("2Dvortex", 2, "hex", {"END_TIME": ["2"]}),
        ("2Dvortex", 2, "perturbed", {"END_TIME": ["2"]}),
    ]
    ok = True
    for case, dims, mesh, extra in arms:
        dynamic = "DYNAMIC_MESH" in extra
        for value in ("0", "1", "3", "8"):
            tokens = token_grid(case, mesh, dict({TOKEN: [value]}, **extra))[0]
            reads = TOKEN in tokens
            label = f"{case}/{mesh}{'+dynamic' if dynamic else ''}"
            case_dir = os.path.join(out, f"{case}_{mesh}_{int(dynamic)}_{value}")
            with contextlib.redirect_stdout(io.StringIO()):
                try:
                    materialize.materialize(os.path.join(CASES, case), dict(tokens), case_dir,
                                            1, mesh, "serial", dims, case, "00000")
                    refused = False
                except RuntimeError:
                    refused = True
            if not reads:
                expect = "render, token absent"
                good = not refused
            elif mesh == "perturbed":
                expect = f"render with {max(int(value), 8)}"
                good = (not refused
                        and rendered_correctors(case_dir) == [str(max(int(value), 8))])
            elif (mesh != "hex" or dynamic) and int(value) < 1:
                expect = "refused"
                good = refused
            else:
                expect = f"render with {value}"
                good = not refused and rendered_correctors(case_dir) == [value]
            if not refused and reads:
                with open(os.path.join(case_dir, "case_params.json")) as fh:
                    stamped = json.load(fh)["tokens"][TOKEN]
                good = good and stamped == rendered_correctors(case_dir)[0]
            ok &= good
            print(f"{label:34s} {TOKEN}={value}  expected: {expect:24s} "
                  f"{'PASS' if good else 'FAIL'}")
    return ok


def check_configs():
    readers = set()
    for path in glob.glob(os.path.join(CASES, "**", "*.template"), recursive=True):
        with open(path, errors="replace") as fh:
            if f"@!{TOKEN}!@" in fh.read():
                readers.add(os.path.relpath(path, CASES).split(os.sep + "system")[0])
    n_configs, n_variations, below = 0, 0, []
    for path in sorted(glob.glob(os.path.join(REPO, "config", "**", "*.yaml"), recursive=True)):
        try:
            with open(path) as fh:
                cfg = yaml.safe_load(fh) or {}
        except yaml.YAMLError:
            continue
        if not isinstance(cfg, dict) or str(cfg.get("case")) not in readers:
            continue
        n_configs += 1
        mesh = cfg.get("mesh", "hex")
        for tokens in token_grid(str(cfg["case"]), mesh, cfg.get("axes_override"),
                                 cfg.get("collapse_other_axes", False)):
            dynamic = str(tokens.get("DYNAMIC_MESH", "staticMesh")) != "staticMesh"
            if mesh in materialize._NONORTHOGONAL_MESHES or dynamic:
                n_variations += 1
                if int(tokens[TOKEN]) < 1:
                    below.append(f"{os.path.relpath(path, REPO)} ({mesh}, {tokens[TOKEN]})")
    print(f"cases that read {TOKEN}: {', '.join(sorted(readers))}")
    print(f"configs of these cases: {n_configs}; variations on a non-orthogonal mesh: "
          f"{n_variations}; below 1: {len(below)}")
    for line in below:
        print(f"  {line}")
    return not below


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", help="render folder (default: a temporary folder)")
    args = parser.parse_args()
    if args.out:
        os.makedirs(args.out, exist_ok=True)
        ok = check_render(args.out)
    else:
        with tempfile.TemporaryDirectory() as out:
            ok = check_render(out)
    ok = check_configs() and ok
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
