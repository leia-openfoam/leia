#!/usr/bin/env python3
"""Reproduce the 32/48/64 comparison in a clone with its own studies.

Print the local case commands with --plan. Use --read after the solves
to create missing measurement files without replacing existing data.
The plan uses M4 for adaptive cases at 48 and 64. Historical M3 data
at 64 are read only if valid and no M4 directory exists. No solver
is started by this script. Append --wall to --plan or --read for
the separate outlet controls. Read the main ladder first so that
the paired forward quadrature is available.
"""
import argparse
import os
from pathlib import Path
import subprocess
import sys
from astra_ladder import sizes, flows, arms, read

folder = Path("docs/sl-amr/thin-gap")
root = Path("studies")
times = {32:"1.49674", 48:"1.516747", 64:"1.497592"}


def study(adaptive, arm, flow, n, ranks, historical=False):
    key = "Amr" if adaptive else ""
    tag = ("M3" if n==32 or arm=="Tensor" else "M4") if adaptive else "Flux"
    if arm.startswith("Wall"):
        tag = "M4"
    def location(name):
        suffix = "N48" if n == 48 else ""
        index = 1 if n == 64 else 0
        return (root/"slAmr"/f"astra{key}{arm}{flow}{ranks}{name}{suffix}"/
                f"3D{flow.lower()}_{index:05}")
    if historical and adaptive and n==64 and not location(tag).exists():
        if flow == "Deformation" or (flow=="Shear" and arm=="Plain"):
            tag = "M3"
    name = f"astra-m-{arm}-{flow}" if adaptive else f"astra-{arm}{flow}"
    result = root/f"{name}{n}r{ranks}{tag}.csv"
    return location(tag), result, f"bash {folder}/astra_case.sh {key}{arm} {flow} {n} {ranks} {tag}"


def measure(path, script, *args):
    if path.exists():
        if not path.stat().st_size:
            raise RuntimeError(f"Empty result {path}")
        return
    print(path, file=sys.stderr, flush=True)
    data = subprocess.check_output([sys.executable, folder/script, *args])
    with path.open("xb") as f:
        f.write(data)


def wall_controls(plan):
    """Repeat the six 1/64 runs plus the extra outlet controls (Sections 78–80)."""
    pairs = [("Wall"+arm, flow, 64, 8) for flow in flows for arm in arms]
    pairs.extend(("Wall"+arm, "Translation", n, 8) for n in (32, 48) for arm in arms)
    pairs.extend([("WallProjection", "Translation", 64, 4),
                  ("FixedPlain", "Translation", 64, 8)])
    hist = root/"astra-q192-200-64.bin"
    if not plan:
        if not hist.exists():
            raise FileNotFoundError("Run --read for the main ladder first")
        print("| Flow | N | MPI | Arm | Steps | t | G/L | Shape | Signed | Relative shape |")
        print("|" + "---|"*10)
    deformation = []
    for arm, flow, n, ranks in pairs:
        path, result, command = study(True, arm, flow, n, ranks)
        if plan:
            print(command)
            continue
        measure(result, "astra_amr.py", path)
        rows = read(result)
        assert len(rows) == (1 if flow == "Translation" else 2)
        assert float(rows[-1]["meshTime"]) == float(rows[-1]["time"])
        for a in rows:
            assert a["study"] == path.parent.name
            assert int(a["ranks"]) == ranks and int(a["finest"]) == n
            assert float(a["bound"]) <= 1e-12
            print(f"| {flow} | {n} | {ranks} | {arm} | {a['steps']} | {a['time']} | "
                  f"{a['generated']}/{a['lost']} | {float(a['shape']):.7g} | "
                  f"{float(a['signed']):+.7g} | {float(a['shapeRel']):.7g} |")
        if flow == "Deformation":
            deformation.append(path)
    if plan:
        return
    volume = root/"astra-wall-amr-64-192-200.csv"
    measure(volume, "astra_amr_volume.py", times[64], hist, *deformation)
    print("\n| Study | t | Samples | Liquid | Excess | Missing |")
    print("|" + "---|"*6)
    for a in read(volume):
        print(f"| {a['study']} | {a['time']} | {a['samples']} | "
              f"{float(a['volume']):.7g} | {float(a['excess']):.7g} | "
              f"{float(a['missing']):.7g} |")


def main(plan, wall):
    if not plan and os.environ.get("WM_PROJECT_USER_DIR") != str(Path.cwd()):
        raise RuntimeError("Source OpenFOAM and etc/leia-env.sh at the clone root")
    if wall:
        return wall_controls(plan)
    for n in sizes:
        for flow in flows:
            for adaptive in (False, True):
                ops = [("Plain",8), ("Projection",8), ("Projection",4)]
                if adaptive and flow=="Deformation" and n in (32,64):
                    ops.append(("Tensor",4 if n==32 else 8))
                for arm, ranks in ops:
                    path, result, command = study(adaptive,arm,flow,n,ranks,not plan)
                    if plan:
                        print(command)
                    else:
                        measure(result, "astra_amr.py" if adaptive else "astra_measure.py", path)
    if plan:
        return
    program = root/"astra_volume"
    if not program.exists():
        subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-ffast-math",
                        "-fopenmp", str(folder/"astra_volume.cpp"), "-o", str(program)], check=True)
    for n in sizes:
        for m in ((144, 288) if n==48 else (96,192)):
            steps = 100*m//96
            prefix = root/f"astra-q{m}-{steps}"
            hist = root/f"{prefix.name}-{n}.bin"
            if not hist.exists():
                subprocess.run([program, str(m), str(steps), prefix, str(n), times[n]], check=True,
                               stdout=sys.stderr)
            plain = [study(False,op,"Deformation",n,8,True)[0] for op in arms]
            measure(root/f"astra-flux-vol-{n}-{m}.csv","astra_volume.py",hist,*plain)
            options = ("Plain","Tensor","Projection") if n!=48 else arms
            adaptive = [study(True,op,"Deformation",n,4 if n==32 and op=="Tensor" else 8,True)[0]
                        for op in options]
            measure(root/f"astra-amr-volume-{n}-{m}-{steps}.csv","astra_amr_volume.py",
                    times[n],hist,*adaptive)
    subprocess.run([sys.executable,folder/"astra_ladder.py"],check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--plan",action="store_true")
    mode.add_argument("--read",action="store_true")
    parser.add_argument("--wall", action="store_true", help="use only the outlet controls")
    args = parser.parse_args()
    main(args.plan, args.wall)
