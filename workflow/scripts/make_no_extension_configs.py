#!/usr/bin/env python3
"""Write config/noExtension/<arm><case>.yaml: the coupled cases of the pre-print WITHOUT velocity extension (STATUS 11.59 item 44).

Each config is the pre-print config of the case (config/slAmr/p2*.yaml) with the changes of one arm. Arms:
  Cell   curvature of version 3: fit of the cell itself, evaluated at the foot point; 0.2323 of the capillary step, 3 outer iterations
  CellB  the same curvature with the step and the 2 outer iterations of the present method
  Par    curvature at the cell centre, carried to the interface with the parallel-surface formula; step and iterations of Cell
  ParB   the curvature of Par with the step and the 2 outer iterations of the present method
"""
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parents[2]
SMALL = {"TIME_STEP_CAPILLARY_FACTOR": "0.2323", "N_OUTER_CORRECTORS": "3"}  # 0.2323 sqrt((rho1+rho2) h^3/(2 pi sigma)), the step of version 3
NOEXT = {"VELOCITY_EXTENSION": "none", "GEOMETRY_FIT": "none", "CURVATURE_TRACE": "none"}
CELL = {"CURVATURE_EXTENSION": "cellFootPointEvaluatedFace", "FACE_CURVATURE_SOURCE": "registered"}
PAR = {"CURVATURE_EXTENSION": "cellCentreInverse", "FACE_CURVATURE_SOURCE": "model"}
ARMS = {"Cell": {**NOEXT, **CELL, **SMALL}, "CellB": {**NOEXT, **CELL}, "Par": {**NOEXT, **PAR, **SMALL}, "ParB": {**NOEXT, **PAR}}
CASES = ["BubbleAN32", "BubbleAN48", "BubbleAN64", "BubbleEo25N48", "BubbleEo25N64", "BubbleEo50N48", "BubbleEo50N64",
         "StatUniN60Bin", "TransUniN60", "Osc10UniN60", "StatUniN80Bin", "TransUniN80", "Osc10UniN80"]


def setting(text, key, value):
    new, n = re.subn(rf"(\n  {key}: \[).*?\]", rf"\g<1>'{value}']", text)
    return new if n else text.replace("axes_override:\n", f"axes_override:\n  {key}: ['{value}']\n", 1)


def main():
    out = ROOT / "config/noExtension"
    out.mkdir(exist_ok=True)
    for case in CASES:
        text = (ROOT / f"config/slAmr/p2{case}.yaml").read_text()
        body = text[text.index("study_name:"):]
        for arm, change in ARMS.items():
            name = f"{arm}{case}"
            t = re.sub(r"study_name: \S+", f"study_name: {name}", body)
            t = re.sub(r"studies_dir: \S+", "studies_dir: studies/noExtension", t)
            t = re.sub(r"\nnp: \d+", "\nnp: 16" if re.search(r"N(64|80)", case) else "\nnp: 8", t)
            t = re.sub(r"\n  VE_TRACE_\w+: .*", "", t)
            t = re.sub(r"keep_fields: \S+", "keep_fields: last", t)
            for key, value in change.items():
                t = setting(t, key, value)
            (out / f"{name}.yaml").write_text(
                f"# NO VELOCITY EXTENSION (supervisor, 2027-01-02), arm {arm}, written by workflow/scripts/make_no_extension_configs.py.\n"
                f"# Base: config/slAmr/p2{case}.yaml. Predictions and criteria: STATUS 11.59 item 44.\n" + t)


if __name__ == "__main__":
    main()
