#!/usr/bin/env python3
"""The kinematic and static tables of the pre-print from the studies k1* (ONE configuration, STATUS 11.56).

    make_sl_amr_k1_tables.py <studies dir> <out dir> [--commit <commit of the tree of the runs>] [--only name,name]

The tables are those of make_sl_amr_v3_tables.py and make_sl_amr_tables.py, computed by the SAME functions; only the
studies differ (workflow/scripts/make_one_configuration_kinematic_configs.py writes them):

  translation_exact   k1TranslationExactSerial, k1TranslationExactNp4
  rotation_dt         k1RotationDt (the method), k1RotationDtGauss and k1RotationDtStandard (the two ablations: only
                      the settings that the table names differ from the one configuration)
  rotation_ladder     k1RotationN72, k1RotationN102, k1RotationN144
  kinematic_ladders   k1Shear, k1ShearN256, k1Deformation, k1DeformationN256
  static_geometry     k1CurvatureSphere, k1CurvatureEllipsoid
  amr_translation     k1AmrTranslationUniform, k1AmrTranslation, k1AmrTranslationNoCoarsening
  amr_deformation     k1Deformation, k1DeformationN256, k1AmrDeformation, k1AmrDeformationNoCoarsening

The functions of version 3 name the studies qv*; this script gives them the k1* folders under those names and writes
the names k1* into the CSV files and into the first line of every table. A table whose studies are not there is not
written. --commit names the commit of the tree on a host without a git checkout (the case files then hold no commit)."""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_sl_amr_v3_tables as t3  # noqa: E402

m1 = t3.m1
ME = "workflow/scripts/make_sl_amr_k1_tables.py"
# the name in the functions of version 3 -> the studies of the one configuration
MAP = {
    "qvTranslationExactSerial": ["k1TranslationExactSerial"], "qvTranslationExactNp4": ["k1TranslationExactNp4"],
    "qvShear": ["k1Shear", "k1ShearN256"], "exactShearWall3D": [], "exactShearWallN256": [],
    "qvDeformation": ["k1Deformation"], "qvDeformationN256": ["k1DeformationN256"],
    "qvAmrTranslationUniform": ["k1AmrTranslationUniform"], "qvAmrTranslation": ["k1AmrTranslation"],
    "qvAmrTranslationNoCoarsening": ["k1AmrTranslationNoCoarsening"],
    "qvAmrDeformationB16B32": ["k1AmrDeformation"], "qvAmrDeformationB64": [],
    "qvAmrDeformationNoCoarseningB16B32": ["k1AmrDeformationNoCoarsening"],
}
PROV = (("qvDeformation, qvDeformationN256, qvAmrDeformation*", "k1Deformation, k1AmrDeformation, k1AmrDeformationNoCoarsening"),
        ("; shear N = 256 by identity: None", ""), ("; shear N = 256 by identity: True", ""), ("; shear N = 256 by identity: False", ""))
_cases, _write = t3.cases, t3.write
_real = {}     # (name of version 3, case folder name) -> the study k1*, None if two studies share the name
_used = set()


def cases(sd, study):
    out = []
    names = MAP.get(study, [study])
    for st in names:
        for c in _cases(sd, st):
            _real[(study, os.path.basename(c))] = st if len(names) == 1 else None
            out.append(c)
    return out


def write(out, name, header, recs, colspec, head_rows, body, prov, cmid=None):
    used = set()
    for r in recs:
        st, case = r.get("study"), r.get("case")
        if st in MAP:
            real = _real.get((st, case))
            if real is None:      # two studies under one name: the mesh decides
                n = r.get("N") or r.get("N_f")
                real = [s for s in MAP[st] if ("N256" in s) == (n == 256)][0]
            r["study"] = real
        if r.get("study"):
            used.add(r["study"])
    for old, new in PROV:
        prov = prov.replace(old, new)
    if name == "kinematic_ladders":
        prov = f"Studies: {', '.join(sorted(used))}; file {t3.K}.csv."
    for old, new in sorted(MAP.items(), key=lambda kv: -len(kv[0])):
        if len(new) == 1:
            prov = prov.replace(old, new[0])
    assert "qv" not in prov and "exactShear" not in prov, prov
    _write(out, name, header, recs, colspec, head_rows, body, prov, cmid)


def table_rotation(sd, out):
    m1.ROT_DT_STUDY = "k1RotationDt"
    m1.ROT_DT_BLOCKS = (("k1RotationDt", "the method"),
                        ("k1RotationDtGauss", "Gauss gradient in the departure point"),
                        ("k1RotationDtStandard", "standard boundary data, Gauss gradient"))
    m1.ROT_LADDER = ("k1RotationN72", "k1RotationN102", "k1RotationN144")
    a = m1.table_rotation_dt(sd, out)
    b = m1.table_rotation_ladder(sd, out)
    return a, b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("studies")
    ap.add_argument("out")
    ap.add_argument("--commit", default="")
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t3.cases, t3.write = cases, write
    t3.ME = m1.ME = ME
    if a.commit:
        git_commits = m1.git_commits
        m1.git_commits = lambda metas: git_commits(metas) if git_commits(metas) != "unrecorded" else a.commit
    tables = (("translation_exact", lambda: t3.table_translation_exact(a.studies, a.out)),
              ("rotation", lambda: table_rotation(a.studies, a.out)),
              ("kinematic_ladders", lambda: t3.table_kinematic_ladders(a.studies, a.out)),
              ("static_geometry", lambda: t3.table_static_geometry(a.studies, a.out, "cell", ("k1CurvatureSphere", "k1CurvatureEllipsoid"))),
              ("amr_translation", lambda: t3.table_amr_translation(a.studies, a.out)),
              ("amr_deformation", lambda: t3.table_amr_deformation(a.studies, a.out)))
    for name, fn in tables:
        if a.only and name not in a.only.split(","):
            continue
        try:
            print(f"[k1 tables] {name}: {fn()}")
        except Exception as e:      # a missing study must not stop the other tables
            print(f"[k1 tables] {name}: FAILED {type(e).__name__}: {e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
