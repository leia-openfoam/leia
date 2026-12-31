# tables-v2: the kinematic and static blocks of the pre-print with ONE configuration

Record: `STATUS.md` section 11.56. These files do NOT replace `data/tables/` until the main session says so; `ms.tex`
is not synchronized with them.

| file | source | state |
|---|---|---|
| `static_geometry.{csv,tex}`, `static_sphere.tex`, `static_ellipsoid.tex`, `static_split.csv` | studies `k1CurvatureSphere`, `k1CurvatureEllipsoid` | regenerated; every printed digit equals the present block |
| `translation_exact.{csv,tex}` | `k1TranslationExactSerial`, `k1TranslationExactNp4` | regenerated; equal |
| `rotation_dt.{csv,tex}` | `k1RotationDt` (the method only) | regenerated; equal |
| `rotation_ladder.{csv,tex}` | `k1RotationN72`, `N102`, `N144` | regenerated; equal |
| `amr_translation.{csv,tex}` | `k1AmrTranslationUniform`, `k1AmrTranslation` | regenerated; one entry differs (volume error at N_f = 64: 7.50e-10 for 7.84e-10) |
| `amr_deformation.{csv,tex}` | `k1Deformation`, `k1AmrDeformation` | regenerated; equal |
| `kinematic_ladders.{csv,tex}` | `k1Shear`, `k1ShearN256`, `k1Deformation`, `k1DeformationN256` | written when the two runs at N = 256 are done |
| `kinematic_cfl.tex` | `dfmShear`, `dfmDeformation`, `cfl*` (2026-12-29) | COPIED from `data/tables/`: these studies have the one configuration already |
| `wall_symbol.{csv,tex}` | a symbol computed with sympy, no run | COPIED from `data/tables/` |

Scripts: `workflow/scripts/make_one_configuration_kinematic_configs.py` (the studies), `make_sl_amr_k1_tables.py`
(the CSV files and the blocks in the form of version 3, on the machine of the runs), `make_sl_amr_k1_blocks.py` (the
blocks in the form of the arXiv version: the method only, one table for each static interface),
`k1_psi_error.sh`, `k1_identity_check.py`. The figure of the interfaces is in `data/figures-v2/`.
