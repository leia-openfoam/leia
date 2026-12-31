# Prose of `ms.tex` that the kinematic and static results with ONE configuration touch

Record: `STATUS.md` section 11.56. Tables and figure: `data/tables-v2/`, `data/figures-v2/` (see `data/tables-v2/README.md`).
The line numbers are those of `ms.tex` at commit 89ad42e2 (the version for arXiv, tag `sl-amr-arxiv-v1.1`); each entry
quotes the start of its sentence, because the lines move. This campaign did not edit `ms.tex`.

The one configuration of the kinematic solver: no velocity extension, `pointValue`,
`cubicLatticeWallTensorInteriorStart`, `taylorCellGradient`, `detrixheAslam`, the quadratic initial level set; on an
adapted mesh the band `interfaceStencilAndWallsTravel` with 5 guard layers and the transfer
`quadraticFitInteriorExtended`.

## 1. Numbers in the prose that change

| line | sentence (start) | old | new | source |
|---|---|---|---|---|
| 2265 | "cells surround the seed in $9$ of $1048$ mesh updates for $N_f = 64$ and in $32$ of $2055$ for $N_f = 128$" | 9 of 1048; 32 of 2055 | 8 of 832; 32 of 2021 | logs of `k1AmrDeformation`, line `slInterfaceStencilRefinementBand: seed cells below the finest level ..., complete finest layers ...`, without the two computations of the initial refinement (STATUS 11.56 item 7) |
| 2266 | "cells below the finest level in $3$ and $2$ of them" | 3 and 2 | 2 and 2 | the same log lines |
| table `amr_translation` (block, not prose) | volume error of the adapted mesh at $N_f = 64$ | $7.84\times10^{-10}$ | $7.50\times10^{-10}$ | `tables-v2/amr_translation.csv`; the sentence "the volume error stays below $10^{-8}$" (line 2247) stays true |

The count of the computations of the band falls from 1048 and 2055 to 832 and 2021, because the band of the one
configuration (`interfaceStencilAndWallsTravel`) is computed again only when the interface can have left its travel
layer or the number of cells changed; the old runs computed it in every step. The word "mesh updates" in the
sentence then means "computations of the band".

## 2. Numbers in the prose that were checked and do NOT change

Every block below was regenerated from the studies `k1*` and compared with the present block by `diff` (first line
excluded): identical in every printed digit.

- Static sphere and ellipsoid (`static_sphere`, `static_ellipsoid`): all entries; "orders between $1.6$ and $3.7$" in the
  conclusions (line 2720) agrees with the orders of the block (2.46, 2.29, 1.81 in $L_1$; 3.67, 2.60, 1.56 in $L_2$).
- Exact translation (line 2035): "below $10^{-9}$" holds (largest value $9.1\times10^{-10}\,h$, the $L_2$ error in the
  wall cells at $N = 64$); "$h\,E^{L_1}$ is $7\times10^{-12}$ on both meshes" holds ($7.3\times10^{-12}$ and
  $7.0\times10^{-12}$).
- Rotation, time-step table of the method and ladder (lines 2055 to 2060): "$2.00$ in both sets of cells", "$2.0$ in the
  interface cells and $2.1$ in the wall cells" hold.
- Shear and deformation flow, $N \in (32, 64, 128)$: the runs `k1Shear` and `k1Deformation` are bit-identical to the
  runs of 2026-12-29 with the same configuration, which the present table equals in every printed digit; the rows with
  $\Co = 0.3$ of `kinematic_cfl` and every number of its paragraph are those runs.
- Adapted translation (line 2246): "in every printed digit", "$22\,\%$ and $8\,\%$ of its cells" hold.
- Adapted deformation (line 2260): "within $3.5\,\%$", "larger by $1.4\,\%$ at $N_f = 64$ and by $11\,\%$ at
  $N_f = 128$" hold (ratios 0.992, 1.035; 1.014, 1.114); "the adapted mesh is also slower than the uniform mesh"
  (line 2263) holds (461 s against 51 s at $N_f = 64$, 4124 s against 705 s at $N_f = 128$, 16 processes each).
- Caption of the adapted tables (line 2270): "16 processes" holds for the new runs.
- Figure of the interfaces: the same picture (919 of 3.45 million pixels differ); its caption stays.

## 3. Sentences that describe a configuration which the tables no longer use

| line | sentence (start) | why it no longer holds | proposal |
|---|---|---|---|
| 2178 to 2181 (caption of `tab:kinematic-ladders`) | "At $N = 256$, the shear flow uses the implementation of the wall treatment for prescribed inflow values only. On $N \in (32, 64, 128)$, both implementations give equal values in every column of the output except one entry of a maximum norm, which differs by $6\times10^{-12}$ relative." | In `tables-v2` every row of the table, $N = 256$ included, is a run of the one class `cubicLatticeWallTensorInteriorStart` (`k1ShearN256`, `k1DeformationN256`). | Delete both sentences when the block of `tables-v2` replaces the present one. |
| 2756 (data availability) | "... \path{make_sl_amr_v3_tables.py}, \path{make_sl_amr_v4_tables.py}, ..." | The kinematic blocks of `tables-v2` come from other scripts. | Add `make_one_configuration_kinematic_configs.py` (configuration files), `make_sl_amr_k1_tables.py` and `make_sl_amr_k1_blocks.py` (tables). |

## 4. Open when this list was written

- `kinematic_ladders`, rows $N = 256$: the two runs are computing (STATUS 11.56). The present entries are shear
  $9.53\times10^{-3}$, $1.21\times10^{-4}$, $1.91\times10^{-5}$ and deformation $9.35\times10^{-2}$,
  $1.75\times10^{-2}$, $9.64\times10^{-3}$ with their orders; this list is updated when the runs are read.
- On hold by decision of the supervisor (the pre-print shows the method only): the two variant blocks of the time-step
  table of the rotation and the rows without coarsening of the adapted tables. Their studies (`k1RotationDtGauss`,
  `k1RotationDtStandard`, `k1AmrTranslationNoCoarsening`, `k1AmrDeformationNoCoarsening`) have configuration files
  and did not run.
