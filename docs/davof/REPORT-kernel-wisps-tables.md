# Wisp-cell classification of the rows PLIC, K10, K10a: tables (executor, 2026-11-30)

Pre-registration: REPORT-kernel-wisps.md. No verdicts here. Source runs: kbound/<case>/<row> of the bounds round (fb070bd1), decomposed, written at T/4, T/2, 3T/4, T. Alpha fields reconstructed with `reconstructPar -fields '(alpha.water areaNormalDavof.water)'` in kwisp/<case>/<row> (system copied, constant and processor* symbolic links to the source run). Classes as pre-registered: sharp: min(alpha, 1 - alpha) >= 1e-2; wisp: otherwise, with 1e-8 < alpha < 1 - 1e-8; attached: a face neighbour (internal faces only) is sharp; detached: none is. Liquid-poor: wisp with alpha < 1e-2; liquid-rich: wisp with alpha > 1 - 1e-2. The detached-poor liquid volume is sum(alpha V) over detached liquid-poor wisp cells divided by sum(alpha V) of all cells, V from `postProcess -func writeCellVolumes` (the real cell volumes, also on the perturbed and 2D meshes; written by the function into the first time directory of each reconstructed run).

Fields in the time directories of the source runs (processorN/<t>): alpha.water, areaNormalDavof.water, pPlane.water, planeAreaDefect.water, planeVolDefect.water, sliverFlag.water, U, phi, alphaf.water (alphaf, phi, U at 0 only for some; as listed for K10a on M2_S3_pert_N64 at 0.75). Time 0 skipped. Times written: 0.75, 1.5, 2.25, 3 on the shear3D and deformation3D cases (T = 3), 2.0012, 3.9994, 6.0006, 7.9988 on shear2D (T = 8).

### S3_N64_co0.5

| row | t | n_all | n_sharp | n_wisp_attached | n_wisp_detached | wisp liquid-poor | wisp liquid-rich | detached-poor liquid volume / total liquid | min alpha | max alpha - 1 |
|---|---|---|---|---|---|---|---|---|---|---|
| PLIC | 0.75 | 3159 | 2530 | 629 | 0 | 394 | 235 | 0.000e+00 | -6.388e-07 | 4.441e-16 |
| PLIC | 1.5 | 3934 | 3181 | 753 | 0 | 473 | 280 | 0.000e+00 | -3.150e-07 | 0.000e+00 |
| PLIC | 2.2499999999 | 3150 | 2456 | 694 | 0 | 415 | 279 | 0.000e+00 | -2.539e-05 | 3.425e-09 |
| PLIC | 2.9999999998 | 1877 | 1393 | 476 | 8 | 263 | 221 | 0.000e+00 | -6.682e-06 | 1.870e-08 |
| K10 | 0.75 | 31731 | 2524 | 3098 | 26109 | 26718 | 2489 | 1.577e-05 | -4.278e-05 | 2.220e-16 |
| K10 | 1.5 | 47133 | 3169 | 4021 | 39943 | 41759 | 2205 | 1.420e-05 | -5.914e-06 | 5.995e-15 |
| K10 | 2.2499999999 | 65592 | 2456 | 3398 | 59738 | 60602 | 2534 | 1.737e-05 | -1.181e-05 | 4.441e-16 |
| K10 | 2.9999999998 | 79698 | 1385 | 1602 | 76711 | 75462 | 2851 | 6.081e-05 | -1.872e-05 | 1.039e-05 |
| K10a | 0.75 | 3153 | 2520 | 633 | 0 | 392 | 241 | 0.000e+00 | -1.764e-06 | 1.934e-11 |
| K10a | 1.5 | 3946 | 3168 | 776 | 2 | 500 | 278 | 1.133e-09 | -4.093e-07 | 0.000e+00 |
| K10a | 2.2499999999 | 3152 | 2457 | 695 | 0 | 417 | 278 | 0.000e+00 | -6.086e-06 | 5.958e-10 |
| K10a | 2.9999999998 | 1867 | 1383 | 477 | 7 | 270 | 214 | 0.000e+00 | -9.527e-06 | 8.193e-08 |

### M2_S3_pert_N64

| row | t | n_all | n_sharp | n_wisp_attached | n_wisp_detached | wisp liquid-poor | wisp liquid-rich | detached-poor liquid volume / total liquid | min alpha | max alpha - 1 |
|---|---|---|---|---|---|---|---|---|---|---|
| PLIC | 0.75 | 3417 | 2559 | 828 | 30 | 445 | 413 | 1.535e-07 | -1.286e-07 | 3.271e-03 |
| PLIC | 1.5 | 4157 | 3190 | 952 | 15 | 500 | 467 | 0.000e+00 | -3.595e-08 | 1.951e-03 |
| PLIC | 2.2499999999 | 3370 | 2473 | 844 | 53 | 455 | 442 | 5.093e-11 | -1.944e-07 | 7.301e-04 |
| PLIC | 2.9999999998 | 2138 | 1408 | 586 | 144 | 332 | 398 | 1.131e-09 | -3.374e-06 | 8.379e-04 |
| K10 | 0.75 | 34973 | 2558 | 2407 | 30008 | 31040 | 1375 | 8.807e-05 | -9.749e-06 | 3.496e-03 |
| K10 | 1.5 | 56031 | 3199 | 3415 | 49417 | 51418 | 1414 | 6.752e-05 | -2.110e-06 | 2.036e-03 |
| K10 | 2.2499999999 | 81398 | 2474 | 3011 | 75913 | 77155 | 1769 | 8.130e-05 | -8.405e-07 | 8.011e-04 |
| K10 | 2.9999999998 | 102199 | 1393 | 1435 | 99371 | 98847 | 1959 | 2.551e-04 | -4.679e-04 | 9.655e-04 |
| K10a | 0.75 | 5773 | 2564 | 797 | 2412 | 2865 | 344 | 1.240e-05 | -8.577e-04 | 3.083e-03 |
| K10a | 1.5 | 16923 | 3189 | 874 | 12860 | 13381 | 353 | 9.000e-06 | -1.585e-06 | 2.071e-03 |
| K10a | 2.2499999999 | 15545 | 2473 | 896 | 12176 | 12679 | 393 | 9.341e-06 | -6.366e-05 | 1.451e-03 |
| K10a | 2.9999999998 | 12836 | 1396 | 599 | 10841 | 11116 | 324 | 1.859e-05 | -5.843e-05 | 1.097e-02 |

### D_N64

| row | t | n_all | n_sharp | n_wisp_attached | n_wisp_detached | wisp liquid-poor | wisp liquid-rich | detached-poor liquid volume / total liquid | min alpha | max alpha - 1 |
|---|---|---|---|---|---|---|---|---|---|---|
| PLIC | 0.75 | 4370 | 3366 | 1004 | 0 | 571 | 433 | 0.000e+00 | -2.126e-08 | 2.220e-16 |
| PLIC | 1.5 | 6279 | 4727 | 1552 | 0 | 1148 | 404 | 0.000e+00 | -7.468e-08 | 0.000e+00 |
| PLIC | 2.25 | 4604 | 3569 | 1035 | 0 | 663 | 372 | 0.000e+00 | -9.011e-09 | 1.136e-05 |
| PLIC | 3 | 2755 | 1997 | 733 | 25 | 485 | 273 | 8.332e-07 | -1.335e-08 | 7.908e-10 |
| K10 | 0.75 | 31643 | 3359 | 3494 | 24790 | 26213 | 2071 | 1.240e-05 | -1.128e-05 | 0.000e+00 |
| K10 | 1.5 | 48785 | 4891 | 4819 | 39075 | 42296 | 1598 | 9.781e-06 | -1.342e-06 | 0.000e+00 |
| K10 | 2.25 | 75299 | 3527 | 4322 | 67450 | 69757 | 2015 | 5.685e-05 | -4.603e-07 | 2.665e-15 |
| K10 | 3 | 133400 | 1890 | 2288 | 129222 | 128851 | 2659 | 3.368e-04 | -1.560e-04 | 1.826e-04 |
| K10a | 0.75 | 4382 | 3361 | 1021 | 0 | 579 | 442 | 0.000e+00 | -3.084e-11 | 0.000e+00 |
| K10a | 1.5 | 6724 | 4848 | 1656 | 220 | 1536 | 340 | 2.491e-07 | -7.992e-10 | 0.000e+00 |
| K10a | 2.25 | 10177 | 3550 | 1099 | 5528 | 6270 | 357 | 1.815e-05 | -1.147e-04 | 2.220e-16 |
| K10a | 3 | 38894 | 1877 | 783 | 36234 | 36780 | 237 | 3.313e-04 | -1.504e-03 | 2.220e-16 |

### M1_2D_N128

| row | t | n_all | n_sharp | n_wisp_attached | n_wisp_detached | wisp liquid-poor | wisp liquid-rich | detached-poor liquid volume / total liquid | min alpha | max alpha - 1 |
|---|---|---|---|---|---|---|---|---|---|---|
| PLIC | 2.0012019229 | 722 | 639 | 83 | 0 | 46 | 37 | 0.000e+00 | -8.998e-08 | 2.220e-16 |
| PLIC | 3.99939903805 | 984 | 854 | 130 | 0 | 57 | 73 | 0.000e+00 | -5.361e-08 | 0.000e+00 |
| PLIC | 6.000600960924 | 765 | 640 | 123 | 2 | 64 | 61 | 2.357e-06 | -2.189e-08 | 0.000e+00 |
| PLIC | 7.9987980761043 | 183 | 150 | 33 | 0 | 16 | 17 | 0.000e+00 | -1.457e-07 | 4.950e-08 |
| K10 | 2.0012019229 | 6299 | 638 | 735 | 4926 | 4823 | 838 | 2.774e-05 | -2.711e-20 | 0.000e+00 |
| K10 | 3.99939903805 | 8338 | 864 | 1026 | 6448 | 6784 | 690 | 1.984e-05 | 6.357e-125 | 0.000e+00 |
| K10 | 6.000600960924 | 11246 | 640 | 962 | 9644 | 9777 | 829 | 3.448e-05 | 0.000e+00 | 0.000e+00 |
| K10 | 7.9987980761043 | 13358 | 139 | 214 | 13005 | 12130 | 1089 | 9.744e-05 | -1.694e-21 | 0.000e+00 |
| K10a | 2.0012019229 | 722 | 639 | 83 | 0 | 42 | 41 | 0.000e+00 | -1.314e-07 | 0.000e+00 |
| K10a | 3.99939903805 | 998 | 874 | 124 | 0 | 68 | 56 | 0.000e+00 | -5.984e-08 | 0.000e+00 |
| K10a | 6.000600960924 | 1034 | 641 | 107 | 286 | 351 | 42 | 9.737e-05 | -3.839e-07 | 0.000e+00 |
| K10a | 7.9987980761043 | 1090 | 175 | 57 | 858 | 887 | 28 | 1.834e-04 | -3.588e-05 | 1.672e-07 |

### Check: n_all at the last time against the bounds table

| case | row | n_all (this analysis) | table, cells alpha in (1e-8,1-1e-8) at end | equal |
|---|---|---|---|---|
| S3_N64_co0.5 | PLIC | 1877 | 1877 | yes |
| S3_N64_co0.5 | K10 | 79698 | 79698 | yes |
| S3_N64_co0.5 | K10a | 1867 | 1867 | yes |
| M2_S3_pert_N64 | PLIC | 2138 | 2138 | yes |
| M2_S3_pert_N64 | K10 | 102199 | 102199 | yes |
| M2_S3_pert_N64 | K10a | 12836 | 12836 | yes |
| D_N64 | PLIC | 2755 | 2755 | yes |
| D_N64 | K10 | 133400 | 133400 | yes |
| D_N64 | K10a | 38894 | 38894 | yes |
| M1_2D_N128 | PLIC | 183 | 183 | yes |
| M1_2D_N128 | K10 | 13358 | 13358 | yes |
| M1_2D_N128 | K10a | 1090 | 1090 | yes |

Job 57791031 (reconstruction and cell volumes; its Python step failed: the volume field was looked up in 0/V, but the function wrote it into the first reconstructed time directory) and job 57791222 (Python step only, tables above).

Deviations: (1) the failed Python step of the first job and the rerun as job 57791222; (2) the polyhedral case M3_S3_poly_N64 was not analysed (not in the task); (3) pure Python without numpy (numpy not in the environment).
