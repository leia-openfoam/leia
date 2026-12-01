# Ranks study with the face-fraction corrector: G6x, G6xc1, G6xc3 on 1, 2, 4, 8 ranks (xc_tab.py, /work/scratch/tm83tomy/davof/agents/iterlin/roundK3/)

Jobs: M1_2D_N64 57812679, D_N32 57812680.
Binaries (md5, first 8 characters): libleiaDavof.so 405c9bae, davofAdvectorFoam ff0180aa. Date: 2026-12-01. Branch davof-iso-locate.
Rows: G6xc1 = G6x with faceFractionCorrector mean, correctorIterations 1; G6xc3 = same with correctorIterations 3 (correctorTolerance, correctorLog not set: defaults 1e-12, false).

## Rows

| case | row | NP | status | E_shape | E_mass | min alpha | max alpha - 1 | planes at end | L1 abs(n-n_e) end | ExecutionTime s |
|---|---|---|---|---|---|---|---|---|---|---|
| M1_2D_N64 | G6x (roundK) | 1 | completed (last step t=7.9988, T=8) | 0.0001576196448491379 | 3.68629e-18 | -4.26905e-17 | 4.44089e-16 | 105 | 0.34527 | 2.09 |
| M1_2D_N64 | G6x (roundK) | 2 | completed (last step t=7.9988, T=8) | 0.0001513063110506661 | 1.0842e-18 | -8.54622e-17 | 4.44089e-16 | 107 | 0.368083 | 1.46 |
| M1_2D_N64 | G6x (roundK) | 4 | completed (last step t=7.9988, T=8) | 0.00022047161520095227 | 6.50521e-19 | -8.54351e-17 | 4.44089e-16 | 119 | 0.46144 | 1.03 |
| M1_2D_N64 | G6x (roundK) | 8 | completed (last step t=7.9988, T=8) | 0.00016161650097258926 | 1.30104e-18 | -4.26091e-17 | 2.22045e-16 | 111 | 0.370425 | 1.04 |
| M1_2D_N64 | G6xc1 | 1 | completed (last step t=7.9988, T=8) | 8.449160589789265e-05 | 3.03577e-18 | -8.54351e-17 | 4.44089e-16 | 91 | 0.175453 | 3.28 |
| M1_2D_N64 | G6xc1 | 2 | completed (last step t=7.9988, T=8) | 9.367058599480211e-05 | 1.0842e-18 | -4.29344e-17 | 4.44089e-16 | 92 | 0.156019 | 2.31 |
| M1_2D_N64 | G6xc1 | 4 | completed (last step t=7.9988, T=8) | 0.00011543158040550045 | 1.73472e-18 | -4.27565e-17 | 4.44089e-16 | 112 | 0.31233 | 1.81 |
| M1_2D_N64 | G6xc1 | 8 | completed (last step t=7.9988, T=8) | 0.00012009644988659744 | 2.1684e-19 | -4.2826e-17 | 2.22045e-16 | 110 | 0.361167 | 1.66 |
| M1_2D_N64 | G6xc3 | 1 | completed (last step t=7.9988, T=8) | 0.0001400320003475382 | 8.67362e-19 | -4.2704e-17 | 4.44089e-16 | 112 | 0.388022 | 5.52 |
| M1_2D_N64 | G6xc3 | 2 | completed (last step t=7.9988, T=8) | 0.00014380838505675207 | 8.67362e-19 | -8.5469e-17 | 2.22045e-16 | 105 | 0.331238 | 3.88 |
| M1_2D_N64 | G6xc3 | 4 | completed (last step t=7.9988, T=8) | 0.0001444154867937634 | 1.0842e-18 | -4.27447e-17 | 4.44089e-16 | 106 | 0.342725 | 3.02 |
| M1_2D_N64 | G6xc3 | 8 | completed (last step t=7.9988, T=8) | 0.00014400028775485863 | 4.33681e-19 | -4.28209e-17 | 2.22045e-16 | 109 | 0.364944 | 2.88 |
| M1_2D_N64 | PLIC6 (roundK, reference) | 1 | completed (last step t=7.9988, T=8) | 0.0002092749387808824 | 1.95156e-18 | -8.55436e-17 | 4.44089e-16 | 109 | 0.343184 | 5.09 |
| M1_2D_N64 | PLIC6 (roundK, reference) | 8 | completed (last step t=7.9988, T=8) | 0.00020927493878295693 | 1.30104e-18 | -4.33681e-17 | 2.22045e-16 | 109 | 0.343184 | 2.17 |
| D_N32 | G6x (roundK) | 1 | completed | 0.00760700704545377 | 2.48065e-16 | -2.2958e-17 | 4.44089e-16 | 862 | 0.769882 | 10.23 |
| D_N32 | G6x (roundK) | 2 | completed | 0.007696575937708205 | 1.38778e-16 | -2.22024e-17 | 4.44089e-16 | 889 | 0.782104 | 6 |
| D_N32 | G6x (roundK) | 4 | completed | 0.007573474177002201 | 8.67362e-18 | -3.30411e-17 | 4.44089e-16 | 872 | 0.774587 | 3.96 |
| D_N32 | G6x (roundK) | 8 | completed | 0.007599184805208733 | 1.04083e-17 | -2.58838e-10 | 4.44089e-16 | 855 | 0.762421 | 2.72 |
| D_N32 | G6xc1 | 1 | completed | 0.00751672970324111 | 3.34802e-16 | -2.25514e-17 | 4.44089e-16 | 877 | 0.772395 | 11.74 |
| D_N32 | G6xc1 | 2 | completed | 0.007537584376185817 | 2.09902e-16 | -2.22261e-17 | 4.44089e-16 | 908 | 0.766237 | 7.32 |
| D_N32 | G6xc1 | 4 | completed | 0.007513608270424736 | 0 | -7.90141e-14 | 4.44089e-16 | 872 | 0.775288 | 5.16 |
| D_N32 | G6xc1 | 8 | completed | 0.00753094313457219 | 3.46945e-18 | -2.21652e-17 | 4.44089e-16 | 866 | 0.748789 | 3.78 |
| D_N32 | G6xc3 | 1 | completed | 0.007536017653483324 | 4.4062e-16 | -2.21906e-17 | 4.44089e-16 | 885 | 0.781265 | 16.09 |
| D_N32 | G6xc3 | 2 | completed | 0.007552437082838243 | 1.73472e-16 | -4.42354e-17 | 4.44089e-16 | 910 | 0.78878 | 10.92 |
| D_N32 | G6xc3 | 4 | completed | 0.0075429835748605165 | 1.73472e-18 | -8.84709e-17 | 4.44089e-16 | 895 | 0.769814 | 8.08 |
| D_N32 | G6xc3 | 8 | completed | 0.007537029171818015 | 1.73472e-18 | -2.25514e-17 | 4.44089e-16 | 896 | 0.787028 | 6.04 |
| D_N32 | PLIC6 (roundK, reference) | 1 | completed | 0.0077651560199229275 | 4.54498e-16 | -2.19415e-17 | 4.44089e-16 | 746 | 0.692356 | 13.75 |
| D_N32 | PLIC6 (roundK, reference) | 8 | completed | 0.007765156019905977 | 4.68375e-17 | -2.22126e-17 | 4.44089e-16 | 746 | 0.692356 | 4.88 |

## Spread over the four rank counts

| case | row | (max-min)/mean E_shape over NP 1,2,4,8 | max-min planes |
|---|---|---|---|
| M1_2D_N64 | G6x (roundK) | 0.40037 | 14 |
| M1_2D_N64 | G6xc1 | 0.344266 | 21 |
| M1_2D_N64 | G6xc3 | 0.03064 | 7 |
| D_N32 | G6x (roundK) | 0.0161571 | 34 |
| D_N32 | G6xc1 | 0.00318631 | 42 |
| D_N32 | G6xc3 | 0.00217703 | 25 |
