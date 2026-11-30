# Distance weights in the ring linear fit: raw tables (executor, 2026-11-30)

Pre-registration: REPORT-kernel.md (commit d314501b). Fit weights |m_j| g_j with g_j = exp(-(d_j/(w L_k))^2); off = ringLinearKernelWidth 0.
Static, exact alpha of the sheared sphere, start B, corrector fixed point (pass 20), L1 |n - n_e| over the interface cells. No verdicts here.

## (a) Overall, pass 20
w = off and plicRDF are the stored values (REPORT-sheared-tables.md, S1); w = 1.5, 1.0, 0.75 from this round. Key-off check at N 64, s = 0 reproduced L1dn 0.00064968125854434852.

| N | s | plicRDF | w = off (stored) | w = 1.5 | w = 1.0 | w = 0.75 |
|---|---|---|---|---|---|---|
| 32 | 0 | 2.0715e-2 | 2.1451e-3 |  (dN , negW , y0 ) |  (dN , negW , y0 ) |  (dN , negW , y0 ) |
| 32 | 1/pi | 6.8494e-2 | 7.7302e-2 |  (dN , negW , y0 ) |  (dN , negW , y0 ) |  (dN , negW , y0 ) |
| 32 | 2/pi | 1.6284e-1 | 1.5254e-1 |  (dN , negW , y0 ) |  (dN , negW , y0 ) |  (dN , negW , y0 ) |
| 32 | 3/pi | 2.3720e-1 | 3.0078e-1 |  (dN , negW , y0 ) |  (dN , negW , y0 ) |  (dN , negW , y0 ) |
| 64 | 0 | 1.2289e-2 | 6.4968e-4 |  (dN , negW , y0 ) |  (dN , negW , y0 ) |  (dN , negW , y0 ) |
| 64 | 1/pi | 2.1416e-2 | 2.1127e-2 |  (dN , negW , y0 ) |  (dN , negW , y0 ) |  (dN , negW , y0 ) |
| 64 | 2/pi | 5.1731e-2 | 5.5723e-2 |  (dN , negW , y0 ) |  (dN , negW , y0 ) |  (dN , negW , y0 ) |
| 64 | 3/pi | 9.6017e-2 | 1.1585e-1 |  (dN , negW , y0 ) |  (dN , negW , y0 ) |  (dN , negW , y0 ) |

dN = last change of n (dNMax) at pass 20; negW = cells with a negative fit weight; y0 = cells with y = 0 by solvability. Stored w = off: dN 1.7e-14, 1.8e-11, 1.7e-2, 9.7e-2 (N 32) and 1.6e-13, 4.2e-11, 9.8e-10, 5.9e-2 (N 64) for s = 0, 1/pi, 2/pi, 3/pi; negW 0, 26, 52, 135 (N 32) and 96, 110, 162, 277 (N 64); y0 none.

## (b) Per bin of kappa h, N 64 (cells, mean error plicRDF, mean error fit, ratio fit/plicRDF)
w = off ratios (identical to the stored per-bin table of REPORT-sheared-tables.md): s = 0: 0.053; s = 1/pi: 0.748, 1.263, 0.926; s = 2/pi: 0.745, 1.156, 1.182, 1.263, 1.173 (bins below); s = 3/pi: see that file.

| s | w | kappa h bin | cells | mean err plicRDF | mean err fit | ratio |
|---|---|---|---|---|---|---|
|  | 1.5 | <0.15 | 1760 | 1.2289e-02 | 6.7660e-04 | 0.055 |
|  | 1.0 | <0.15 | 1760 | 1.2289e-02 | 8.7985e-04 | 0.072 |
|  | 0.75 | <0.15 | 1760 | 1.2289e-02 | 1.4815e-03 | 0.121 |
|  | 1.5 | <0.15 | 1262 | 1.0496e-02 | 6.1139e-03 | 0.582 |
|  | 1.5 | 0.15-0.3 | 509 | 2.9448e-02 | 2.8943e-02 | 0.983 |
|  | 1.5 | 0.3-0.6 | 311 | 5.2581e-02 | 4.0532e-02 | 0.771 |
|  | 1.0 | <0.15 | 1262 | 1.0496e-02 | 4.2393e-03 | 0.404 |
|  | 1.0 | 0.15-0.3 | 509 | 2.9448e-02 | 1.9993e-02 | 0.679 |
|  | 1.0 | 0.3-0.6 | 311 | 5.2581e-02 | 3.1618e-02 | 0.601 |
|  | 0.75 | <0.15 | 1262 | 1.0496e-02 | 2.7302e-03 | 0.260 |
|  | 0.75 | 0.15-0.3 | 509 | 2.9448e-02 | 1.1913e-02 | 0.405 |
|  | 0.75 | 0.3-0.6 | 311 | 5.2581e-02 | 2.3020e-02 | 0.438 |
|  | 1.5 | <0.15 | 2133 | 1.8264e-02 | 9.4135e-03 | 0.515 |
|  | 1.5 | 0.15-0.3 | 363 | 1.1930e-01 | 1.1391e-01 | 0.955 |
|  | 1.5 | 0.3-0.6 | 252 | 1.4487e-01 | 1.5127e-01 | 1.044 |
|  | 1.5 | 0.6-1.2 | 194 | 1.3273e-01 | 1.4687e-01 | 1.107 |
|  | 1.5 | >1.2 | 40 | 2.4356e-01 | 2.5585e-01 | 1.050 |
|  | 1.0 | <0.15 | 2133 | 1.8264e-02 | 5.6098e-03 | 0.307 |
|  | 1.0 | 0.15-0.3 | 363 | 1.1930e-01 | 8.1574e-02 | 0.684 |
|  | 1.0 | 0.3-0.6 | 252 | 1.4487e-01 | 1.2281e-01 | 0.848 |
|  | 1.0 | 0.6-1.2 | 194 | 1.3273e-01 | 1.2414e-01 | 0.935 |
|  | 1.0 | >1.2 | 40 | 2.4356e-01 | 2.4367e-01 | 1.000 |
|  | 0.75 | <0.15 | 2133 | 1.8264e-02 | 3.0146e-03 | 0.165 |
|  | 0.75 | 0.15-0.3 | 363 | 1.1930e-01 | 4.7848e-02 | 0.401 |
|  | 0.75 | 0.3-0.6 | 252 | 1.4487e-01 | 8.7090e-02 | 0.601 |
|  | 0.75 | 0.6-1.2 | 194 | 1.3273e-01 | 9.9729e-02 | 0.751 |
|  | 0.75 | >1.2 | 40 | 2.4356e-01 | 2.6559e-01 | 1.090 |
|  | 1.5 | <0.15 | 3068 | 4.7516e-02 | 5.0257e-02 | 1.058 |
|  | 1.5 | 0.15-0.3 | 317 | 1.9200e-01 | 1.9111e-01 | 0.995 |
|  | 1.5 | 0.3-0.6 | 231 | 2.8126e-01 | 2.8026e-01 | 0.996 |
|  | 1.5 | 0.6-1.2 | 279 | 2.5299e-01 | 2.7054e-01 | 1.069 |
|  | 1.5 | >1.2 | 121 | 3.5872e-01 | 4.1132e-01 | 1.147 |
|  | 1.0 | <0.15 | 3068 | 4.7516e-02 | 4.3726e-02 | 0.920 |
|  | 1.0 | 0.15-0.3 | 317 | 1.9200e-01 | 1.5750e-01 | 0.820 |
|  | 1.0 | 0.3-0.6 | 231 | 2.8126e-01 | 2.6087e-01 | 0.927 |
|  | 1.0 | 0.6-1.2 | 279 | 2.5299e-01 | 2.4932e-01 | 0.986 |
|  | 1.0 | >1.2 | 121 | 3.5872e-01 | 4.1050e-01 | 1.144 |
|  | 0.75 | <0.15 | 3068 | 4.7516e-02 | 3.5955e-02 | 0.757 |
|  | 0.75 | 0.15-0.3 | 317 | 1.9200e-01 | 1.1929e-01 | 0.621 |
|  | 0.75 | 0.3-0.6 | 231 | 2.8126e-01 | 2.1183e-01 | 0.753 |
|  | 0.75 | 0.6-1.2 | 279 | 2.5299e-01 | 2.2392e-01 | 0.885 |
|  | 0.75 | >1.2 | 121 | 3.5872e-01 | 4.3688e-01 | 1.218 |

## Jobs, binaries, deviations
- Build 57786967 compiled only the test application (sh_build.sbatch builds no library); run job 57787381 therefore ran the old libleiaDavof.so (the key absent, all w identical to off). Discarded. Library rebuilt in 57787656 (sk_build.sbatch = sh_build.sbatch plus wmake src/davof): libleiaDavof.so sha256 prefix bb96118b0a7c51be, davofTestCorrector a4d2c8e0ce3bf60b.
- Key-off check on the rebuilt library: job 57787667 (L1dn 0.00064968125854434852; construction message 'davof: ringLinear kernel width 0 (off)'). Run job 57787767 (all numbers above). Code commit cfef77c5.
- The key weights |m_j| in W, the weighted mean of q, C and the final sum, and the weighted msum that fixes the frame (nbar); g = 1 exactly when off.
- At N 64 s = 3/pi and N 32 s >= 2/pi the last change of n is not at round-off in some rows (dN column); the tables are of the pass-20 state as it is.
- Per-bin tables join the cells present in both the stored plicRDF dump (dump_K/cellErr_plicRDF_p2.csv) and the new pass-20 dump.