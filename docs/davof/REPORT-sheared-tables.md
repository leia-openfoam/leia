# Static normals on the exact sheared interface; error histories; estimators on transported alpha: raw tables

Pre-registration: REPORT-sheared.md (42e7295a, pushed 2026-11-30 14:31). Tool: davofTestCorrector (15f259aa), options
-sheared, -shearedWrite, -exactS, -faceInterp, -alphaExactTime, -leafDiv; binaries libleiaDavof 84041d9ba17555a9,
davofTestCorrector 76af54902f2c3471. Scored jobs 57785510 (S1 N 64), 57785511 (S1 N 32), 57785512 (S2, S3),
57786491 (per-cell analysis), all deflt_short, 8 threads. The first executor built and verified the tool and
stalled; the scored jobs were written and submitted by the main session (scripts sheared/sc_*.sh in the workspace).

Disclosure: the tool check of the executor (job 57779258, "smoke", not scored) had already printed the rows
for s = 0 and s = 3/pi at N 64 before the scored jobs; the main session saw them. PS1b's clause on s = 3/pi and
PS1c were therefore known when S1 was scored; s = 1/pi and 2/pi, N 32, S2 and S3 were not.

## Verification of the tool (executor, jobs 57777461, 57777795/96, 57778006/07, 57779162)
- Exact alpha by subdivision, s = 0, N 64, against the exact sphere state: max difference 3.3e-5 (leaf h/16),
  1.1e-5 (h/32), 2.1e-6 (h/128 against h/64); volume against 4/3 pi R^3: 1.1e-5, 2.6e-6, 6.6e-7, 1.7e-7
  relative for leaf h/16, 32, 64, 128 (second order in the leaf size).
- s = 3/pi, N 64: volume 8.2e-5 (h/16), 2.0e-5 (h/32) relative; h/16 against h/32: max |d alpha| 1.5e-3,
  L1 9.0e-7. The pre-registered stop (relative volume difference above 1e-6) is exceeded; the executor
  recorded the second-order convergence instead. The alpha error is two orders below the normal errors scored.
- Volume of the scored states (leaf h/32), relative: N 64: 4.3e-6 (1/pi), 1.0e-5 (2/pi), 2.0e-5 (3/pi);
  N 32: 1.1e-5, 1.7e-5, 4.0e-5, 8.2e-5 (s = 0, 1/pi, 2/pi, 3/pi).

## S1: static normals on exact alpha, L1 |n - n_e| (Linf), interface cells
plicRDF: second evaluation ("pass 2"). ringLinear: start B (face fractions induced by the ring-normal planes
from linearly interpolated alpha_f), pass 1 and pass 20.

| N | s | cells | plicRDF | ringArea p20 | ringLinear p1 | ringLinear p20 | p20 / plicRDF | last change of n (p20) |
|---|---|---|---|---|---|---|---|---|
| 32 | 0 | 416 | 2.0715e-2 (0.072) | 3.1620e-2 | 2.6933e-3 | 2.1451e-3 (0.0039) | 0.104 | 1.7e-14 |
| 32 | 1/pi | 520 | 6.8494e-2 (0.46) | 9.5034e-2 | 7.7652e-2 | 7.7302e-2 (0.73) | 1.129 | 1.8e-11 |
| 32 | 2/pi | 740 | 1.6284e-1 (1.04) | 2.7884e-1 | 1.6109e-1 | 1.5254e-1 (1.62) | 0.937 | 1.7e-2 |
| 32 | 3/pi | 998 | 2.3720e-1 (1.48) | 4.7678e-1 | 3.2947e-1 | 3.0078e-1 (1.99) | 1.268 | 9.7e-2 |
| 64 | 0 | 1760 | 1.2289e-2 (0.044) | 1.7668e-2 | 7.7485e-4 | 6.4968e-4 (0.0025) | 0.053 | 1.6e-13 |
| 64 | 1/pi | 2082 | 2.1416e-2 (0.25) | 3.2647e-2 | 2.1095e-2 | 2.1127e-2 (0.26) | 0.987 | 4.2e-11 |
| 64 | 2/pi | 2982 | 5.1731e-2 (0.69) | 8.1348e-2 | 5.6564e-2 | 5.5723e-2 (0.89) | 1.077 | 9.8e-10 |
| 64 | 3/pi | 4016 | 9.6017e-2 (1.29) | 1.7306e-1 | 1.2716e-1 | 1.1585e-1 (2.00) | 1.207 | 5.9e-2 |

Cells with n.n_e < 0 (plicRDF / ringLinear p20): N 32: 0/0, 0/0, 0/3, 1/45; N 64: 0/0, 0/0, 0/0, 0/72.
Negative-weight cells of ringLinear p20: N 32: 0, 26, 52, 135; N 64: 96, 110, 162, 277. y = 0: none.
Order N 32 to 64: plicRDF 0.75, 1.68, 1.65, 1.30; ringLinear p20 1.72, 1.87, 1.45, 1.38 (s = 0, 1/pi, 2/pi, 3/pi).

## Per-cell analysis, N 64: mean |n - n_e| in bins of kappa h (kappa: the largest one-cell difference quotient of the exact normal in the two tangent directions)

| state | kappa h | cells | share | plicRDF | ringLinear p20 | ratio |
|---|---|---|---|---|---|---|
| exact, s = 0 | < 0.15 | 1760 | 1.000 | 1.229e-2 | 6.497e-4 | 0.053 |
| exact, s = 1/pi | < 0.15 | 1262 | 0.606 | 1.050e-2 | 7.852e-3 | 0.748 |
| | 0.15 - 0.3 | 509 | 0.244 | 2.945e-2 | 3.721e-2 | 1.263 |
| | 0.3 - 0.6 | 311 | 0.149 | 5.258e-2 | 4.868e-2 | 0.926 |
| exact, s = 2/pi | < 0.15 | 2133 | 0.715 | 1.826e-2 | 1.361e-2 | 0.745 |
| | 0.15 - 0.3 | 363 | 0.122 | 1.193e-1 | 1.379e-1 | 1.156 |
| | 0.3 - 0.6 | 252 | 0.085 | 1.449e-1 | 1.712e-1 | 1.182 |
| | 0.6 - 1.2 | 194 | 0.065 | 1.327e-1 | 1.677e-1 | 1.263 |
| | > 1.2 | 40 | 0.013 | 2.436e-1 | 2.857e-1 | 1.173 |
| exact, s = 3/pi | < 0.15 | 3068 | 0.764 | 4.752e-2 | 6.216e-2 | 1.308 |
| | 0.15 - 0.3 | 317 | 0.079 | 1.920e-1 | 2.035e-1 | 1.060 |
| | 0.3 - 0.6 | 231 | 0.058 | 2.813e-1 | 3.188e-1 | 1.133 |
| | 0.6 - 1.2 | 279 | 0.069 | 2.530e-1 | 2.921e-1 | 1.155 |
| | > 1.2 | 121 | 0.030 | 3.587e-1 | 4.541e-1 | 1.266 |
| PLIC run, T = 1, t = T/2 | < 0.15 | 1280 | 0.610 | 1.134e-2 | 7.947e-3 | 0.701 |
| | 0.15 - 0.3 | 507 | 0.242 | 3.619e-2 | 4.530e-2 | 1.252 |
| | 0.3 - 0.6 | 311 | 0.148 | 5.693e-2 | 5.670e-2 | 0.996 |
| LIN1 run, T = 1, t = T/2 | < 0.15 | 1284 | 0.610 | 1.127e-2 | 8.128e-3 | 0.721 |
| | 0.15 - 0.3 | 510 | 0.242 | 4.184e-2 | 5.286e-2 | 1.263 |
| | 0.3 - 0.6 | 312 | 0.148 | 5.820e-2 | 5.947e-2 | 1.022 |
| PLIC run, T = 3, t = T/2 | < 0.15 | 3243 | 0.824 | 1.048e-1 | 9.581e-2 | 0.914 |
| | 0.15 - 0.3 | 235 | 0.060 | 4.087e-1 | 4.139e-1 | 1.013 |
| | 0.3 - 0.6 | 133 | 0.034 | 4.853e-1 | 4.842e-1 | 0.998 |
| | 0.6 - 1.2 | 210 | 0.053 | 3.326e-1 | 3.463e-1 | 1.041 |
| | > 1.2 | 113 | 0.029 | 4.323e-1 | 5.009e-1 | 1.159 |

## S2: E_shape(t) = sum V |alpha - alpha_exact(s(t))| of the runs of 2026-11-30, N 64, Co 0.5 (exact alpha at leaf h/16; s = 0 at t = T)

| T | t | s | PLIC | LIN0 | LIN1 | LIN0/PLIC | LIN1/PLIC |
|---|---|---|---|---|---|---|---|
| 1 | T/4 | 0.2251 | 3.7958e-5 | 3.9026e-5 | 3.8196e-5 | 1.028 | 1.006 |
| 1 | T/2 | 0.3183 | 5.8638e-5 | 7.3669e-5 | 7.1159e-5 | 1.256 | 1.214 |
| 1 | 3T/4 | 0.2251 | 7.0324e-5 | 1.0929e-4 | 1.0482e-4 | 1.554 | 1.491 |
| 1 | T | 0 | 8.3834e-5 | 1.3435e-4 | 1.2172e-4 | 1.603 | 1.452 |
| 3 | T/4 | 0.6752 | 4.1213e-4 | 5.4373e-4 | 5.4260e-4 | 1.319 | 1.317 |
| 3 | T/2 | 0.9549 | 1.0623e-3 | 1.1943e-3 | 1.1942e-3 | 1.124 | 1.124 |
| 3 | 3T/4 | 0.6752 | 1.4344e-3 | 1.6520e-3 | 1.6553e-3 | 1.152 | 1.154 |
| 3 | T | 0 | 1.3117e-3 | 1.6079e-3 | 1.6072e-3 | 1.226 | 1.225 |

At t = T the values reproduce the stored E_shape of the runs (8.384e-5, 1.344e-4, 1.217e-4; 1.312e-3, 1.608e-3,
1.607e-3) to the printed digits. The ESHAPE line of the tool prints the current time name in the field
"exactTime"; the exact field is read from the directory given on the command line (checked by the values at t = T).

## S3: both estimators, statically, on the alpha of the runs at t = T/2 (N 64, Co 0.5), L1 |n - n_e| (Linf)

| field | s | cells | plicRDF | ringLinear p1 | ringLinear p20 | p20 / plicRDF |
|---|---|---|---|---|---|---|
| PLIC run, T = 1 | 1/pi | 2098 | 2.4105e-2 (0.26) | 2.4203e-2 | 2.4200e-2 (0.53) | 1.004 |
| LIN1 run, T = 1 | 1/pi | 2106 | 2.5625e-2 (0.21) | 2.6548e-2 | 2.6565e-2 (0.42) | 1.037 |
| PLIC run, T = 3 | 3/pi | 3934 | 1.5741e-1 (1.43) | 1.5897e-1 | 1.5295e-1 (1.99) | 0.972 |
| LIN1 run, T = 3 | 3/pi | 3910 | 1.6396e-1 (1.47) | 1.6730e-1 | 1.6671e-1 (1.96) | 1.017 |

Ratio on the exact alpha of the same s (S1): 0.987 (1/pi), 1.207 (3/pi).

## Limitations
Static plicRDF has no previous-step normals; the normals the runs used during the step are not evaluated.
One flow, N 32 and 64. The curvature measure is a one-cell difference quotient of the exact normal. The
ringLinear iteration is not converged at s = 3/pi (and at s = 2/pi for N 32). The per-cell analysis was not
pre-registered in this form (the pre-registration named a split at the upper quartile of the curvature).
