# Transport of a quadratic sphere on uniform hexahedra

The solver source is ba18d986. The plain arm uses
`cubicLatticeWallTensorKeptInflow` and the projection arm uses `materialProjection`.
Columns G and L count generated and lost liquid centers. The exact column
counts negative reference samples. Shape is the L1 volume fraction error.
Volume is the signed difference from the reference at the same time.
Both use the initial volume in the reversed flows and the remaining exact
volume at T in translation. V/V₀ compares computed liquid directly with
the initial volume. In translation the sphere leaves the box.

The gradient columns give the mean and root mean square of the norm of
the difference of the two fitted gradients, over |ψ_exact| < h on complete
stencils. The same fit acts on the computed and the traced reference data.
For each error the order is log₂ of the coarse to fine ratio of magnitudes.
G and L use the corresponding cell volumes before taking this ratio.
Zero counts have no logarithmic order. Round-off orders have no accuracy
interpretation. The four-rank checks are in ASTRA-LOG.md.

In deformation, excess and missing liquid integrate the positive and
negative parts of the local volume fraction error, divided by V₀.
Their sum gives shape and their difference gives signed volume error.
The reference column gives the volume of the traced indicator over V₀.

**Incomplete solver ladder.** The 128³ solver results are missing. Orders below describe only the 32³ to 64³ interval. See ASTRA-LOG.md for the separate prototype tests.

The projection arm uses the cubicLatticeTensorInterpolant reconstruction and materialProjection correction. On physical wall stencils the scalar uses the original wall update.

## Deformation at T/2

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 542 | 1.49674 | 393 | 1069 | 190 | 1.80588 | +1.42211 | 1.93815 | 4.2884 | 4.774 |
| plain | 64 | 8 | 1046 | 1.497592 | 3569 | 3733 | 742 | 0.993938 | +0.754939 | 1.50695 | 3.0411 | 3.8565 |
| projection | 32 | 8 | 542 | 1.49674 | 393 | 527 | 124 | 0.608586 | +0.399534 | 0.91557 | 1.6599 | 1.9354 |
| projection | 64 | 8 | 1046 | 1.497592 | 3569 | 1651 | 558 | 0.367276 | +0.251566 | 1.00357 | 1.5617 | 2.207 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 1.20 | 1.03 | 0.86 | 0.91 | 0.50 | 0.31 |
| projection | 32 to 64 | 1.35 | 0.83 | 0.73 | 0.67 | 0.09 | -0.19 |

| Arm | N | Reference | Excess | Missing | p(excess) | p(missing) |
|---|---|---|---|---|---|---|
| plain | 32 | 0.516036 | 1.614 | 0.191887 | – | – |
| plain | 64 | 0.752007 | 0.874439 | 0.119499 | 0.88 | 0.68 |
| projection | 32 | 0.516036 | 0.50406 | 0.104526 | – | – |
| projection | 64 | 0.752007 | 0.309421 | 0.0578554 | 0.70 | 0.85 |

## Deformation at T

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 542 | 3 | 459 | 97 | 112 | 0.378933 | -0.0842307 | 0.915769 | 0.49748 | 0.68437 |
| plain | 64 | 8 | 1046 | 3 | 3743 | 298 | 380 | 0.153177 | -0.034348 | 0.965652 | 0.33489 | 0.74825 |
| projection | 32 | 8 | 542 | 3 | 459 | 33 | 72 | 0.182955 | -0.0801414 | 0.919859 | 0.23399 | 0.32333 |
| projection | 64 | 8 | 1046 | 3 | 3743 | 137 | 251 | 0.0913982 | -0.023332 | 0.976668 | 0.21541 | 0.42744 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 1.38 | 1.24 | 1.31 | 1.29 | 0.57 | -0.13 |
| projection | 32 to 64 | 0.95 | 1.20 | 1.00 | 1.78 | 0.12 | -0.40 |

| Arm | N | Reference | Excess | Missing | p(excess) | p(missing) |
|---|---|---|---|---|---|---|
| plain | 32 | 1 | 0.147351 | 0.231582 | – | – |
| plain | 64 | 1 | 0.0594145 | 0.0937624 | 1.31 | 1.30 |
| projection | 32 | 1 | 0.0514071 | 0.131548 | – | – |
| projection | 64 | 1 | 0.0340331 | 0.0573651 | 0.60 | 1.20 |

## Shear at T/2

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 374 | 1.495986 | 482 | 222 | 72 | 0.555834 | +0.405746 | 1.13677 | 0.74282 | 0.90033 |
| plain | 64 | 8 | 703 | 1.51607 | 3732 | 432 | 150 | 0.146443 | +0.0711033 | 1.00059 | 0.29994 | 0.37025 |
| projection | 32 | 8 | 374 | 1.495986 | 482 | 129 | 12 | 0.266273 | +0.262599 | 0.993627 | 0.34606 | 0.4308 |
| projection | 64 | 8 | 703 | 1.51607 | 3732 | 245 | 31 | 0.0668696 | +0.0571077 | 0.986599 | 0.16248 | 0.209 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 2.04 | 1.94 | 1.92 | 2.51 | 1.31 | 1.28 |
| projection | 32 to 64 | 2.07 | 1.63 | 1.99 | 2.20 | 1.09 | 1.04 |

## Shear at T

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 374 | 3 | 468 | 2 | 14 | 0.0372247 | -0.0110252 | 0.988975 | 0.036025 | 0.039784 |
| plain | 64 | 8 | 703 | 3 | 3696 | 4 | 13 | 0.00547415 | -0.00116906 | 0.998831 | 0.0057837 | 0.0067774 |
| projection | 32 | 8 | 374 | 3 | 468 | 0 | 11 | 0.0195322 | -0.00615887 | 0.993841 | 0.020809 | 0.023809 |
| projection | 64 | 8 | 703 | 3 | 3696 | 1 | 6 | 0.00302123 | -0.000601486 | 0.999399 | 0.0042282 | 0.0051471 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 2.00 | 3.11 | 2.77 | 3.24 | 2.64 | 2.55 |
| projection | 32 to 64 | n/a | 3.87 | 2.69 | 3.36 | 2.30 | 2.21 |

## Translation at T

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 215 | 1.6 | 36 | 0 | 0 | 1.50894e-11 | -3.0602e-12 | 0.0708345 | 1.9491e-11 | 2.079e-11 |
| plain | 64 | 8 | 382 | 1.6 | 280 | 0 | 0 | 3.20464e-11 | +2.46965e-12 | 0.0732269 | 7.8863e-11 | 8.4044e-11 |
| projection | 32 | 8 | 215 | 1.6 | 36 | 0 | 0 | 4.06231e-13 | -2.6682e-13 | 0.0708345 | 3.4802e-13 | 3.6091e-13 |
| projection | 64 | 8 | 382 | 1.6 | 280 | 0 | 0 | 4.41255e-13 | +2.03953e-13 | 0.0732269 | 8.809e-13 | 9.6154e-13 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | n/a | n/a | -1.09 | 0.31 | -2.02 | -2.02 |
| projection | 32 to 64 | n/a | n/a | -0.12 | 0.39 | -1.34 | -1.41 |
