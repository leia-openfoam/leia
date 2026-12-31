# Transport of a quadratic sphere on uniform hexahedra

The solver source is 139bad5f. The plain arm uses
`cubicLatticeWallTensorKeptInflow` and the mixed arm uses `residualUpwind`.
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

## Deformation at T/2

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 542 | 1.49674 | 393 | 1069 | 190 | 1.80588 | +1.42211 | 1.93815 | 4.2884 | 4.774 |
| plain | 64 | 8 | 1046 | 1.497592 | 3569 | 3733 | 742 | 0.993938 | +0.754939 | 1.50695 | 3.0411 | 3.8565 |
| plain | 128 | 96 | 2053 | 1.501541 | 29584 | 8238 | 2808 | 0.318192 | +0.194984 | 1.09798 | 2.6665 | 4.4729 |
| mixed | 32 | 8 | 542 | 1.49674 | 393 | 403 | 309 | 0.873547 | +0.163582 | 0.679618 | 2.9839 | 3.2613 |
| mixed | 64 | 8 | 1046 | 1.497592 | 3569 | 1534 | 1756 | 0.639263 | +0.0174825 | 0.76949 | 3.0072 | 3.9298 |
| mixed | 128 | 96 | 2053 | 1.501541 | 29584 | 3847 | 9671 | 0.370501 | -0.145391 | 0.757607 | 2.1237 | 4.3084 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 1.20 | 1.03 | 0.86 | 0.91 | 0.50 | 0.31 |
| plain | 64 to 128 | 1.86 | 1.08 | 1.64 | 1.95 | 0.19 | -0.21 |
| mixed | 32 to 64 | 1.07 | 0.49 | 0.45 | 3.23 | -0.01 | -0.27 |
| mixed | 64 to 128 | 1.67 | 0.54 | 0.79 | -3.06 | 0.50 | -0.13 |

| Arm | N | Reference | Excess | Missing | p(excess) | p(missing) |
|---|---|---|---|---|---|---|
| plain | 32 | 0.516036 | 1.614 | 0.191887 | – | – |
| plain | 64 | 0.752007 | 0.874439 | 0.119499 | 0.88 | 0.68 |
| plain | 128 | 0.902998 | 0.256588 | 0.0616038 | 1.77 | 0.96 |
| mixed | 32 | 0.516036 | 0.518565 | 0.354982 | – | – |
| mixed | 64 | 0.752007 | 0.328373 | 0.31089 | 0.66 | 0.19 |
| mixed | 128 | 0.902998 | 0.112555 | 0.257946 | 1.54 | 0.27 |

## Deformation at T

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 542 | 3 | 459 | 97 | 112 | 0.378933 | -0.0842307 | 0.915769 | 0.49748 | 0.68437 |
| plain | 64 | 8 | 1046 | 3 | 3743 | 298 | 380 | 0.153177 | -0.034348 | 0.965652 | 0.33489 | 0.74825 |
| plain | 128 | 96 | 2053 | 3 | 29638 | 632 | 1162 | 0.0581262 | -0.0189934 | 0.981007 | 0.21361 | 0.75606 |
| mixed | 32 | 8 | 542 | 3 | 459 | 0 | 451 | 0.997651 | -0.997651 | 0.00234936 | 1.9885 | 2.2016 |
| mixed | 64 | 8 | 1046 | 3 | 3743 | 32 | 2591 | 0.70454 | -0.691363 | 0.308637 | 1.6288 | 2.242 |
| mixed | 128 | 96 | 2053 | 3 | 29638 | 216 | 12934 | 0.447859 | -0.435884 | 0.564115 | 1.1583 | 2.1748 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 1.38 | 1.24 | 1.31 | 1.29 | 0.57 | -0.13 |
| plain | 64 to 128 | 1.92 | 1.39 | 1.40 | 0.85 | 0.65 | -0.01 |
| mixed | 32 to 64 | n/a | 0.48 | 0.50 | 0.53 | 0.29 | -0.03 |
| mixed | 64 to 128 | 0.25 | 0.68 | 0.65 | 0.67 | 0.49 | 0.04 |

| Arm | N | Reference | Excess | Missing | p(excess) | p(missing) |
|---|---|---|---|---|---|---|
| plain | 32 | 1 | 0.147351 | 0.231582 | – | – |
| plain | 64 | 1 | 0.0594145 | 0.0937624 | 1.31 | 1.30 |
| plain | 128 | 1 | 0.0195664 | 0.0385598 | 1.60 | 1.28 |
| mixed | 32 | 1 | 0 | 0.997651 | – | – |
| mixed | 64 | 1 | 0.0065885 | 0.697952 | n/a | 0.52 |
| mixed | 128 | 0.999999 | 0.00598758 | 0.441871 | 0.14 | 0.66 |

## Shear at T/2

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 374 | 1.495986 | 482 | 222 | 72 | 0.555834 | +0.405746 | 1.13677 | 0.74282 | 0.90033 |
| plain | 64 | 8 | 703 | 1.51607 | 3732 | 432 | 150 | 0.146443 | +0.0711033 | 1.00059 | 0.29994 | 0.37025 |
| plain | 128 | 96 | 1362 | 1.512031 | 29647 | 860 | 313 | 0.0373345 | +0.0169008 | 0.999024 | 0.09493 | 0.11823 |
| mixed | 32 | 8 | 374 | 1.495986 | 482 | 213 | 75 | 0.535654 | +0.380029 | 1.11106 | 0.74 | 0.89782 |
| mixed | 64 | 8 | 703 | 1.51607 | 3732 | 429 | 151 | 0.146681 | +0.0700733 | 0.999564 | 0.30103 | 0.37171 |
| mixed | 128 | 96 | 1362 | 1.512031 | 29647 | 860 | 313 | 0.037347 | +0.0168686 | 0.998992 | 0.095012 | 0.11835 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 2.04 | 1.94 | 1.92 | 2.51 | 1.31 | 1.28 |
| plain | 64 to 128 | 2.01 | 1.94 | 1.97 | 2.07 | 1.66 | 1.65 |
| mixed | 32 to 64 | 1.99 | 1.99 | 1.87 | 2.44 | 1.30 | 1.27 |
| mixed | 64 to 128 | 2.00 | 1.95 | 1.97 | 2.05 | 1.66 | 1.65 |

## Shear at T

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 374 | 3 | 468 | 2 | 14 | 0.0372247 | -0.0110252 | 0.988975 | 0.036025 | 0.039784 |
| plain | 64 | 8 | 703 | 3 | 3696 | 4 | 13 | 0.00547415 | -0.00116906 | 0.998831 | 0.0057837 | 0.0067774 |
| plain | 128 | 96 | 1362 | 3 | 29708 | 2 | 26 | 0.000787568 | -0.000158095 | 0.999842 | 0.00079345 | 0.0011405 |
| mixed | 32 | 8 | 374 | 3 | 468 | 0 | 33 | 0.0664772 | -0.0634655 | 0.936534 | 0.045629 | 0.049463 |
| mixed | 64 | 8 | 703 | 3 | 3696 | 1 | 11 | 0.00568386 | -0.00314013 | 0.99686 | 0.0062046 | 0.0072933 |
| mixed | 128 | 96 | 1362 | 3 | 29708 | 2 | 28 | 0.000792042 | -0.000233436 | 0.999767 | 0.0007894 | 0.0011381 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 2.00 | 3.11 | 2.77 | 3.24 | 2.64 | 2.55 |
| plain | 64 to 128 | 4.00 | 2.00 | 2.80 | 2.89 | 2.87 | 2.57 |
| mixed | 32 to 64 | n/a | 4.58 | 3.55 | 4.34 | 2.88 | 2.76 |
| mixed | 64 to 128 | 2.00 | 1.65 | 2.84 | 3.75 | 2.97 | 2.68 |

## Translation at T

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 215 | 1.6 | 36 | 0 | 0 | 1.50894e-11 | -3.0602e-12 | 0.0708345 | 1.9491e-11 | 2.079e-11 |
| plain | 64 | 8 | 382 | 1.6 | 280 | 0 | 0 | 3.20464e-11 | +2.46965e-12 | 0.0732269 | 7.8863e-11 | 8.4044e-11 |
| plain | 128 | 96 | 720 | 1.6 | 2224 | 0 | 0 | 1.61064e-11 | -5.05309e-13 | 0.0738526 | 7.6598e-11 | 8.2015e-11 |
| mixed | 32 | 8 | 215 | 1.6 | 36 | 0 | 0 | 1.50894e-11 | -3.0602e-12 | 0.0708345 | 1.9491e-11 | 2.079e-11 |
| mixed | 64 | 8 | 382 | 1.6 | 280 | 0 | 0 | 3.20464e-11 | +2.46965e-12 | 0.0732269 | 7.8863e-11 | 8.4044e-11 |
| mixed | 128 | 96 | 720 | 1.6 | 2224 | 0 | 0 | 1.61064e-11 | -5.05309e-13 | 0.0738526 | 7.6598e-11 | 8.2015e-11 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | n/a | n/a | -1.09 | 0.31 | -2.02 | -2.02 |
| plain | 64 to 128 | n/a | n/a | 0.99 | 2.29 | 0.04 | 0.04 |
| mixed | 32 to 64 | n/a | n/a | -1.09 | 0.31 | -2.02 | -2.02 |
| mixed | 64 to 128 | n/a | n/a | 0.99 | 2.29 | 0.04 | 0.04 |
