# Transport of a quadratic sphere on uniform hexahedra

The solver source is 194a0507. The plain arm uses
`cubicLatticeWallTensorKeptInflow` and the trough arm uses `gasTrough`.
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
| trough | 32 | 8 | 542 | 1.49674 | 393 | 634 | 124 | 0.896301 | +0.719034 | 1.23507 | 2.3758 | 2.7018 |
| trough | 64 | 8 | 1046 | 1.497592 | 3569 | 1851 | 518 | 0.465366 | +0.36057 | 1.11258 | 2.2786 | 3.0696 |
| trough | 128 | 96 | 2053 | 1.501541 | 29584 | 4730 | 2217 | 0.190968 | +0.119359 | 1.02236 | 1.9225 | 3.5314 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 1.20 | 1.03 | 0.86 | 0.91 | 0.50 | 0.31 |
| plain | 64 to 128 | 1.86 | 1.08 | 1.64 | 1.95 | 0.19 | -0.21 |
| trough | 32 to 64 | 1.45 | 0.94 | 0.95 | 1.00 | 0.06 | -0.18 |
| trough | 64 to 128 | 1.65 | 0.90 | 1.29 | 1.59 | 0.25 | -0.20 |

| Arm | N | Reference | Excess | Missing | p(excess) | p(missing) |
|---|---|---|---|---|---|---|
| plain | 32 | 0.516036 | 1.614 | 0.191887 | – | – |
| plain | 64 | 0.752007 | 0.874439 | 0.119499 | 0.88 | 0.68 |
| plain | 128 | 0.902998 | 0.256588 | 0.0616038 | 1.77 | 0.96 |
| trough | 32 | 0.516036 | 0.807668 | 0.0886333 | – | – |
| trough | 64 | 0.752007 | 0.412968 | 0.0523977 | 0.97 | 0.76 |
| trough | 128 | 0.902998 | 0.155163 | 0.0358044 | 1.41 | 0.55 |

## Deformation at T

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 542 | 3 | 459 | 97 | 112 | 0.378933 | -0.0842307 | 0.915769 | 0.49748 | 0.68437 |
| plain | 64 | 8 | 1046 | 3 | 3743 | 298 | 380 | 0.153177 | -0.034348 | 0.965652 | 0.33489 | 0.74825 |
| plain | 128 | 96 | 2053 | 3 | 29638 | 632 | 1162 | 0.0581262 | -0.0189934 | 0.981007 | 0.21361 | 0.75606 |
| trough | 32 | 8 | 542 | 3 | 459 | 89 | 179 | 0.502612 | -0.255722 | 0.744278 | 0.79722 | 1.088 |
| trough | 64 | 8 | 1046 | 3 | 3743 | 366 | 656 | 0.260711 | -0.0796138 | 0.920386 | 0.67234 | 1.1947 |
| trough | 128 | 96 | 2053 | 3 | 29638 | 713 | 2280 | 0.0951638 | -0.0536653 | 0.946335 | 0.49318 | 1.3129 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 1.38 | 1.24 | 1.31 | 1.29 | 0.57 | -0.13 |
| plain | 64 to 128 | 1.92 | 1.39 | 1.40 | 0.85 | 0.65 | -0.01 |
| trough | 32 to 64 | 0.96 | 1.13 | 0.95 | 1.68 | 0.25 | -0.13 |
| trough | 64 to 128 | 2.04 | 1.20 | 1.45 | 0.57 | 0.45 | -0.14 |

| Arm | N | Reference | Excess | Missing | p(excess) | p(missing) |
|---|---|---|---|---|---|---|
| plain | 32 | 1 | 0.147351 | 0.231582 | – | – |
| plain | 64 | 1 | 0.0594145 | 0.0937624 | 1.31 | 1.30 |
| plain | 128 | 1 | 0.0195664 | 0.0385598 | 1.60 | 1.28 |
| trough | 32 | 1 | 0.123445 | 0.379167 | – | – |
| trough | 64 | 1 | 0.0905485 | 0.170162 | 0.45 | 1.16 |
| trough | 128 | 1 | 0.0207492 | 0.0744146 | 2.13 | 1.19 |

## Shear at T/2

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 374 | 1.495986 | 482 | 222 | 72 | 0.555834 | +0.405746 | 1.13677 | 0.74282 | 0.90033 |
| plain | 64 | 8 | 703 | 1.51607 | 3732 | 432 | 150 | 0.146443 | +0.0711033 | 1.00059 | 0.29994 | 0.37025 |
| plain | 128 | 96 | 1362 | 1.512031 | 29647 | 860 | 313 | 0.0373345 | +0.0169008 | 0.999024 | 0.09493 | 0.11823 |
| trough | 32 | 8 | 374 | 1.495986 | 482 | 153 | 18 | 0.311332 | +0.306534 | 1.03756 | 0.39024 | 0.49093 |
| trough | 64 | 8 | 703 | 1.51607 | 3732 | 282 | 53 | 0.079665 | +0.0615926 | 0.991083 | 0.16805 | 0.22334 |
| trough | 128 | 96 | 1362 | 1.512031 | 29647 | 549 | 102 | 0.0204386 | +0.014418 | 0.996542 | 0.049291 | 0.067242 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 2.04 | 1.94 | 1.92 | 2.51 | 1.31 | 1.28 |
| plain | 64 to 128 | 2.01 | 1.94 | 1.97 | 2.07 | 1.66 | 1.65 |
| trough | 32 to 64 | 2.12 | 1.44 | 1.97 | 2.32 | 1.22 | 1.14 |
| trough | 64 to 128 | 2.04 | 2.06 | 1.96 | 2.09 | 1.77 | 1.73 |

## Shear at T

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 374 | 3 | 468 | 2 | 14 | 0.0372247 | -0.0110252 | 0.988975 | 0.036025 | 0.039784 |
| plain | 64 | 8 | 703 | 3 | 3696 | 4 | 13 | 0.00547415 | -0.00116906 | 0.998831 | 0.0057837 | 0.0067774 |
| plain | 128 | 96 | 1362 | 3 | 29708 | 2 | 26 | 0.000787568 | -0.000158095 | 0.999842 | 0.00079345 | 0.0011405 |
| trough | 32 | 8 | 374 | 3 | 468 | 0 | 17 | 0.0369792 | -0.0199009 | 0.980099 | 0.043883 | 0.050595 |
| trough | 64 | 8 | 703 | 3 | 3696 | 3 | 14 | 0.00575678 | -0.00220295 | 0.997797 | 0.0067981 | 0.0079576 |
| trough | 128 | 96 | 1362 | 3 | 29708 | 0 | 27 | 0.000852787 | -0.00026712 | 0.999733 | 0.00095507 | 0.0011526 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 2.00 | 3.11 | 2.77 | 3.24 | 2.64 | 2.55 |
| plain | 64 to 128 | 4.00 | 2.00 | 2.80 | 2.89 | 2.87 | 2.57 |
| trough | 32 to 64 | n/a | 3.28 | 2.68 | 3.18 | 2.69 | 2.67 |
| trough | 64 to 128 | n/a | 2.05 | 2.76 | 3.04 | 2.83 | 2.79 |

## Translation at T

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 215 | 1.6 | 36 | 0 | 0 | 1.50894e-11 | -3.0602e-12 | 0.0708345 | 1.9491e-11 | 2.079e-11 |
| plain | 64 | 8 | 382 | 1.6 | 280 | 0 | 0 | 3.20464e-11 | +2.46965e-12 | 0.0732269 | 7.8863e-11 | 8.4044e-11 |
| plain | 128 | 96 | 720 | 1.6 | 2224 | 0 | 0 | 1.61064e-11 | -5.05309e-13 | 0.0738526 | 7.6598e-11 | 8.2015e-11 |
| trough | 32 | 8 | 215 | 1.6 | 36 | 0 | 0 | 4.04648e-13 | -2.78323e-13 | 0.0708345 | 3.5307e-13 | 3.6545e-13 |
| trough | 64 | 8 | 382 | 1.6 | 280 | 0 | 0 | 3.92735e-13 | +9.85915e-14 | 0.0732269 | 8.9554e-13 | 9.713e-13 |
| trough | 128 | 96 | 720 | 1.6 | 2224 | 0 | 0 | 7.02407e-13 | -6.97272e-13 | 0.0738526 | 1.6526e-12 | 1.7557e-12 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | n/a | n/a | -1.09 | 0.31 | -2.02 | -2.02 |
| plain | 64 to 128 | n/a | n/a | 0.99 | 2.29 | 0.04 | 0.04 |
| trough | 32 to 64 | n/a | n/a | 0.04 | 1.50 | -1.34 | -1.41 |
| trough | 64 to 128 | n/a | n/a | -0.84 | -2.82 | -0.88 | -0.85 |
