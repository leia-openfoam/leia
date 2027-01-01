# Transport of a quadratic sphere on uniform hexahedra

The solver source is 579938c4. The plain arm uses
`cubicLatticeWallTensorKeptInflow` and the gas arm uses `gasResidual`.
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

The plain controls at N = 32 and 64 come from 139bad5f. At N = 128 both arms use 579938c4.

## Deformation at T/2

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 542 | 1.49674 | 393 | 1069 | 190 | 1.80588 | +1.42211 | 1.93815 | 4.2884 | 4.774 |
| plain | 64 | 8 | 1046 | 1.497592 | 3569 | 3733 | 742 | 0.993938 | +0.754939 | 1.50695 | 3.0411 | 3.8565 |
| plain | 128 | 96 | 2053 | 1.501541 | 29584 | 8238 | 2808 | 0.318192 | +0.194984 | 1.09798 | 2.6665 | 4.4729 |
| gas | 32 | 8 | 542 | 1.49674 | 393 | 622 | 136 | 0.878715 | +0.679728 | 1.19576 | 2.0768 | 2.3513 |
| gas | 64 | 8 | 1046 | 1.497592 | 3569 | 1842 | 672 | 0.449103 | +0.333492 | 1.0855 | 2.078 | 2.8611 |
| gas | 128 | 96 | 2053 | 1.501541 | 29584 | 4977 | 2953 | 0.191205 | +0.114257 | 1.01726 | 1.8376 | 3.6961 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 1.20 | 1.03 | 0.86 | 0.91 | 0.50 | 0.31 |
| plain | 64 to 128 | 1.86 | 1.08 | 1.64 | 1.95 | 0.19 | -0.21 |
| gas | 32 to 64 | 1.43 | 0.70 | 0.97 | 1.03 | -0.00 | -0.28 |
| gas | 64 to 128 | 1.57 | 0.86 | 1.23 | 1.55 | 0.18 | -0.37 |

| Arm | N | Reference | Excess | Missing | p(excess) | p(missing) |
|---|---|---|---|---|---|---|
| plain | 32 | 0.516036 | 1.614 | 0.191887 | – | – |
| plain | 64 | 0.752007 | 0.874439 | 0.119499 | 0.88 | 0.68 |
| plain | 128 | 0.902998 | 0.256588 | 0.0616038 | 1.77 | 0.96 |
| gas | 32 | 0.516036 | 0.779222 | 0.0994934 | – | – |
| gas | 64 | 0.752007 | 0.391298 | 0.0578052 | 0.99 | 0.78 |
| gas | 128 | 0.902998 | 0.152731 | 0.0384737 | 1.36 | 0.59 |

## Deformation at T

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 542 | 3 | 459 | 97 | 112 | 0.378933 | -0.0842307 | 0.915769 | 0.49748 | 0.68437 |
| plain | 64 | 8 | 1046 | 3 | 3743 | 298 | 380 | 0.153177 | -0.034348 | 0.965652 | 0.33489 | 0.74825 |
| plain | 128 | 96 | 2053 | 3 | 29638 | 632 | 1162 | 0.0581262 | -0.0189934 | 0.981007 | 0.21361 | 0.75606 |
| gas | 32 | 8 | 542 | 3 | 459 | 92 | 175 | 0.463029 | -0.222417 | 0.777583 | 0.65817 | 0.85842 |
| gas | 64 | 8 | 1046 | 3 | 3743 | 332 | 556 | 0.219599 | -0.0542259 | 0.945774 | 0.47138 | 0.69485 |
| gas | 128 | 96 | 2053 | 3 | 29638 | 689 | 1632 | 0.0725315 | -0.0305791 | 0.969421 | 0.28778 | 0.51654 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 1.38 | 1.24 | 1.31 | 1.29 | 0.57 | -0.13 |
| plain | 64 to 128 | 1.92 | 1.39 | 1.40 | 0.85 | 0.65 | -0.01 |
| gas | 32 to 64 | 1.15 | 1.33 | 1.08 | 2.04 | 0.48 | 0.30 |
| gas | 64 to 128 | 1.95 | 1.45 | 1.60 | 0.83 | 0.71 | 0.43 |

| Arm | N | Reference | Excess | Missing | p(excess) | p(missing) |
|---|---|---|---|---|---|---|
| plain | 32 | 1 | 0.147351 | 0.231582 | – | – |
| plain | 64 | 1 | 0.0594145 | 0.0937624 | 1.31 | 1.30 |
| plain | 128 | 1 | 0.0195664 | 0.0385598 | 1.60 | 1.28 |
| gas | 32 | 1 | 0.120306 | 0.342723 | – | – |
| gas | 64 | 1 | 0.0826864 | 0.136912 | 0.54 | 1.32 |
| gas | 128 | 1 | 0.0209762 | 0.0515553 | 1.98 | 1.41 |

## Shear at T/2

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 374 | 1.495986 | 482 | 222 | 72 | 0.555834 | +0.405746 | 1.13677 | 0.74282 | 0.90033 |
| plain | 64 | 8 | 703 | 1.51607 | 3732 | 432 | 150 | 0.146443 | +0.0711033 | 1.00059 | 0.29994 | 0.37025 |
| plain | 128 | 96 | 1362 | 1.512031 | 29647 | 860 | 313 | 0.0373345 | +0.0169008 | 0.999024 | 0.09493 | 0.11823 |
| gas | 32 | 8 | 374 | 1.495986 | 482 | 153 | 18 | 0.311464 | +0.306699 | 1.03773 | 0.39064 | 0.49147 |
| gas | 64 | 8 | 703 | 1.51607 | 3732 | 282 | 53 | 0.0796739 | +0.0616033 | 0.991094 | 0.16809 | 0.22341 |
| gas | 128 | 96 | 1362 | 1.512031 | 29647 | 549 | 102 | 0.0204389 | +0.0144183 | 0.996542 | 0.049295 | 0.067248 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 2.04 | 1.94 | 1.92 | 2.51 | 1.31 | 1.28 |
| plain | 64 to 128 | 2.01 | 1.94 | 1.97 | 2.07 | 1.66 | 1.65 |
| gas | 32 to 64 | 2.12 | 1.44 | 1.97 | 2.32 | 1.22 | 1.14 |
| gas | 64 to 128 | 2.04 | 2.06 | 1.96 | 2.10 | 1.77 | 1.73 |

## Shear at T

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 374 | 3 | 468 | 2 | 14 | 0.0372247 | -0.0110252 | 0.988975 | 0.036025 | 0.039784 |
| plain | 64 | 8 | 703 | 3 | 3696 | 4 | 13 | 0.00547415 | -0.00116906 | 0.998831 | 0.0057837 | 0.0067774 |
| plain | 128 | 96 | 1362 | 3 | 29708 | 2 | 26 | 0.000787568 | -0.000158095 | 0.999842 | 0.00079345 | 0.0011405 |
| gas | 32 | 8 | 374 | 3 | 468 | 0 | 18 | 0.0404359 | -0.022552 | 0.977448 | 0.045431 | 0.051609 |
| gas | 64 | 8 | 703 | 3 | 3696 | 3 | 15 | 0.005828 | -0.00224943 | 0.997751 | 0.0068488 | 0.0080196 |
| gas | 128 | 96 | 1362 | 3 | 29708 | 0 | 27 | 0.000853423 | -0.000267793 | 0.999732 | 0.00095882 | 0.0011567 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 2.00 | 3.11 | 2.77 | 3.24 | 2.64 | 2.55 |
| plain | 64 to 128 | 4.00 | 2.00 | 2.80 | 2.89 | 2.87 | 2.57 |
| gas | 32 to 64 | n/a | 3.26 | 2.79 | 3.33 | 2.73 | 2.69 |
| gas | 64 to 128 | n/a | 2.15 | 2.77 | 3.07 | 2.84 | 2.79 |

## Translation at T

| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 8 | 215 | 1.6 | 36 | 0 | 0 | 1.50894e-11 | -3.0602e-12 | 0.0708345 | 1.9491e-11 | 2.079e-11 |
| plain | 64 | 8 | 382 | 1.6 | 280 | 0 | 0 | 3.20464e-11 | +2.46965e-12 | 0.0732269 | 7.8863e-11 | 8.4044e-11 |
| plain | 128 | 96 | 720 | 1.6 | 2224 | 0 | 0 | 1.61064e-11 | -5.05309e-13 | 0.0738526 | 7.6598e-11 | 8.2015e-11 |
| gas | 32 | 8 | 215 | 1.6 | 36 | 0 | 0 | 4.04648e-13 | -2.78323e-13 | 0.0708345 | 3.5307e-13 | 3.6545e-13 |
| gas | 64 | 8 | 382 | 1.6 | 280 | 0 | 0 | 3.92735e-13 | +9.85915e-14 | 0.0732269 | 8.9554e-13 | 9.713e-13 |
| gas | 128 | 96 | 720 | 1.6 | 2224 | 0 | 0 | 7.02407e-13 | -6.97272e-13 | 0.0738526 | 1.6526e-12 | 1.7557e-12 |

| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | n/a | n/a | -1.09 | 0.31 | -2.02 | -2.02 |
| plain | 64 to 128 | n/a | n/a | 0.99 | 2.29 | 0.04 | 0.04 |
| gas | 32 to 64 | n/a | n/a | 0.04 | 1.50 | -1.34 | -1.41 |
| gas | 64 to 128 | n/a | n/a | -0.84 | -2.82 | -0.88 | -0.85 |
