# Independent volume comparison in the prototype

The level sets use the exact same writes at maximum stretch and return.
The phase fraction comes from the seven-sample plane on the computed
field. The reference is a histogram of equally weighted material points
traced forward in the sphere. All volumes use the analytical volume of
the initial sphere. The columns E and M integrate the positive and
negative parts of the difference of the two cell averages. The last
two columns show the change in each estimate from the next coarser
quadrature. These differences measure sensitivity to quadrature, without
providing rigorous bounds. For orders, G and L use their cell volumes.
The two meshes in the order columns differ by a factor of two.

## Maximum stretch

Quadrature with 384 samples per diameter, compared with 192.

| Arm | N | G | L | E | M | Shape | Signed | ΔE | ΔM |
|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 1063 | 190 | 1.372479 | 0.511202 | 1.883680 | +0.861277 | +0.001593 | +0.001593 |
| plain | 64 | 3734 | 738 | 0.757158 | 0.264227 | 1.021385 | +0.492931 | -0.001653 | -0.001653 |
| plain | 128 | 8248 | 2810 | 0.220888 | 0.125454 | 0.346343 | +0.095434 | -0.007484 | -0.007484 |
| projection | 32 | 526 | 120 | 0.372912 | 0.492304 | 0.865216 | -0.119392 | -0.000063 | -0.000063 |
| projection | 64 | 1649 | 558 | 0.241299 | 0.247733 | 0.489031 | -0.006434 | -0.001404 | -0.001404 |
| projection | 128 | 3920 | 2201 | 0.104362 | 0.112475 | 0.216836 | -0.008113 | -0.007655 | -0.007655 |

| Arm | N | p(G) | p(L) | p(E) | p(M) | p(shape) | p(signed) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 1.19 | 1.04 | 0.86 | 0.95 | 0.88 | 0.81 |
| plain | 64 to 128 | 1.86 | 1.07 | 1.78 | 1.07 | 1.56 | 2.37 |
| projection | 32 to 64 | 1.35 | 0.78 | 0.63 | 0.99 | 0.82 | 4.21 |
| projection | 64 to 128 | 1.75 | 1.02 | 1.21 | 1.14 | 1.17 | -0.33 |

## Return

Quadrature with 384 samples per diameter, compared with 192.

| Arm | N | G | L | E | M | Shape | Signed | ΔE | ΔM |
|---|---|---|---|---|---|---|---|---|---|
| plain | 32 | 99 | 112 | 0.119180 | 0.241805 | 0.360985 | -0.122625 | -0.000025 | -0.000025 |
| plain | 64 | 298 | 385 | 0.052316 | 0.096457 | 0.148773 | -0.044140 | -0.000011 | -0.000011 |
| plain | 128 | 632 | 1162 | 0.017933 | 0.039387 | 0.057320 | -0.021454 | -0.000093 | -0.000093 |
| projection | 32 | 33 | 72 | 0.032619 | 0.150512 | 0.183132 | -0.117893 | -0.000004 | -0.000004 |
| projection | 64 | 137 | 253 | 0.028431 | 0.061661 | 0.090092 | -0.033230 | -0.000023 | -0.000023 |
| projection | 128 | 522 | 856 | 0.014778 | 0.028119 | 0.042898 | -0.013341 | -0.000102 | -0.000102 |

| Arm | N | p(G) | p(L) | p(E) | p(M) | p(shape) | p(signed) |
|---|---|---|---|---|---|---|---|
| plain | 32 to 64 | 1.41 | 1.22 | 1.19 | 1.33 | 1.28 | 1.47 |
| plain | 64 to 128 | 1.92 | 1.41 | 1.54 | 1.29 | 1.38 | 1.04 |
| projection | 32 to 64 | 0.95 | 1.19 | 0.20 | 1.29 | 1.02 | 1.83 |
| projection | 64 to 128 | 1.07 | 1.24 | 0.94 | 1.13 | 1.07 | 1.32 |
