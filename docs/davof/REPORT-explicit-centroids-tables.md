# Explicit-centroid ringLinear (ringLinearExplicitCentroids): static check, PLIC, G3 and G3x, three interleaved repeats, profiling on (roundE)

Jobs and nodes (transport): S3_N64_co0.5 57809748 mpsd0001; S1_N64 57809749 mpsd0002; D_N64 57809750 mpsd0002; M2_S3_pert_N64 57809751 mpsd0003; M2_D_pert_N64 57809752 mpsd0003; M3_S3_poly_N64 57809753 mpsd0003; M1_2D_N128 57809754 mpsd0001. Static check: 57809747 mpsd0001.
md5 (first 8 characters): libleiaDavof.so 9d0e059f, davofAdvectorFoam ff0180aa, davofTestCorrector 831ad09c (the static job's library 9d0e059f). Date: 2026-12-01. Branch davof-iso-locate. Run directories /work/scratch/tm83tomy/davof/agents/iterlin/roundE/<case>/<row>_r<k>; setups copied from kgrad/<case>/{PLIC,G3}; G3x = G3 plus `ringLinearExplicitCentroids true;` after `ringLinearGradAlpha true;`; profiling active true; run order PLIC, G3, G3x, three times, one job per case.

## Table 0: static check, ringLinear kernelWidth 1.0 gradAlpha, 20 passes from the start-B state of N64 (|n - n_e|, E = explicitCentroids, G = existing gradAlpha logs)

| state K | pass | interface cells E | interface cells G | L1 E | L1 G | Linf E | Linf G |
|---|---|---|---|---|---|---|---|
| 1000 | 1 | 1760 | 1760 | 0.00139266 | 0.00125043 | 0.00420176 | 0.00444434 |
| 1000 | 20 | 1760 | 1760 | 0.00100495 | 0.000879851 | 0.00320814 | 0.00288893 |
| 2101 | 1 | 2082 | 2082 | 0.0121446 | 0.0124214 | 0.198609 | 0.202315 |
| 2101 | 20 | 2082 | 2082 | 0.0117323 | 0.0121805 | 0.198798 | 0.2087 |
| 2006 | 1 | 4016 | 4016 | 0.105912 | 0.106328 | 1.99895 | 1.98976 |
| 2006 | 20 | 4016 | 4016 | 0.0897446 | 0.0863547 | 1.99913 | 1.9979 |

## Table 1: transport rows (repeat 1 of each row; values identical across the three repeats: last column of Table 2)

| tag | row | status | steps | t of last E line | E_shape | E_mass | E_bound | min alpha | max alpha - 1 | cells alpha in (1e-8,1-1e-8) at t=0 / end | davof interface cells first / last step (log) | cells with a plane at end (reconstructionError) | L1 abs(n-n_e) end | L1 (1-n.n_e) end | Linf abs(n-n_e) end | negW max | y=0 max / last step | ExecutionTime s | ClockTime s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S3_N64_co0.5 | PLIC | completed | 576 | 3 | 0.001312 | 1.715e-11 | 6.682e-06 | -0.000343 | 0.0002226 | 1760 / 1877 | - | 1877 | 0.1378 | 0.01252 | 0.3877 | - | - / - | 35.39 | 36 |
| S3_N64_co0.5 | G3 | completed | 576 | 3 | 0.001185 | 7.28e-11 | 9.527e-06 | -0.0006085 | 5.539e-05 | 1760 / 1867 | 1760 / 1859 | 1867 | 0.1234 | 0.01022 | 0.4851 | 21 | 0 / 0 | 22.96 | 24 |
| S3_N64_co0.5 | G3x | completed | 576 | 3 | 0.001169 | 6.704e-11 | 9.675e-06 | -0.0005953 | 4.74e-05 | 1760 / 1862 | 1760 / 1852 | 1862 | 0.1218 | 0.009966 | 0.4853 | 30 | 0 / 0 | 18.49 | 19 |
| S1_N64 | PLIC | completed | 192 | 1 | 8.384e-05 | 8.738e-12 | 1.51e-06 | -0.0003124 | 3.051e-05 | 1760 / 1855 | - | 1855 | 0.02284 | 0.0004707 | 0.2184 | - | - / - | 11.6 | 12 |
| S1_N64 | G3 | completed | 192 | 1 | 8.161e-05 | 8.996e-15 | 1.03e-06 | -7.717e-05 | 1.351e-05 | 1760 / 1863 | 1760 / 1852 | 1863 | 0.0112 | 0.0002693 | 0.4491 | 4 | 0 / 0 | 9.24 | 9 |
| S1_N64 | G3x | completed | 192 | 1 | 8.09e-05 | 6.174e-15 | 1.385e-06 | -8.561e-05 | 1.4e-05 | 1760 / 1865 | 1760 / 1852 | 1865 | 0.01353 | 0.0003535 | 0.4505 | 6 | 0 / 0 | 8.13 | 8 |
| D_N64 | PLIC | completed | 960 | 3 | 0.002979 | 1.093e-16 | 1.335e-08 | -0.0002052 | 0.0003089 | 1730 / 2755 | - | 2755 | 0.5968 | 0.3477 | 2 | - | - / - | 51.21 | 51 |
| D_N64 | G3 | completed | 960 | 3 | 0.002956 | 1.995e-16 | 1.737e-06 | -0.0002491 | 0.0008965 | 1730 / 2555 | 1730 / 2578 | 2555 | 0.523 | 0.298 | 2 | 161 | 2 / 0 | 38.32 | 39 |
| D_N64 | G3x | completed | 960 | 3 | 0.002554 | 1.145e-16 | 1.246e-07 | -1.084e-05 | 3.195e-05 | 1730 / 2636 | 1730 / 2670 | 2636 | 0.5412 | 0.3138 | 1.999 | 361 | 3 / 0 | 35.63 | 36 |
| M2_S3_pert_N64 | PLIC | completed | 576 | 3 | 0.001317 | 6.606e-07 | 0.0008379 | -0.0008102 | 0.008291 | 1760 / 2138 | - | 2025 | 0.1484 | 0.01486 | 0.7431 | - | - / - | 56.32 | 56 |
| M2_S3_pert_N64 | G3 | completed | 576 | 3 | 0.00119 | 6.919e-07 | 0.0009721 | -0.0002887 | 0.006982 | 1760 / 2117 | 1760 / 2104 | 2117 | 0.1373 | 0.0148 | 1.085 | 35 | 0 / 0 | 28.34 | 29 |
| M2_S3_pert_N64 | G3x | completed | 576 | 3 | 0.001174 | 6.84e-07 | 0.0009723 | -0.0003242 | 0.004812 | 1760 / 2110 | 1760 / 2114 | 2110 | 0.1335 | 0.01354 | 0.9582 | 50 | 1 / 0 | 23.88 | 24 |
| M2_D_pert_N64 | PLIC | completed | 960 | 3 | 0.003159 | 2.001e-06 | 0.003499 | -0.0001973 | 0.007754 | 1745 / 3152 | - | 3013 | 0.6236 | 0.3642 | 2 | - | - / - | 81.17 | 82 |
| M2_D_pert_N64 | G3 | completed | 960 | 3 | 0.002866 | 1.697e-06 | 0.005086 | -0.0001008 | 0.007676 | 1745 / 2648 | 1745 / 2654 | 2645 | 0.4938 | 0.2724 | 2 | 166 | 0 / 0 | 44.13 | 45 |
| M2_D_pert_N64 | G3x | completed | 960 | 3 | 0.002737 | 1.618e-06 | 0.003114 | -8.023e-05 | 0.007665 | 1745 / 2706 | 1745 / 2715 | 2705 | 0.5056 | 0.2897 | 2 | 431 | 2 / 0 | 39.26 | 40 |
| M3_S3_poly_N64 | PLIC | completed | 576 | 3 | 0.00133 | 1.231e-12 | 2.22e-16 | -3.7e-17 | 8.882e-16 | 1562 / 1717 | - | 1717 | 0.1412 | 0.01313 | 0.3816 | - | - / - | 54.22 | 55 |
| M3_S3_poly_N64 | G3 | completed | 576 | 3 | 0.001401 | 1.503e-12 | 2.22e-16 | -7.107e-09 | 8.882e-16 | 1562 / 1745 | 1562 / 1720 | 1745 | 0.1392 | 0.01252 | 0.447 | 10 | 0 / 0 | 44.97 | 46 |
| M3_S3_poly_N64 | G3x | completed | 576 | 3 | 0.001383 | 1.972e-12 | 2.22e-16 | -3.694e-17 | 8.882e-16 | 1562 / 1748 | 1562 / 1716 | 1748 | 0.1375 | 0.01222 | 0.4463 | 5 | 0 / 0 | 37.05 | 38 |
| M1_2D_N128 | PLIC | completed | 2662 | 7.999 | 2.244e-05 | 2.168e-19 | 1.457e-07 | -0.0005077 | 0.001146 | 156 / 183 | - | 183 | 0.1853 | 0.07107 | 1.996 | - | - / - | 11.01 | 11 |
| M1_2D_N128 | G3 | completed | 2662 | 7.999 | 2.676e-05 | 7.589e-19 | 1.354e-06 | -0.000427 | 0.0001981 | 156 / 210 | 156 / 211 | 210 | 0.2822 | 0.1452 | 2 | 10 | 0 / 0 | 7.03 | 7 |
| M1_2D_N128 | G3x | completed | 2662 | 7.999 | 1.839e-05 | 9.758e-19 | 1.023e-06 | -0.0004258 | 0.0003215 | 156 / 194 | 156 / 193 | 194 | 0.1781 | 0.1044 | 2 | 6 | 2 / 0 | 5.74 | 6 |

Ratios of E_shape

| case | G3x/G3 | G3x/PLIC | G3/PLIC |
|---|---|---|---|
| S3_N64_co0.5 | 0.98693 | 0.8913 | 0.90311 |
| S1_N64 | 0.99131 | 0.96504 | 0.9735 |
| D_N64 | 0.86381 | 0.85734 | 0.99251 |
| M2_S3_pert_N64 | 0.98674 | 0.8918 | 0.90379 |
| M2_D_pert_N64 | 0.9552 | 0.86654 | 0.90719 |
| M3_S3_poly_N64 | 0.98733 | 1.04 | 1.0533 |
| M1_2D_N128 | 0.68714 | 0.81939 | 1.1925 |

## Table 2: ExecutionTime (s) of the repeats

| case | row | r1 | r2 | r3 | median | min | (max-min)/median | E_shape identical across repeats | G3 E_shape equals roundT (all digits) |
|---|---|---|---|---|---|---|---|---|---|
| S3_N64_co0.5 | PLIC | 35.39 | 33.07 | 30.26 | 33.07 | 30.26 | 0.1551 | yes | - |
| S3_N64_co0.5 | G3 | 22.96 | 20.44 | 19.02 | 20.44 | 19.02 | 0.1928 | yes | yes |
| S3_N64_co0.5 | G3x | 18.49 | 16.63 | 16.71 | 16.71 | 16.63 | 0.1113 | yes | - |
| S1_N64 | PLIC | 11.6 | 11.45 | 11.79 | 11.6 | 11.45 | 0.02931 | yes | - |
| S1_N64 | G3 | 9.24 | 9.23 | 9.32 | 9.24 | 9.23 | 0.00974 | yes | yes |
| S1_N64 | G3x | 8.13 | 8.65 | 7.96 | 8.13 | 7.96 | 0.08487 | yes | - |
| D_N64 | PLIC | 51.21 | 52.46 | 48.7 | 51.21 | 48.7 | 0.07342 | yes | - |
| D_N64 | G3 | 38.32 | 36.78 | 36.85 | 36.85 | 36.78 | 0.04179 | yes | yes |
| D_N64 | G3x | 35.63 | 33.56 | 32.57 | 33.56 | 32.57 | 0.09118 | yes | - |
| M2_S3_pert_N64 | PLIC | 56.32 | 55.61 | 55.39 | 55.61 | 55.39 | 0.01672 | yes | - |
| M2_S3_pert_N64 | G3 | 28.34 | 30.08 | 31.16 | 30.08 | 28.34 | 0.09375 | yes | yes |
| M2_S3_pert_N64 | G3x | 23.88 | 23.83 | 21.49 | 23.83 | 21.49 | 0.1003 | yes | - |
| M2_D_pert_N64 | PLIC | 81.17 | 82.31 | 81.57 | 81.57 | 81.17 | 0.01398 | yes | - |
| M2_D_pert_N64 | G3 | 44.13 | 47.17 | 44.33 | 44.33 | 44.13 | 0.06858 | yes | yes |
| M2_D_pert_N64 | G3x | 39.26 | 36.68 | 33.65 | 36.68 | 33.65 | 0.1529 | yes | - |
| M3_S3_poly_N64 | PLIC | 54.22 | 55.79 | 47.79 | 54.22 | 47.79 | 0.1475 | yes | - |
| M3_S3_poly_N64 | G3 | 44.97 | 42.63 | 36.21 | 42.63 | 36.21 | 0.2055 | yes | yes |
| M3_S3_poly_N64 | G3x | 37.05 | 35.34 | 31.32 | 35.34 | 31.32 | 0.1621 | yes | - |
| M1_2D_N128 | PLIC | 11.01 | 11.58 | 12.26 | 11.58 | 11.01 | 0.1079 | yes | - |
| M1_2D_N128 | G3 | 7.03 | 6.03 | 7.36 | 7.03 | 6.03 | 0.1892 | yes | yes |
| M1_2D_N128 | G3x | 5.74 | 5.01 | 4.79 | 5.01 | 4.79 | 0.1896 | yes | - |

Ratios

| case | median G3/PLIC | median G3x/PLIC | median G3x/G3 | min G3/PLIC | min G3x/PLIC | min G3x/G3 |
|---|---|---|---|---|---|---|
| S3_N64_co0.5 | 0.61808 | 0.50529 | 0.81751 | 0.62855 | 0.54957 | 0.87434 |
| S1_N64 | 0.79655 | 0.70086 | 0.87987 | 0.80611 | 0.6952 | 0.86241 |
| D_N64 | 0.71959 | 0.65534 | 0.91072 | 0.75524 | 0.66879 | 0.88554 |
| M2_S3_pert_N64 | 0.54091 | 0.42852 | 0.79222 | 0.51164 | 0.38798 | 0.75829 |
| M2_D_pert_N64 | 0.54346 | 0.44968 | 0.82743 | 0.54367 | 0.41456 | 0.76252 |
| M3_S3_poly_N64 | 0.78624 | 0.65179 | 0.82899 | 0.75769 | 0.65537 | 0.86495 |
| M1_2D_N128 | 0.60708 | 0.43264 | 0.71266 | 0.54768 | 0.43506 | 0.79436 |

## Table 3: profiling entries of the median repeat (processor0, last time with a file)

### S3_N64_co0.5 PLIC (repeat 2; profiling at t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.038666495 | 0.021722304 |
| 2 | 1 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.021722304 | 0 |
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 28.615541 | 26.542862 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 576 | 22.228068 | 6.3708569 |
| 10 | 9 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 576 | 1.6423533 | 0.46040787 |
| 11 | 10 | void Foam::reconstruction::plicRDF::interpolateNormal() | 576 | 0.46040787 | 0 |
| 12 | 9 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1611 | 1.3848358 | 0 |
| 13 | 9 | void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 1611 | 3.3436678 | 0 |

### S3_N64_co0.5 G3 (repeat 2; profiling at t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.040067532 | 0.034272132 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000355476 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.033916656 | 0.033856879 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.033856879 | 0.029268893 |
| 5 | 4 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 1 | 0.029268893 | 0 |
| 11 | 10 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 14.573504 | 12.669629 |
| 12 | 11 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 576 | 8.5907143 | 6.4935862 |
| 13 | 12 | void Foam::reconstruction::davof::formAreaNormal() | 576 | 0.26548257 | 0 |
| 14 | 12 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 576 | 6.2281037 | 6.1847193 |
| 15 | 14 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 576 | 6.1847193 | 1.6913112 |
| 16 | 15 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 576 | 1.6913112 | 0 |
| 21 | 10 | bool Foam::reconstruction::davof::correctFaceFractions() | 576 | 0.000195852 | 0 |

### S3_N64_co0.5 G3x (repeat 3; profiling at t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.035112749 | 0.029337007 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000383377 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.02895363 | 0.028875935 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.028875935 | 0 |
| 10 | 9 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 11.259329 | 9.5020661 |
| 11 | 10 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 576 | 5.72063 | 3.7126466 |
| 12 | 11 | void Foam::reconstruction::davof::formAreaNormal() | 576 | 0.25081507 | 0 |
| 13 | 11 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 576 | 3.4618316 | 3.4236749 |
| 14 | 13 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 576 | 3.4236749 | 0 |
| 19 | 9 | bool Foam::reconstruction::davof::correctFaceFractions() | 576 | 0.000121569 | 0 |

### S1_N64 PLIC (repeat 1; profiling at t = 0.9999999999)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.03946263 | 0.021209943 |
| 2 | 1 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.021209943 | 0 |
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 192 | 8.2937008 | 7.3285506 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 192 | 5.7478649 | 1.4057612 |
| 10 | 9 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 192 | 0.53406021 | 0.14115574 |
| 11 | 10 | void Foam::reconstruction::plicRDF::interpolateNormal() | 192 | 0.14115574 | 0 |
| 12 | 9 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 397 | 0.095350255 | 0 |
| 13 | 9 | void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 397 | 0.77635074 | 0 |

### S1_N64 G3 (repeat 1; profiling at t = 0.9999999999)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.038105916 | 0.030090753 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.00082395 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.029266803 | 0.029197994 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.029197994 | 0.024642745 |
| 5 | 4 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 1 | 0.024642745 | 0 |
| 11 | 10 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 192 | 5.3604938 | 4.4268933 |
| 12 | 11 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 192 | 2.8827941 | 2.1262779 |
| 13 | 12 | void Foam::reconstruction::davof::formAreaNormal() | 192 | 0.11791722 | 0 |
| 14 | 12 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 192 | 2.0083606 | 1.9979383 |
| 15 | 14 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 192 | 1.9979383 | 0.4972203 |
| 16 | 15 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 192 | 0.4972203 | 0 |
| 21 | 10 | bool Foam::reconstruction::davof::correctFaceFractions() | 192 | 5.8713e-05 | 0 |

### S1_N64 G3x (repeat 1; profiling at t = 0.9999999999)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.034356131 | 0.028593148 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000326036 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.028267112 | 0.028200553 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.028200553 | 0 |
| 10 | 9 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 192 | 4.444119 | 3.5356407 |
| 11 | 10 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 192 | 2.0293069 | 1.288216 |
| 12 | 11 | void Foam::reconstruction::davof::formAreaNormal() | 192 | 0.11960378 | 0 |
| 13 | 11 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 192 | 1.1686122 | 1.1592909 |
| 14 | 13 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 192 | 1.1592909 | 0 |
| 19 | 9 | bool Foam::reconstruction::davof::correctFaceFractions() | 192 | 7.3606e-05 | 0 |

### D_N64 PLIC (repeat 1; profiling at t = 3)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.043315495 | 0.03369523 |
| 2 | 1 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.03369523 | 0 |
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 32.976108 | 30.609831 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 960 | 25.842202 | 10.724356 |
| 10 | 9 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 960 | 4.8765209 | 2.5764926 |
| 11 | 10 | void Foam::reconstruction::plicRDF::interpolateNormal() | 960 | 2.5764926 | 0 |
| 12 | 9 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 2051 | 2.9518675 | 0 |
| 13 | 9 | void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 2051 | 2.8959679 | 0 |

### D_N64 G3 (repeat 3; profiling at t = 3)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.034744188 | 0.029923251 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000213716 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.029709535 | 0.029629688 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.029629688 | 0.023338502 |
| 5 | 4 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 1 | 0.023338502 | 0 |
| 11 | 10 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 18.366381 | 16.233245 |
| 12 | 11 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 960 | 12.211133 | 8.7344011 |
| 13 | 12 | void Foam::reconstruction::davof::formAreaNormal() | 960 | 0.4006947 | 0 |
| 14 | 12 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 960 | 8.3337064 | 8.2819566 |
| 15 | 14 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 960 | 8.2819566 | 1.8994324 |
| 16 | 15 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 960 | 1.8994324 | 0 |
| 21 | 10 | bool Foam::reconstruction::davof::correctFaceFractions() | 960 | 0.000340896 | 0 |

### D_N64 G3x (repeat 2; profiling at t = 3)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.03091166 | 0.026065432 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000178997 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.025886435 | 0.025806649 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.025806649 | 0 |
| 10 | 9 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 14.998939 | 12.835666 |
| 11 | 10 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 960 | 8.8027662 | 5.1069998 |
| 12 | 11 | void Foam::reconstruction::davof::formAreaNormal() | 960 | 0.40960206 | 0 |
| 13 | 11 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 960 | 4.6973977 | 4.6439047 |
| 14 | 13 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 960 | 4.6439047 | 0 |
| 19 | 9 | bool Foam::reconstruction::davof::correctFaceFractions() | 960 | 0.000294349 | 0 |

### M2_S3_pert_N64 PLIC (repeat 2; profiling at t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.042889505 | 0.022276017 |
| 2 | 1 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.022276017 | 0 |
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 51.143624 | 49.359498 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 576 | 44.264911 | 10.51349 |
| 10 | 9 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 576 | 1.7857506 | 0.48336033 |
| 11 | 10 | void Foam::reconstruction::plicRDF::interpolateNormal() | 576 | 0.48336033 | 0 |
| 12 | 9 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 2766 | 2.2886917 | 0 |
| 13 | 9 | void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 2766 | 6.4390477 | 0 |

### M2_S3_pert_N64 G3 (repeat 2; profiling at t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.049626043 | 0.039677533 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000582178 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.039095355 | 0.039025248 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.039025248 | 0.031148307 |
| 5 | 4 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 1 | 0.031148307 | 0 |
| 11 | 10 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 24.179158 | 22.087591 |
| 12 | 11 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 576 | 17.342291 | 11.080858 |
| 13 | 12 | void Foam::reconstruction::davof::formAreaNormal() | 576 | 0.27512475 | 0 |
| 14 | 12 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 576 | 10.805734 | 10.744233 |
| 15 | 14 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 576 | 10.744233 | 1.8261772 |
| 16 | 15 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 576 | 1.8261772 | 0 |
| 21 | 10 | bool Foam::reconstruction::davof::correctFaceFractions() | 576 | 0.00022716 | 0 |

### M2_S3_pert_N64 G3x (repeat 2; profiling at t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.04141427 | 0.032503279 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000339523 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.032163756 | 0.032087141 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.032087141 | 0 |
| 10 | 9 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 17.981842 | 15.869788 |
| 11 | 10 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 576 | 10.886233 | 4.4260401 |
| 12 | 11 | void Foam::reconstruction::davof::formAreaNormal() | 576 | 0.27672267 | 0 |
| 13 | 11 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 576 | 4.1493175 | 4.0941608 |
| 14 | 13 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 576 | 4.0941608 | 0 |
| 19 | 9 | bool Foam::reconstruction::davof::correctFaceFractions() | 576 | 0.000259914 | 0 |

### M2_D_pert_N64 PLIC (repeat 3; profiling at t = 3)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.042921223 | 0.034142698 |
| 2 | 1 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.034142698 | 0 |
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 65.193667 | 63.574876 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 960 | 59.149799 | 19.586268 |
| 10 | 9 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 960 | 5.1243346 | 2.8228583 |
| 11 | 10 | void Foam::reconstruction::plicRDF::interpolateNormal() | 960 | 2.8228583 | 0 |
| 12 | 9 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 4522 | 7.1533679 | 0 |
| 13 | 9 | void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 4522 | 7.3085654 | 0 |

### M2_D_pert_N64 G3 (repeat 3; profiling at t = 3)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.044091999 | 0.034776141 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000123811 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.03465233 | 0.034574254 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.034574254 | 0.023855325 |
| 5 | 4 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 1 | 0.023855325 | 0 |
| 11 | 10 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 27.224834 | 25.63044 |
| 12 | 11 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 960 | 21.485189 | 13.481749 |
| 13 | 12 | void Foam::reconstruction::davof::formAreaNormal() | 960 | 0.26712039 | 0 |
| 14 | 12 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 960 | 13.214628 | 13.150594 |
| 15 | 14 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 960 | 13.150594 | 2.0377419 |
| 16 | 15 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 960 | 2.0377419 | 0 |
| 21 | 10 | bool Foam::reconstruction::davof::correctFaceFractions() | 960 | 0.000265947 | 0 |

### M2_D_pert_N64 G3x (repeat 2; profiling at t = 3)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.037545621 | 0.02779544 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000265614 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.027529826 | 0.027441456 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.027441456 | 0 |
| 10 | 9 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 19.235901 | 17.65918 |
| 11 | 10 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 960 | 13.427807 | 5.1382101 |
| 12 | 11 | void Foam::reconstruction::davof::formAreaNormal() | 960 | 0.26188472 | 0 |
| 13 | 11 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 960 | 4.8763254 | 4.8170674 |
| 14 | 13 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 960 | 4.8170674 | 0 |
| 19 | 9 | bool Foam::reconstruction::davof::correctFaceFractions() | 960 | 0.000305782 | 0 |

### M3_S3_poly_N64 PLIC (repeat 1; profiling at t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.12661626 | 0.059783841 |
| 2 | 1 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.059783841 | 0 |
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 45.70857 | 42.100024 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 576 | 30.757481 | 8.2981734 |
| 10 | 9 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 576 | 6.079552 | 0.94908805 |
| 11 | 10 | void Foam::reconstruction::plicRDF::interpolateNormal() | 576 | 0.94908805 | 0 |
| 12 | 9 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1212 | 1.0652223 | 0 |
| 13 | 9 | void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 1212 | 1.1533991 | 0 |

### M3_S3_poly_N64 G3 (repeat 2; profiling at t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.10260762 | 0.089167168 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000661776 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.088505392 | 0.088456434 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.088456434 | 0.079546031 |
| 5 | 4 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 1 | 0.079546031 | 0 |
| 11 | 10 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 31.511207 | 28.418495 |
| 12 | 11 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 576 | 17.027071 | 11.854367 |
| 13 | 12 | void Foam::reconstruction::davof::formAreaNormal() | 576 | 0.41245962 | 0 |
| 14 | 12 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 576 | 11.441908 | 11.409454 |
| 15 | 14 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 576 | 11.409454 | 3.6414732 |
| 16 | 15 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 576 | 3.6414732 | 0 |
| 21 | 10 | bool Foam::reconstruction::davof::correctFaceFractions() | 576 | 0.000232339 | 0 |

### M3_S3_poly_N64 G3x (repeat 2; profiling at t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.096103876 | 0.082553657 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000645754 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.081907903 | 0.081857314 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.081857314 | 0 |
| 10 | 9 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 24.773757 | 21.306713 |
| 11 | 10 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 576 | 10.498816 | 5.623854 |
| 12 | 11 | void Foam::reconstruction::davof::formAreaNormal() | 576 | 0.44689438 | 0 |
| 13 | 11 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 576 | 5.1769596 | 5.147849 |
| 14 | 13 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 576 | 5.147849 | 0 |
| 19 | 9 | bool Foam::reconstruction::davof::correctFaceFractions() | 576 | 0.00031901 | 0 |

### M1_2D_N128 PLIC (repeat 2; profiling at t = 7.9987980761043)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.002608397 | 0.001103518 |
| 2 | 1 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.001103518 | 0 |
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 2662 | 10.97685 | 10.609028 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 2662 | 8.8799377 | 2.0739311 |
| 10 | 9 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 2662 | 0.86382062 | 0.33692707 |
| 11 | 10 | void Foam::reconstruction::plicRDF::interpolateNormal() | 2662 | 0.33692707 | 0 |
| 12 | 9 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 7619 | 0.65910674 | 0 |
| 13 | 9 | void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 7619 | 0.55100372 | 0 |

### M1_2D_N128 G3 (repeat 1; profiling at t = 7.9987980761043)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.00328268 | 0.002675138 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 2.1194e-05 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.002653944 | 0.002648166 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.002648166 | 0.002159781 |
| 5 | 4 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 1 | 0.002159781 | 0 |
| 11 | 10 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 2662 | 5.7480731 | 5.433052 |
| 12 | 11 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 2662 | 3.7044337 | 2.2968531 |
| 13 | 12 | void Foam::reconstruction::davof::formAreaNormal() | 2662 | 0.05586989 | 0 |
| 14 | 12 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 2662 | 2.2409833 | 2.2136158 |
| 15 | 14 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 2662 | 2.2136158 | 0.53447061 |
| 16 | 15 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 2662 | 0.53447061 | 0 |
| 21 | 10 | bool Foam::reconstruction::davof::correctFaceFractions() | 2662 | 0.000531495 | 0 |

### M1_2D_N128 G3x (repeat 2; profiling at t = 7.9987980761043)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.002473475 | 0.001927969 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 1.6104e-05 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.001911865 | 0.001906093 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.001906093 | 0 |
| 10 | 9 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 2662 | 3.9286675 | 3.6708327 |
| 11 | 10 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 2662 | 2.2453221 | 0.96638677 |
| 12 | 11 | void Foam::reconstruction::davof::formAreaNormal() | 2662 | 0.040386402 | 0 |
| 13 | 11 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 2662 | 0.92600037 | 0.90105893 |
| 14 | 13 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 2662 | 0.90105893 | 0 |
| 19 | 9 | bool Foam::reconstruction::davof::correctFaceFractions() | 2662 | 0.000445036 | 0 |

## Table 4: totalTime of the reconstruct entry under isoAdvection::advect (the entry with one call per step) and of isoAdvection::advect (s, median repeat) and ratios

| case | rec PLIC | rec G3 | rec G3x | advect PLIC | advect G3 | advect G3x | rec G3x/G3 | rec G3x/PLIC |
|---|---|---|---|---|---|---|---|---|
| S3_N64_co0.5 | 22.2281 | 8.59071 | 5.72063 | 28.6155 | 14.5735 | 11.2593 | 0.66591 | 0.25736 |
| S1_N64 | 5.74786 | 2.88279 | 2.02931 | 8.2937 | 5.36049 | 4.44412 | 0.70394 | 0.35305 |
| D_N64 | 25.8422 | 12.2111 | 8.80277 | 32.9761 | 18.3664 | 14.9989 | 0.72088 | 0.34064 |
| M2_S3_pert_N64 | 44.2649 | 17.3423 | 10.8862 | 51.1436 | 24.1792 | 17.9818 | 0.62773 | 0.24593 |
| M2_D_pert_N64 | 59.1498 | 21.4852 | 13.4278 | 65.1937 | 27.2248 | 19.2359 | 0.62498 | 0.22701 |
| M3_S3_poly_N64 | 30.7575 | 17.0271 | 10.4988 | 45.7086 | 31.5112 | 24.7738 | 0.6166 | 0.34134 |
| M1_2D_N128 | 8.87994 | 3.70443 | 2.24532 | 10.9768 | 5.74807 | 3.92867 | 0.60612 | 0.25285 |

## Table 5: positionings and cuts per cell (300th line `davof: <N> interface cells`, or the last; repeat 1)

| case | row | line no. of lines | interface cells | positionings | cuts per cell |
|---|---|---|---|---|---|
| S3_N64_co0.5 | G3 | 300 of 578 | 3998 | 7996 | 2.9848674337168584 |
| S3_N64_co0.5 | G3x | 300 of 578 | 4034 | 4034 | 3.0136341100644524 |
| S1_N64 | G3 | 194 of 194 | 1863 | 3726 | 3.1873322597960279 |
| S1_N64 | G3x | 194 of 194 | 1865 | 1865 | 3.2021447721179626 |
| D_N64 | G3 | 300 of 962 | 5310 | 10620 | 3.154990583804143 |
| D_N64 | G3x | 300 of 962 | 5310 | 5310 | 3.118267419962335 |
| M2_S3_pert_N64 | G3 | 300 of 578 | 4098 | 8196 | 8.5664958516349436 |
| M2_S3_pert_N64 | G3x | 300 of 578 | 4146 | 4146 | 8.5154365653642063 |
| M2_D_pert_N64 | G3 | 300 of 962 | 5423 | 10846 | 8.8560759727088332 |
| M2_D_pert_N64 | G3x | 300 of 962 | 5426 | 5426 | 8.8886841135274608 |
| M3_S3_poly_N64 | G3 | 300 of 578 | 3816 | 7632 | 3.196409853249476 |
| M3_S3_poly_N64 | G3x | 300 of 578 | 3814 | 3814 | 3.2013633980073415 |
| M1_2D_N128 | G3 | 300 of 2664 | 390 | 780 | 2.6948717948717951 |
| M1_2D_N128 | G3x | 300 of 2664 | 390 | 390 | 2.7205128205128206 |
