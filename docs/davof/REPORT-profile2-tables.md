# Profile 2: cost reductions without change of results (roundO)

Branch davof-iso-locate. Jobs: build 57860436 (mpsd0001); check Task 2 57860475 (mpsd0001); jet 57860476 (mpsd0003); timing S3_N64_co0.5 57860477 (mpsd0010); M3_S3_poly_N64 57860479 (mpsd0011); D_N64 57860478 (mpsd0010). md5 (8 characters): libleiaDavof.so c28e7b86, davofAdvectorFoam ff0180aa, davofInterIsoFoam 22a0f1f4.

## Task 2: results unchanged (G6x rows, E_shape and E_mass, all digits, against roundXa)

```
CASE S3_N64_co0.5 rc=0: ExecutionTime = 19.629999999999999 s  ClockTime = 20 s  timeStepTime = 0.17999999999999972 s
  S3_N64_co0.5/G6x
    E_shape 1.16911279498939868e-03  E_mass 1.17452922387961678e-13  E_bound 1.03517298300391642e-09
  chk/S3_N64_co0.5
    E_shape 1.16911279498939868e-03  E_mass 1.17452922387961678e-13  E_bound 1.03517298300391642e-09
  E_shape and E_mass all digits equal: yes
CASE D_N64 rc=0: ExecutionTime = 33.759999999999998 s  ClockTime = 34 s  timeStepTime = 0.17999999999999972 s
  D_N64/G6x
    E_shape 2.55296042738448062e-03  E_mass 2.67147415300428293e-16  E_bound 2.22044604925031308e-16
  chk/D_N64
    E_shape 2.55296042738448062e-03  E_mass 2.67147415300428293e-16  E_bound 2.22044604925031308e-16
  E_shape and E_mass all digits equal: yes
CASE M1_2D_N128 rc=0: ExecutionTime = 5.1500000000000004 s  ClockTime = 5 s  timeStepTime = 0.020000000000000462 s
  M1_2D_N128/G6x
    E_shape 1.79324092706984477e-05  E_mass 0.00000000000000000e+00  E_bound 1.47239748828085650e-08
  chk/M1_2D_N128
    E_shape 1.79324092706984477e-05  E_mass 0.00000000000000000e+00  E_bound 1.47239748828085650e-08
  E_shape and E_mass all digits equal: yes
CASE M2_S3_pert_N64 rc=0: ExecutionTime = 24.379999999999999 s  ClockTime = 24 s  timeStepTime = 0.17999999999999972 s
  M2_S3_pert_N64/G6x
    E_shape 1.17458162689298594e-03  E_mass 6.83816932132638722e-07  E_bound 9.70572202354968994e-04
  chk/M2_S3_pert_N64
    E_shape 1.17458162689298594e-03  E_mass 6.83816932132638722e-07  E_bound 9.70572202354968994e-04
  E_shape and E_mass all digits equal: yes
CASE M3_S3_poly_N64 rc=0: ExecutionTime = 40.990000000000002 s  ClockTime = 42 s  timeStepTime = 0.30000000000000426 s
  M3_S3_poly_N64/G6x
    E_shape 1.38283474481755886e-03  E_mass 1.97158088466320436e-12  E_bound 2.22044604925031308e-16
  chk/M3_S3_poly_N64
    E_shape 1.38283474481755886e-03  E_mass 1.97158088466320436e-12  E_bound 2.22044604925031308e-16
  E_shape and E_mass all digits equal: yes
```

Two-phase solver jgz (jet, endTime 2e-4) against roundP/jet/jgy, lines `Phase-1 volume fraction` and `DICPCG` of the first 200 steps:
```
jgz rc 0 Tue Dec  1 18:14:45 CET 2026 ExecutionTime = 159.79 s  ClockTime = 161 s
jgy selected lines 1601
jgz selected lines 1601
diff Phase-1+DICPCG first 200 steps: 0
```

## Task 3: timing, ExecutionTime (s), three repeats

| case | row | r1 | r2 | r3 | median | min |
|---|---|---|---|---|---|---|
| S3_N64_co0.5 | PLIC | 38.29 | 39.02 | 39.53 | 39.02 | 38.29 |
| S3_N64_co0.5 | G3x | 20.27 | 21.02 | 20.35 | 20.35 | 20.27 |
| M3_S3_poly_N64 | PLIC | 56.40 | 63.12 | 61.06 | 61.06 | 56.40 |
| M3_S3_poly_N64 | G3x | 35.31 | 39.21 | 38.58 | 38.58 | 35.31 |
| D_N64 | PLIC | 59.09 | 58.97 | 57.82 | 58.97 | 57.82 |
| D_N64 | G3x | 43.16 | 37.49 | 37.16 | 37.49 | 37.16 |

| case | median G3x/PLIC | min G3x/PLIC |
|---|---|---|
| S3_N64_co0.5 | 0.5215 | 0.5294 |
| M3_S3_poly_N64 | 0.6318 | 0.6261 |
| D_N64 | 0.6357 | 0.6427 |

## Profiling entries (processor0, last time), median repeat

### S3_N64_co0.5 PLIC (repeat 2, t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 33.8188 | 32.0254 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 576 | 26.8564 | 7.66748 |

### S3_N64_co0.5 G3x (repeat 3, t = 2.9999999998), totalTime >= 0.05 s

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 20.7059 | 19.688 |
| 16 | 0 | time.run() G3x_r3processor0 | 576 | 18.5834 | 14.971 |
| 17 | 16 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 13.872 | 12.1761 |
| 18 | 17 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 576 | 7.03477 | 7.02954 |
| 19 | 18 | davof::reconstruct::A areaNormal and cells | 576 | 0.234641 | 0.203979 |
| 20 | 19 | void Foam::reconstruction::davof::formAreaNormal() | 576 | 0.203979 | 0 |
| 22 | 18 | davof::reconstruct::C normal model | 576 | 3.97572 | 3.975 |
| 23 | 22 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 576 | 3.975 | 3.95489 |
| 24 | 23 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 576 | 3.95489 | 3.95403 |
| 25 | 24 | void Foam::davofNormalModels::ringLinear::fit(Foam::vectorField&, Foam::label) | 576 | 3.95403 | 0.324978 |
| 26 | 25 | ringLinear::fit::exchange | 576 | 0.324978 | 0 |
| 28 | 18 | davof::reconstruct::E boundaries and report | 576 | 2.81873 | 0 |
| 29 | 17 | void Foam::isoAdvection::timeIntegratedFlux() | 576 | 3.5447 | 0 |
| 30 | 17 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 1.59466 | 0.00311431 |
| 33 | 16 | void Foam::isoAdvectorScheme::predictFaceFractions() | 576 | 1.07985 | 0 |
| 35 | 0 | functionObjects.execute() | 575 | 1.04686 | 1.03877 |
| 37 | 35 | functionObject::areaFractionError:write | 575 | 0.766461 | 0.766092 |
| 39 | 35 | functionObject::volumeFractionError:write | 575 | 0.271083 | 0.270971 |
| 41 | 37 | virtual bool Foam::functionObjects::areaFractionError::write() | 3 | 0.766092 | 0.750864 |
| 42 | 41 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.744434 | 0.554967 |
| 43 | 42 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.554967 | 0 |
| 45 | 39 | virtual bool Foam::functionObjects::volumeFractionError::write() | 3 | 0.270971 | 0.253794 |
| 46 | 45 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.253794 | 0.0716472 |
| 47 | 46 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.0716472 | 0 |

### M3_S3_poly_N64 PLIC (repeat 3, t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 51.9082 | 48.7001 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 576 | 36.6351 | 9.42635 |

### M3_S3_poly_N64 G3x (repeat 3, t = 2.9999999998), totalTime >= 0.05 s

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 38.9785 | 36.0509 |
| 16 | 0 | time.run() G3x_r3processor0 | 576 | 35.2764 | 28.9737 |
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.117162 | 0.11087 |
| 5 | 1 | davof::reconstruct::C normal model | 1 | 0.10147 | 0.101466 |
| 6 | 5 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.101466 | 0.10145 |
| 7 | 6 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.10145 | 0.101445 |
| 8 | 7 | void Foam::davofNormalModels::ringLinear::fit(Foam::vectorField&, Foam::label) | 1 | 0.101445 | 8.2655e-05 |
| 17 | 16 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 26.8726 | 23.6088 |
| 18 | 17 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 576 | 11.7368 | 11.7274 |
| 19 | 18 | davof::reconstruct::A areaNormal and cells | 576 | 0.600032 | 0.43715 |
| 20 | 19 | void Foam::reconstruction::davof::formAreaNormal() | 576 | 0.43715 | 0 |
| 21 | 18 | davof::reconstruct::B explicit planes | 576 | 0.913727 | 0 |
| 22 | 18 | davof::reconstruct::C normal model | 576 | 5.17959 | 5.17886 |
| 23 | 22 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 576 | 5.17886 | 5.1516 |
| 24 | 23 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 576 | 5.1516 | 5.12958 |
| 25 | 24 | void Foam::davofNormalModels::ringLinear::fit(Foam::vectorField&, Foam::label) | 576 | 5.12958 | 0.372831 |
| 26 | 25 | ringLinear::fit::exchange | 576 | 0.372831 | 0 |
| 27 | 18 | davof::reconstruct::D positioning | 576 | 2.12977 | 0 |
| 28 | 18 | davof::reconstruct::E boundaries and report | 576 | 2.90424 | 0 |
| 29 | 17 | void Foam::isoAdvection::timeIntegratedFlux() | 576 | 10.4922 | 0 |
| 30 | 17 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 1.3771 | 0.0350432 |
| 33 | 16 | void Foam::isoAdvectorScheme::predictFaceFractions() | 576 | 2.08859 | 0 |
| 35 | 0 | functionObjects.execute() | 575 | 0.6174 | 0.606512 |
| 37 | 35 | functionObject::areaFractionError:write | 575 | 0.496612 | 0.496201 |
| 39 | 35 | functionObject::volumeFractionError:write | 575 | 0.108381 | 0.10832 |
| 41 | 37 | virtual bool Foam::functionObjects::areaFractionError::write() | 3 | 0.496201 | 0.473683 |
| 42 | 41 | void Foam::davofInit::quadraticFaces(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.464609 | 0.248359 |
| 43 | 42 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.248359 | 0 |
| 45 | 39 | virtual bool Foam::functionObjects::volumeFractionError::write() | 3 | 0.10832 | 0 |

### D_N64 PLIC (repeat 2, t = 3)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 39.1411 | 37.4091 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 960 | 32.2685 | 13.3287 |

### D_N64 G3x (repeat 2, t = 3), totalTime >= 0.05 s

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 38.0719 | 37.5968 |
| 16 | 0 | time.run() G3x_r2processor0 | 960 | 36.9795 | 17.3142 |
| 17 | 16 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 16.2273 | 14.5145 |
| 18 | 17 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 960 | 9.96133 | 9.94582 |
| 19 | 18 | davof::reconstruct::A areaNormal and cells | 960 | 0.428151 | 0.253673 |
| 20 | 19 | void Foam::reconstruction::davof::formAreaNormal() | 960 | 0.253673 | 0 |
| 21 | 18 | davof::reconstruct::B explicit planes | 960 | 0.720261 | 0 |
| 22 | 18 | davof::reconstruct::C normal model | 960 | 5.17487 | 5.17377 |
| 23 | 22 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 960 | 5.17377 | 5.10822 |
| 24 | 23 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 960 | 5.10822 | 5.08172 |
| 25 | 24 | void Foam::davofNormalModels::ringLinear::fit(Foam::vectorField&, Foam::label) | 960 | 5.08172 | 0.85511 |
| 26 | 25 | ringLinear::fit::exchange | 960 | 0.85511 | 0 |
| 27 | 18 | davof::reconstruct::D positioning | 960 | 2.31234 | 0 |
| 28 | 18 | davof::reconstruct::E boundaries and report | 960 | 1.31019 | 0 |
| 29 | 17 | void Foam::isoAdvection::timeIntegratedFlux() | 960 | 3.61297 | 0 |
| 30 | 17 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 0.936239 | 0.0605324 |
| 31 | 30 | void Foam::isoAdvection::boundFlux(const Foam::bitSet&, Foam::surfaceScalarField&, Foam::DynamicList<int>&, const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>; Foam::surfaceScalarField = Foam::GeometricField<double, Foam::fvsPatchField, Foam::surfaceMesh>] | 2880 | 0.0605324 | 0 |
| 33 | 16 | void Foam::isoAdvectorScheme::predictFaceFractions() | 960 | 1.07274 | 0 |
| 35 | 0 | functionObjects.execute() | 959 | 0.567356 | 0.554598 |
| 37 | 35 | functionObject::areaFractionError:write | 959 | 0.29184 | 0.2908 |
| 39 | 35 | functionObject::volumeFractionError:write | 959 | 0.259492 | 0.259341 |
| 41 | 37 | virtual bool Foam::functionObjects::areaFractionError::write() | 3 | 0.2908 | 0.283183 |
| 42 | 41 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.280472 | 0.0669309 |
| 43 | 42 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.0669309 | 0 |
| 45 | 39 | virtual bool Foam::functionObjects::volumeFractionError::write() | 3 | 0.259341 | 0.251148 |
| 46 | 45 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.251148 | 0.0342626 |

## G3x: per-step entries (calls = steps; totalTime s, median repeat; the one-call initial reconstruct entry excluded)

| entry | S3_N64_co0.5 | M3_S3_poly_N64 | D_N64 |
|---|---|---|---|
| davof::reconstruct | 7.03477 | 11.7368 | 9.96133 |
| A areaNormal and cells | 0.234641 | 0.600032 | 0.428151 |
| B explicit planes | 0.0004296 | 0.913727 | 0.720261 |
| C normal model | 3.97572 | 5.17959 | 5.17487 |
| D positioning | 2.053e-05 | 2.12977 | 2.31234 |
| E boundaries and report | 2.81873 | 2.90424 | 1.31019 |
| ringLinear::fit | 3.95403 | 5.12958 | 5.08172 |
| predictFaceFractions | 1.07985 | 2.08859 | 1.07274 |
| isoAdvection::advect | 13.872 | 26.8726 | 16.2273 |
