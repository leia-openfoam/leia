# Protocol timing tables: PLIC and G3, three repeats, OpenFOAM profiling on (roundT)

Jobs and nodes: S3_N64_co0.5 57808289 mpsd0003; S1_N64 57808293 mpsd0003; D_N64 57808296 mpsd0003; M2_S3_pert_N64 57808297 mpsd0003; M2_D_pert_N64 57808298 mpsd0005; M3_S3_poly_N64 57808299 mpsd0005; M1_2D_N128 57808300 mpsd0003.
md5 (first 8 characters): libleiaDavof.so 0bc15af9, davofAdvectorFoam ff0180aa. Date: 2026-12-01. Branch davof-iso-locate. Run directories: /work/scratch/tm83tomy/davof/agents/iterlin/roundT/<case>/<row>_r<k>; setups copied from kgrad/<case>/<row>; profiling active true; run order PLIC r1, G3 r1, PLIC r2, G3 r2, PLIC r3, G3 r3 in one job per case.

## Table 1: ExecutionTime (s) of the repeats

| case | row | r1 | r2 | r3 | median | min | (max-min)/median | E_shape r1 | E_shape r2 | E_shape r3 | E_shape identical |
|---|---|---|---|---|---|---|---|---|---|---|---|
| S3_N64_co0.5 | PLIC | 38.93 | 39.37 | 36.23 | 38.93 | 36.23 | 0.08066 | 0.001311666585045285 | 0.001311666585045285 | 0.001311666585045285 | yes |
| S3_N64_co0.5 | G3 | 24.93 | 22.27 | 23.41 | 23.41 | 22.27 | 0.1136 | 0.001184578014634597 | 0.001184578014634597 | 0.001184578014634597 | yes |
| S1_N64 | PLIC | 12.53 | 17.25 | 12.8 | 12.8 | 12.53 | 0.3688 | 8.383513406809178e-05 | 8.383513406809178e-05 | 8.383513406809178e-05 | yes |
| S1_N64 | G3 | 10.45 | 8.5 | 8.53 | 8.53 | 8.5 | 0.2286 | 8.161380446242108e-05 | 8.161380446242108e-05 | 8.161380446242108e-05 | yes |
| D_N64 | PLIC | 56.04 | 55.37 | 52.77 | 55.37 | 52.77 | 0.05906 | 0.00297859036249461 | 0.00297859036249461 | 0.00297859036249461 | yes |
| D_N64 | G3 | 39.62 | 38.41 | 35.11 | 38.41 | 35.11 | 0.1174 | 0.0029562710463928873 | 0.0029562710463928873 | 0.0029562710463928873 | yes |
| M2_S3_pert_N64 | PLIC | 64.76 | 61.01 | 53.7 | 61.01 | 53.7 | 0.1813 | 0.0013169932508780358 | 0.0013169932508780358 | 0.0013169932508780358 | yes |
| M2_S3_pert_N64 | G3 | 39.26 | 32.43 | 26.9 | 32.43 | 26.9 | 0.3811 | 0.0011902801077746002 | 0.0011902801077746002 | 0.0011902801077746002 | yes |
| M2_D_pert_N64 | PLIC | 95.46 | 95.41 | 94.38 | 95.41 | 94.38 | 0.01132 | 0.0031588956374933243 | 0.0031588956374933243 | 0.0031588956374933243 | yes |
| M2_D_pert_N64 | G3 | 54.54 | 57.72 | 54.02 | 54.54 | 54.02 | 0.06784 | 0.0028657142456714945 | 0.0028657142456714945 | 0.0028657142456714945 | yes |
| M3_S3_poly_N64 | PLIC | 75.22 | 76.75 | 71.52 | 75.22 | 71.52 | 0.06953 | 0.0013296772700197006 | 0.0013296772700197006 | 0.0013296772700197006 | yes |
| M3_S3_poly_N64 | G3 | 60.31 | 62.2 | 59.44 | 60.31 | 59.44 | 0.04576 | 0.0014005840437075253 | 0.0014005840437075253 | 0.0014005840437075253 | yes |
| M1_2D_N128 | PLIC | 12.62 | 13.74 | 12.32 | 12.62 | 12.32 | 0.1125 | 2.2438103726846768e-05 | 2.2438103726846768e-05 | 2.2438103726846768e-05 | yes |
| M1_2D_N128 | G3 | 7.27 | 7.21 | 8.54 | 7.27 | 7.21 | 0.1829 | 2.6756458146446405e-05 | 2.6756458146446405e-05 | 2.6756458146446405e-05 | yes |

## Table 1b: ratios G3/PLIC

| case | median G3/PLIC | min G3/PLIC |
|---|---|---|
| S3_N64_co0.5 | 0.60134 | 0.61468 |
| S1_N64 | 0.66641 | 0.67837 |
| D_N64 | 0.6937 | 0.66534 |
| M2_S3_pert_N64 | 0.53155 | 0.50093 |
| M2_D_pert_N64 | 0.57164 | 0.57237 |
| M3_S3_poly_N64 | 0.80178 | 0.8311 |
| M1_2D_N128 | 0.57607 | 0.58523 |

## Table 2: profiling entries (repeat with the median ExecutionTime; file of processor0 at the last time that has one)

### S3_N64_co0.5 PLIC (repeat 1; profiling at t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 39.489495 | 38.475824 |
| 7 | 0 | time.run() PLIC_r1processor0 | 576 | 37.879311 | 34.232896 |
| 1 | 0 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.044361083 | 0.024940416 |
| 2 | 1 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.024940416 | 0 |
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 34.221023 | 32.12358 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 576 | 27.093849 | 7.7169129 |
| 10 | 9 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 576 | 2.010468 | 0.54991257 |
| 11 | 10 | void Foam::reconstruction::plicRDF::interpolateNormal() | 576 | 0.54991257 | 0 |
| 12 | 9 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1611 | 1.6840208 | 0 |
| 13 | 9 | void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 1611 | 4.022424 | 0 |
| 14 | 8 | void Foam::isoAdvection::timeIntegratedFlux() | 576 | 3.470926 | 0 |
| 15 | 8 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 1.5563665 | 0.002751326 |
| 16 | 15 | void Foam::isoAdvection::boundFlux(const Foam::bitSet&, Foam::surfaceScalarField&, Foam::DynamicList<int>&, const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>; Foam::surfaceScalarField = Foam::GeometricField<double, Foam::fvsPatchField, Foam::surfaceMesh>] | 1728 | 0.002751326 | 0 |
| 25 | 24 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.27107559 | 0.096650264 |
| 26 | 25 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.096650264 | 0 |
| 28 | 27 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.23437904 | 0.061912142 |
| 29 | 28 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.061912142 | 0 |

Loop total (time.run()): 37.879311 s, calls 576.

### S3_N64_co0.5 G3 (repeat 3; profiling at t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 23.764453 | 22.771059 |
| 10 | 0 | time.run() G3_r3processor0 | 576 | 21.68143 | 17.043447 |
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.044726359 | 0.037911988 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000358571 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.037553417 | 0.037478657 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.037478657 | 0.032091186 |
| 5 | 4 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 1 | 0.032091186 | 0 |
| 11 | 10 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 17.017757 | 15.004077 |
| 12 | 11 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 576 | 10.296123 | 7.7264455 |
| 13 | 12 | void Foam::reconstruction::davof::formAreaNormal() | 576 | 0.25298363 | 0 |
| 14 | 12 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 576 | 7.4734619 | 7.4088114 |
| 15 | 14 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 576 | 7.4088114 | 1.996972 |
| 16 | 15 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 576 | 1.996972 | 0 |
| 17 | 11 | void Foam::isoAdvection::timeIntegratedFlux() | 576 | 3.1988604 | 0 |
| 18 | 11 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 1.5070207 | 0.002944632 |
| 19 | 18 | void Foam::isoAdvection::boundFlux(const Foam::bitSet&, Foam::surfaceScalarField&, Foam::DynamicList<int>&, const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>; Foam::surfaceScalarField = Foam::GeometricField<double, Foam::fvsPatchField, Foam::surfaceMesh>] | 1728 | 0.002944632 | 0 |
| 21 | 10 | bool Foam::reconstruction::davof::correctFaceFractions() | 576 | 0.000290324 | 0 |
| 29 | 28 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.73357573 | 0.56019252 |
| 30 | 29 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.56019252 | 0 |
| 31 | 28 | static void Foam::davofInit::areaNormal(const Foam::fvMesh&, const surfaceScalarField&, Foam::vectorField&, Foam::scalarField&) | 6 | 0.008269974 | 0 |
| 33 | 32 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.23901532 | 0.068505834 |
| 34 | 33 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.068505834 | 0 |

Loop total (time.run()): 21.68143 s, calls 576.

### S1_N64 PLIC (repeat 3; profiling at t = 0.9999999999)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 12.810054 | 11.71918 |
| 7 | 0 | time.run() PLIC_r3processor0 | 192 | 11.067424 | 9.3803223 |
| 1 | 0 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.045697863 | 0.025938801 |
| 2 | 1 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.025938801 | 0 |
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 192 | 9.3700857 | 8.6083843 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 192 | 6.9207254 | 1.6853974 |
| 10 | 9 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 192 | 0.61990797 | 0.17819905 |
| 11 | 10 | void Foam::reconstruction::plicRDF::interpolateNormal() | 192 | 0.17819905 | 0 |
| 12 | 9 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 397 | 0.11356617 | 0 |
| 13 | 9 | void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 397 | 0.95192331 | 0 |
| 14 | 8 | void Foam::isoAdvection::timeIntegratedFlux() | 192 | 1.237171 | 0 |
| 15 | 8 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 192 | 0.44964523 | 0.000906072 |
| 16 | 15 | void Foam::isoAdvection::boundFlux(const Foam::bitSet&, Foam::surfaceScalarField&, Foam::DynamicList<int>&, const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>; Foam::surfaceScalarField = Foam::GeometricField<double, Foam::fvsPatchField, Foam::surfaceMesh>] | 576 | 0.000906072 | 0 |
| 25 | 24 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.30000405 | 0.11424801 |
| 26 | 25 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.11424801 | 0 |
| 28 | 27 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.2457902 | 0.065095828 |
| 29 | 28 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.065095828 | 0 |

Loop total (time.run()): 11.067424 s, calls 192.

### S1_N64 G3 (repeat 3; profiling at t = 0.9999999999)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 8.5281195 | 7.563481 |
| 10 | 0 | time.run() G3_r3processor0 | 192 | 6.5897089 | 4.8576441 |
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.042502272 | 0.036140687 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000335326 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.035805361 | 0.035736214 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.035736214 | 0.030602304 |
| 5 | 4 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 1 | 0.030602304 | 0 |
| 11 | 10 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 192 | 4.8445636 | 4.1988669 |
| 12 | 11 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 192 | 2.8587922 | 2.1388294 |
| 13 | 12 | void Foam::reconstruction::davof::formAreaNormal() | 192 | 0.086233316 | 0 |
| 14 | 12 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 192 | 2.0525961 | 2.0360075 |
| 15 | 14 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 192 | 2.0360075 | 0.56585434 |
| 16 | 15 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 192 | 0.56585434 | 0 |
| 17 | 11 | void Foam::isoAdvection::timeIntegratedFlux() | 192 | 0.99986369 | 0 |
| 18 | 11 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 192 | 0.33963602 | 0.000849676 |
| 19 | 18 | void Foam::isoAdvection::boundFlux(const Foam::bitSet&, Foam::surfaceScalarField&, Foam::DynamicList<int>&, const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>; Foam::surfaceScalarField = Foam::GeometricField<double, Foam::fvsPatchField, Foam::surfaceMesh>] | 576 | 0.000849676 | 0 |
| 21 | 10 | bool Foam::reconstruction::davof::correctFaceFractions() | 192 | 6.6077e-05 | 0 |
| 29 | 28 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.66011151 | 0.49683895 |
| 30 | 29 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.49683895 | 0 |
| 31 | 28 | static void Foam::davofInit::areaNormal(const Foam::fvMesh&, const surfaceScalarField&, Foam::vectorField&, Foam::scalarField&) | 6 | 0.004928042 | 0 |
| 33 | 32 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.20885241 | 0.056866632 |
| 34 | 33 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.056866632 | 0 |

Loop total (time.run()): 6.5897089 s, calls 192.

### D_N64 PLIC (repeat 2; profiling at t = 3)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 55.892652 | 55.413423 |
| 7 | 0 | time.run() PLIC_r2processor0 | 960 | 54.50488 | 36.872735 |
| 1 | 0 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.047259714 | 0.037088392 |
| 2 | 1 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.037088392 | 0 |
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 36.852499 | 35.148303 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 960 | 30.594279 | 12.787687 |
| 10 | 9 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 960 | 5.8422264 | 3.1587362 |
| 11 | 10 | void Foam::reconstruction::plicRDF::interpolateNormal() | 960 | 3.1587362 | 0 |
| 12 | 9 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 2051 | 3.542315 | 0 |
| 13 | 9 | void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 2051 | 3.4031453 | 0 |
| 14 | 8 | void Foam::isoAdvection::timeIntegratedFlux() | 960 | 3.2141302 | 0 |
| 15 | 8 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 1.3362161 | 0.20648742 |
| 16 | 15 | void Foam::isoAdvection::boundFlux(const Foam::bitSet&, Foam::surfaceScalarField&, Foam::DynamicList<int>&, const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>; Foam::surfaceScalarField = Foam::GeometricField<double, Foam::fvsPatchField, Foam::surfaceMesh>] | 2872 | 0.20648742 | 0 |
| 25 | 24 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.38890116 | 0.075446745 |
| 26 | 25 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.075446745 | 0 |
| 28 | 27 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.36121853 | 0.056617673 |
| 29 | 28 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.056617673 | 0 |

Loop total (time.run()): 54.50488 s, calls 960.

### D_N64 G3 (repeat 2; profiling at t = 3)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 38.879881 | 38.366724 |
| 10 | 0 | time.run() G3_r2processor0 | 960 | 37.663638 | 19.566858 |
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.042386074 | 0.036831942 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000160606 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.036671336 | 0.036572992 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.036572992 | 0.028781963 |
| 5 | 4 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 1 | 0.028781963 | 0 |
| 11 | 10 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 19.538806 | 18.004918 |
| 12 | 11 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 960 | 13.884974 | 9.9362475 |
| 13 | 12 | void Foam::reconstruction::davof::formAreaNormal() | 960 | 0.22734636 | 0 |
| 14 | 12 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 960 | 9.7089011 | 9.637926 |
| 15 | 14 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 960 | 9.637926 | 2.2595726 |
| 16 | 15 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 960 | 2.2595726 | 0 |
| 17 | 11 | void Foam::isoAdvection::timeIntegratedFlux() | 960 | 3.2729448 | 0 |
| 18 | 11 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 0.84345003 | 0.043771171 |
| 19 | 18 | void Foam::isoAdvection::boundFlux(const Foam::bitSet&, Foam::surfaceScalarField&, Foam::DynamicList<int>&, const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>; Foam::surfaceScalarField = Foam::GeometricField<double, Foam::fvsPatchField, Foam::surfaceMesh>] | 2875 | 0.043771171 | 0 |
| 21 | 10 | bool Foam::reconstruction::davof::correctFaceFractions() | 960 | 0.000484785 | 0 |
| 29 | 28 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.35089142 | 0.13500889 |
| 30 | 29 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.13500889 | 0 |
| 31 | 28 | static void Foam::davofInit::areaNormal(const Foam::fvMesh&, const surfaceScalarField&, Foam::vectorField&, Foam::scalarField&) | 6 | 0.001457439 | 0 |
| 33 | 32 | void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.25179943 | 0.035093248 |
| 34 | 33 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.035093248 | 0 |

Loop total (time.run()): 37.663638 s, calls 960.

### M2_S3_pert_N64 PLIC (repeat 2; profiling at t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 61.276241 | 60.220917 |
| 7 | 0 | time.run() PLIC_r2processor0 | 576 | 59.926642 | 56.216605 |
| 1 | 0 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.045372171 | 0.025250716 |
| 2 | 1 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.025250716 | 0 |
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 56.197166 | 54.037057 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 576 | 48.2245 | 11.511772 |
| 10 | 9 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 576 | 1.921105 | 0.51494314 |
| 11 | 10 | void Foam::reconstruction::plicRDF::interpolateNormal() | 576 | 0.51494314 | 0 |
| 12 | 9 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 2766 | 2.58313 | 0 |
| 13 | 9 | void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 2766 | 7.0075371 | 0 |
| 14 | 8 | void Foam::isoAdvection::timeIntegratedFlux() | 576 | 3.8539071 | 0 |
| 15 | 8 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 1.9570202 | 0.002321978 |
| 16 | 15 | void Foam::isoAdvection::boundFlux(const Foam::bitSet&, Foam::surfaceScalarField&, Foam::DynamicList<int>&, const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>; Foam::surfaceScalarField = Foam::GeometricField<double, Foam::fvsPatchField, Foam::surfaceMesh>] | 1728 | 0.002321978 | 0 |
| 25 | 24 | void Foam::davofInit::quadraticFaces(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.18972792 | 0.12103603 |
| 26 | 25 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.12103603 | 0 |

Loop total (time.run()): 59.926642 s, calls 576.

### M2_S3_pert_N64 G3 (repeat 2; profiling at t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 32.652367 | 31.6663 |
| 10 | 0 | time.run() G3_r2processor0 | 576 | 30.968898 | 26.369156 |
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.048108686 | 0.038783955 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000393913 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.038390042 | 0.038306844 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.038306844 | 0.030458656 |
| 5 | 4 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 1 | 0.030458656 | 0 |
| 11 | 10 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 26.345626 | 24.259549 |
| 12 | 11 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 576 | 18.900855 | 12.047788 |
| 13 | 12 | void Foam::reconstruction::davof::formAreaNormal() | 576 | 0.25857899 | 0 |
| 14 | 12 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 576 | 11.789209 | 11.725432 |
| 15 | 14 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 576 | 11.725432 | 2.0095154 |
| 16 | 15 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 576 | 2.0095154 | 0 |
| 17 | 11 | void Foam::isoAdvection::timeIntegratedFlux() | 576 | 3.6475378 | 0 |
| 18 | 11 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 1.7093052 | 0.002224017 |
| 19 | 18 | void Foam::isoAdvection::boundFlux(const Foam::bitSet&, Foam::surfaceScalarField&, Foam::DynamicList<int>&, const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>; Foam::surfaceScalarField = Foam::GeometricField<double, Foam::fvsPatchField, Foam::surfaceMesh>] | 1728 | 0.002224017 | 0 |
| 21 | 10 | bool Foam::reconstruction::davof::correctFaceFractions() | 576 | 0.000227989 | 0 |
| 29 | 28 | void Foam::davofInit::quadraticFaces(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.577158 | 0.51102801 |
| 30 | 29 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.51102801 | 0 |
| 31 | 28 | static void Foam::davofInit::areaNormal(const Foam::fvMesh&, const surfaceScalarField&, Foam::vectorField&, Foam::scalarField&) | 6 | 0.006427204 | 0 |

Loop total (time.run()): 30.968898 s, calls 576.

### M2_D_pert_N64 PLIC (repeat 2; profiling at t = 3)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 96.181765 | 95.658602 |
| 7 | 0 | time.run() PLIC_r2processor0 | 960 | 95.440298 | 73.378474 |
| 1 | 0 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.047734564 | 0.036563951 |
| 2 | 1 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.036563951 | 0 |
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 73.355397 | 71.543345 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 960 | 65.680238 | 21.860618 |
| 10 | 9 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 960 | 5.7883171 | 3.050563 |
| 11 | 10 | void Foam::reconstruction::plicRDF::interpolateNormal() | 960 | 3.050563 | 0 |
| 12 | 9 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 4522 | 8.0544498 | 0 |
| 13 | 9 | void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 4522 | 8.017851 | 0 |
| 14 | 8 | void Foam::isoAdvection::timeIntegratedFlux() | 960 | 4.3529582 | 0 |
| 15 | 8 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 1.5062178 | 0.19753247 |
| 16 | 15 | void Foam::isoAdvection::boundFlux(const Foam::bitSet&, Foam::surfaceScalarField&, Foam::DynamicList<int>&, const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>; Foam::surfaceScalarField = Foam::GeometricField<double, Foam::fvsPatchField, Foam::surfaceMesh>] | 2880 | 0.19753247 | 0 |
| 25 | 24 | void Foam::davofInit::quadraticFaces(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.12590372 | 0.081534691 |
| 26 | 25 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.081534691 | 0 |

Loop total (time.run()): 95.440298 s, calls 960.

### M2_D_pert_N64 G3 (repeat 1; profiling at t = 3)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 56.444854 | 55.873414 |
| 10 | 0 | time.run() G3_r1processor0 | 960 | 55.483521 | 32.480682 |
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.052600598 | 0.041823537 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.000154384 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.041669153 | 0.041653027 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.041653027 | 0.029234712 |
| 5 | 4 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 1 | 0.029234712 | 0 |
| 11 | 10 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 32.467117 | 30.663726 |
| 12 | 11 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 960 | 25.322627 | 16.044405 |
| 13 | 12 | void Foam::reconstruction::davof::formAreaNormal() | 960 | 0.22099526 | 0 |
| 14 | 12 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 960 | 15.82341 | 15.690645 |
| 15 | 14 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 960 | 15.690645 | 2.6500126 |
| 16 | 15 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 960 | 2.6500126 | 0 |
| 17 | 11 | void Foam::isoAdvection::timeIntegratedFlux() | 960 | 3.8666441 | 0 |
| 18 | 11 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 960 | 1.4709464 | 0.11547542 |
| 19 | 18 | void Foam::isoAdvection::boundFlux(const Foam::bitSet&, Foam::surfaceScalarField&, Foam::DynamicList<int>&, const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>; Foam::surfaceScalarField = Foam::GeometricField<double, Foam::fvsPatchField, Foam::surfaceMesh>] | 2880 | 0.11547542 | 0 |
| 21 | 10 | bool Foam::reconstruction::davof::correctFaceFractions() | 960 | 0.000322542 | 0 |
| 29 | 28 | void Foam::davofInit::quadraticFaces(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.12702235 | 0.086878666 |
| 30 | 29 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.086878666 | 0 |
| 31 | 28 | static void Foam::davofInit::areaNormal(const Foam::fvMesh&, const surfaceScalarField&, Foam::vectorField&, Foam::scalarField&) | 6 | 0.002124704 | 0 |

Loop total (time.run()): 55.483521 s, calls 960.

### M3_S3_poly_N64 PLIC (repeat 1; profiling at t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 75.970827 | 72.346199 |
| 7 | 0 | time.run() PLIC_r1processor0 | 576 | 71.510637 | 63.209591 |
| 1 | 0 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.19162215 | 0.075018957 |
| 2 | 1 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.075018957 | 0 |
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 63.18928 | 57.735971 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 576 | 40.843569 | 12.053831 |
| 10 | 9 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 576 | 9.1293646 | 1.3065641 |
| 11 | 10 | void Foam::reconstruction::plicRDF::interpolateNormal() | 576 | 1.3065641 | 0 |
| 12 | 9 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1212 | 1.4495259 | 0 |
| 13 | 9 | void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 1212 | 1.4749409 | 0 |
| 14 | 8 | void Foam::isoAdvection::timeIntegratedFlux() | 576 | 14.978414 | 0 |
| 15 | 8 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 1.9100259 | 0.056467979 |
| 16 | 15 | void Foam::isoAdvection::boundFlux(const Foam::bitSet&, Foam::surfaceScalarField&, Foam::DynamicList<int>&, const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>; Foam::surfaceScalarField = Foam::GeometricField<double, Foam::fvsPatchField, Foam::surfaceMesh>] | 709 | 0.056467979 | 0 |
| 25 | 24 | void Foam::davofInit::quadraticFaces(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.47284114 | 0.24629548 |
| 26 | 25 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.24629548 | 0 |

Loop total (time.run()): 71.510637 s, calls 576.

### M3_S3_poly_N64 G3 (repeat 1; profiling at t = 2.9999999998)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 61.132983 | 57.658459 |
| 10 | 0 | time.run() G3_r1processor0 | 576 | 56.780208 | 45.001287 |
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.13294755 | 0.1081114 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.001599201 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.1065122 | 0.1064972 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.1064972 | 0.094100616 |
| 5 | 4 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 1 | 0.094100616 | 0 |
| 11 | 10 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 44.985937 | 39.574301 |
| 12 | 11 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 576 | 23.094674 | 16.262641 |
| 13 | 12 | void Foam::reconstruction::davof::formAreaNormal() | 576 | 0.68172615 | 0 |
| 14 | 12 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 576 | 15.580915 | 15.540264 |
| 15 | 14 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 576 | 15.540264 | 4.9740331 |
| 16 | 15 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 576 | 4.9740331 | 0 |
| 17 | 11 | void Foam::isoAdvection::timeIntegratedFlux() | 576 | 14.635849 | 0 |
| 18 | 11 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 1.8399389 | 0.054824475 |
| 19 | 18 | void Foam::isoAdvection::boundFlux(const Foam::bitSet&, Foam::surfaceScalarField&, Foam::DynamicList<int>&, const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>; Foam::surfaceScalarField = Foam::GeometricField<double, Foam::fvsPatchField, Foam::surfaceMesh>] | 660 | 0.054824475 | 0 |
| 21 | 10 | bool Foam::reconstruction::davof::correctFaceFractions() | 576 | 0.000609332 | 0 |
| 29 | 28 | void Foam::davofInit::quadraticFaces(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.53854316 | 0.30306373 |
| 30 | 29 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.30306373 | 0 |
| 31 | 28 | static void Foam::davofInit::areaNormal(const Foam::fvMesh&, const surfaceScalarField&, Foam::vectorField&, Foam::scalarField&) | 6 | 0.010398438 | 0 |

Loop total (time.run()): 56.780208 s, calls 576.

### M1_2D_N128 PLIC (repeat 1; profiling at t = 7.9987980761043)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 12.908639 | 12.859406 |
| 7 | 0 | time.run() PLIC_r1processor0 | 2662 | 12.801823 | 11.984579 |
| 1 | 0 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.002490352 | 0.001111933 |
| 2 | 1 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.001111933 | 0 |
| 8 | 7 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 2662 | 11.971219 | 11.580873 |
| 9 | 8 | virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 2662 | 9.7127042 | 2.2618062 |
| 10 | 9 | void Foam::reconstruction::plicRDF::setInitNormals(bool) | 2662 | 0.92206297 | 0.36394039 |
| 11 | 10 | void Foam::reconstruction::plicRDF::interpolateNormal() | 2662 | 0.36394039 | 0 |
| 12 | 9 | void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 7619 | 0.72878663 | 0 |
| 13 | 9 | void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 7619 | 0.61095657 | 0 |
| 14 | 8 | void Foam::isoAdvection::timeIntegratedFlux() | 2662 | 1.1976075 | 0 |
| 15 | 8 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 2662 | 0.66548388 | 0.13719704 |
| 16 | 15 | void Foam::isoAdvection::boundFlux(const Foam::bitSet&, Foam::surfaceScalarField&, Foam::DynamicList<int>&, const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>; Foam::surfaceScalarField = Foam::GeometricField<double, Foam::fvsPatchField, Foam::surfaceMesh>] | 7900 | 0.13719704 | 0 |
| 25 | 24 | void Foam::davofInit::exactCylinder(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.011524056 | 0.005315608 |
| 26 | 25 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.005315608 | 0 |
| 28 | 27 | void Foam::davofInit::exactCylinder(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.010349744 | 0.005612306 |
| 29 | 28 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.005612306 | 0 |

Loop total (time.run()): 12.801823 s, calls 2662.

### M1_2D_N128 G3 (repeat 1; profiling at t = 7.9987980761043)

| id | parent | description | calls | totalTime s | childTime s |
|---|---|---|---|---|---|
| 0 | - | application::main | 1 | 7.6985655 | 7.6355363 |
| 10 | 0 | time.run() G3_r1processor0 | 2662 | 7.5597114 | 6.1609261 |
| 1 | 0 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.00377346 | 0.003166376 |
| 2 | 1 | void Foam::reconstruction::davof::formAreaNormal() | 1 | 1.9488e-05 | 0 |
| 3 | 1 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.003146888 | 0.003140096 |
| 4 | 3 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.003140096 | 0.002533619 |
| 5 | 4 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 1 | 0.002533619 | 0 |
| 11 | 10 | void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 2662 | 6.1429366 | 5.7506112 |
| 12 | 11 | virtual void Foam::reconstruction::davof::reconstruct(bool) | 2662 | 3.9710964 | 2.4472874 |
| 13 | 12 | void Foam::reconstruction::davof::formAreaNormal() | 2662 | 0.055990105 | 0 |
| 14 | 12 | void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 2662 | 2.3912973 | 2.3586787 |
| 15 | 14 | virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 2662 | 2.3586787 | 0.54223798 |
| 16 | 15 | static void Foam::davofNormalModel::ringAreaNormals(const Foam::reconstruction::davof&, Foam::volVectorField&, Foam::labelList&, Foam::vectorField&) | 2662 | 0.54223798 | 0 |
| 17 | 11 | void Foam::isoAdvection::timeIntegratedFlux() | 2662 | 1.1365665 | 0 |
| 18 | 11 | void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 2662 | 0.63766897 | 0.11895423 |
| 19 | 18 | void Foam::isoAdvection::boundFlux(const Foam::bitSet&, Foam::surfaceScalarField&, Foam::DynamicList<int>&, const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>; Foam::surfaceScalarField = Foam::GeometricField<double, Foam::fvsPatchField, Foam::surfaceMesh>] | 7910 | 0.11895423 | 0 |
| 21 | 10 | bool Foam::reconstruction::davof::correctFaceFractions() | 2662 | 0.001007699 | 0 |
| 29 | 28 | void Foam::davofInit::exactCylinder(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.034209357 | 0.029352164 |
| 30 | 29 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.029352164 | 0 |
| 31 | 28 | static void Foam::davofInit::areaNormal(const Foam::fvMesh&, const surfaceScalarField&, Foam::vectorField&, Foam::scalarField&) | 6 | 0.000382424 | 0 |
| 33 | 32 | void Foam::davofInit::exactCylinder(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.009559639 | 0.004885812 |
| 34 | 33 | void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.004885812 | 0 |

Loop total (time.run()): 7.5597114 s, calls 2662.

