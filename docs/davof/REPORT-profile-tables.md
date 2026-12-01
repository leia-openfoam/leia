# Profile tables: profiling sections, restricted face loop (branch davof-iso-locate)

Source commit 422eb2ef. Jobs: build 57814977 (pbuild), check 57859035 (pchk, node mpsd0001), advection profiles 57859243 (padv, mpsd0001), jet profiles 57859559 (pjet, mpsd0001). (An earlier pchk 57858744 failed after 9 s on a script syntax error; no results.)
md5 (first 8): libleiaDavof.so be4fd23a, davofAdvectorFoam ff0180aa, davofInterIsoFoam 22a0f1f4.

## Task 2: results unchanged (G6x, rerun against roundXa)

CASE S3_N64_co0.5 rc=0: ExecutionTime = 15.9 s  ClockTime = 17 s  timeStepTime = 0.16000000000000014 s
  S3_N64_co0.5/G6x
    E_shape 1.16911279498939868e-03  E_mass 1.17452922387961678e-13  E_bound 1.03517298300391642e-09
    area nFaces 8932 nInterfaceCells 2254
  chk/S3_N64_co0.5
    E_shape 1.16911279498939868e-03  E_mass 1.17452922387961678e-13  E_bound 1.03517298300391642e-09
    area nFaces 8932 nInterfaceCells 2254
  E_shape all digits equal: yes
  face-fraction lines old 576 new 576; differing lines (diff): 0
CASE D_N64 rc=0: ExecutionTime = 27.379999999999999 s  ClockTime = 28 s  timeStepTime = 0.16000000000000014 s
  D_N64/G6x
    E_shape 2.55296042738448062e-03  E_mass 2.67147415300428293e-16  E_bound 2.22044604925031308e-16
    area nFaces 14943 nInterfaceCells 3734
  chk/D_N64
    E_shape 2.55296042738448062e-03  E_mass 2.67147415300428293e-16  E_bound 2.22044604925031308e-16
    area nFaces 14943 nInterfaceCells 3734
  E_shape all digits equal: yes
  face-fraction lines old 960 new 960; differing lines (diff): 0
CASE M1_2D_N128 rc=0: ExecutionTime = 4.5 s  ClockTime = 5 s  timeStepTime = 0.019999999999999574 s
  M1_2D_N128/G6x
    E_shape 1.79324092706984477e-05  E_mass 0.00000000000000000e+00  E_bound 1.47239748828085650e-08
    area nFaces 1017 nInterfaceCells 356
  chk/M1_2D_N128
    E_shape 1.79324092706984477e-05  E_mass 0.00000000000000000e+00  E_bound 1.47239748828085650e-08
    area nFaces 1017 nInterfaceCells 356
  E_shape all digits equal: yes
  face-fraction lines old 2662 new 2662; differing lines (diff): 0
CHK-DONE

## Task 3: profiles (entries with totalTime >= 0.05 s)

### PLIC on S3_N64_co0.5

Run directory /roundP/adv/S3_N64_co0.5/PLIC, profiling of processor0 at time 2.9999999998; last line: ExecutionTime = 29.579999999999998 s  ClockTime = 31 s  timeStepTime = 0.16999999999999815 s

| description | calls | totalTime (s) | childTime (s) |
|---|---|---|---|
| application::main | 1 | 31.12 | 30.25 |
| time.run() PLICprocessor0 | 576 | 29.76 | 27.04 |
| void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 26.98 | 25.6 |
| virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 576 | 21.63 | 6.454 |
| void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 1611 | 3.242 | 0 |
| void Foam::isoAdvection::timeIntegratedFlux() | 576 | 2.461 | 0 |
| void Foam::reconstruction::plicRDF::setInitNormals(bool) | 576 | 1.739 | 0.5142 |
| void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 1.513 | 0.002006 |
| void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1611 | 1.474 | 0 |
| void Foam::reconstruction::plicRDF::interpolateNormal() | 576 | 0.5142 | 0 |
| functionObjects.execute() | 575 | 0.4265 | 0.4128 |
| functionObject::areaFractionError:write | 575 | 0.2145 | 0.2142 |
| virtual bool Foam::functionObjects::areaFractionError::write() | 3 | 0.2142 | 0.2087 |
| void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.2087 | 0.07157 |
| functionObject::volumeFractionError:write | 575 | 0.1971 | 0.197 |
| virtual bool Foam::functionObjects::volumeFractionError::write() | 3 | 0.197 | 0.1841 |
| void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.1841 | 0.04836 |
| void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.07157 | 0 |
| objectRegistry::writeObject | 4 | 0.0553 | 0 |

### G3x on S3_N64_co0.5

Run directory /roundP/adv/S3_N64_co0.5/G3x, profiling of processor0 at time 2.9999999998; last line: ExecutionTime = 15.06 s  ClockTime = 15 s  timeStepTime = 0.15000000000000036 s

| description | calls | totalTime (s) | childTime (s) |
|---|---|---|---|
| application::main | 1 | 15.06 | 14.19 |
| time.run() G3xprocessor0 | 576 | 13.34 | 10.91 |
| void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 10.16 | 8.886 |
| virtual void Foam::reconstruction::davof::reconstruct(bool) | 576 | 5.454 | 5.45 |
| davof::reconstruct::C normal model | 576 | 3.278 | 3.278 |
| void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 576 | 3.278 | 3.239 |
| virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 576 | 3.239 | 2.181 |
| void Foam::isoAdvection::timeIntegratedFlux() | 576 | 2.349 | 0 |
| void Foam::davofNormalModels::ringLinear::fit(Foam::vectorField&, Foam::label) | 576 | 2.181 | 0.2412 |
| davof::reconstruct::E boundaries and report | 576 | 1.961 | 0 |
| void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 1.081 | 0.002215 |
| functionObjects.execute() | 575 | 0.7932 | 0.7826 |
| void Foam::isoAdvectorScheme::predictFaceFractions() | 576 | 0.7231 | 0 |
| functionObject::areaFractionError:write | 575 | 0.5824 | 0.5822 |
| virtual bool Foam::functionObjects::areaFractionError::write() | 3 | 0.5822 | 0.5719 |
| void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.5672 | 0.4267 |
| void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.4267 | 0 |
| ringLinear::fit::exchange | 576 | 0.2412 | 0 |
| davof::reconstruct::A areaNormal and cells | 576 | 0.2108 | 0.1878 |
| functionObject::volumeFractionError:write | 575 | 0.1992 | 0.1992 |
| virtual bool Foam::functionObjects::volumeFractionError::write() | 3 | 0.1992 | 0.1886 |
| void Foam::davofInit::exactSphere(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.1886 | 0.05166 |
| void Foam::reconstruction::davof::formAreaNormal() | 576 | 0.1878 | 0 |
| void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.05166 | 0 |

### PLIC on M3_S3_poly_N64

Run directory /roundP/adv/M3_S3_poly_N64/PLIC, profiling of processor0 at time 2.9999999998; last line: ExecutionTime = 47.490000000000002 s  ClockTime = 48 s  timeStepTime = 0.31000000000000227 s

| description | calls | totalTime (s) | childTime (s) |
|---|---|---|---|
| application::main | 1 | 47.68 | 45.3 |
| time.run() PLICprocessor0 | 576 | 44.72 | 39.47 |
| void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 39.43 | 36.9 |
| virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 576 | 27.09 | 7.108 |
| void Foam::isoAdvection::timeIntegratedFlux() | 576 | 8.72 | 0 |
| void Foam::reconstruction::plicRDF::setInitNormals(bool) | 576 | 5.176 | 0.83 |
| void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 1.088 | 0.02708 |
| void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 1212 | 1.035 | 0 |
| void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1212 | 0.8965 | 0 |
| void Foam::reconstruction::plicRDF::interpolateNormal() | 576 | 0.83 | 0 |
| functionObjects.execute() | 575 | 0.4293 | 0.4176 |
| functionObject::areaFractionError:write | 575 | 0.3476 | 0.3474 |
| virtual bool Foam::functionObjects::areaFractionError::write() | 3 | 0.3474 | 0.3415 |
| void Foam::davofInit::quadraticFaces(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.3415 | 0.1761 |
| void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.1761 | 0 |
| void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.1167 | 0.05273 |
| functionObject::volumeFractionError:write | 575 | 0.06879 | 0.0687 |
| virtual bool Foam::functionObjects::volumeFractionError::write() | 3 | 0.0687 | 0 |
| void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.05273 | 0 |

### G3x on M3_S3_poly_N64

Run directory /roundP/adv/M3_S3_poly_N64/G3x, profiling of processor0 at time 2.9999999998; last line: ExecutionTime = 30.550000000000001 s  ClockTime = 31 s  timeStepTime = 0.26999999999999957 s

| description | calls | totalTime (s) | childTime (s) |
|---|---|---|---|
| application::main | 1 | 30.62 | 28.33 |
| time.run() G3xprocessor0 | 576 | 27.77 | 22.62 |
| void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 21.01 | 18.5 |
| virtual void Foam::reconstruction::davof::reconstruct(bool) | 576 | 9.37 | 9.363 |
| void Foam::isoAdvection::timeIntegratedFlux() | 576 | 8.098 | 0 |
| davof::reconstruct::C normal model | 576 | 4.479 | 4.478 |
| void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 576 | 4.478 | 4.455 |
| virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 576 | 4.455 | 3.5 |
| void Foam::davofNormalModels::ringLinear::fit(Foam::vectorField&, Foam::label) | 576 | 3.5 | 0.2868 |
| davof::reconstruct::E boundaries and report | 576 | 2.155 | 0 |
| davof::reconstruct::D positioning | 576 | 1.58 | 0 |
| void Foam::isoAdvectorScheme::predictFaceFractions() | 576 | 1.558 | 0 |
| void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::DimensionedField<double, Foam::volMesh>; SuType = Foam::DimensionedField<double, Foam::volMesh>] | 576 | 1.026 | 0.02606 |
| davof::reconstruct::B explicit planes | 576 | 0.6799 | 0 |
| davof::reconstruct::A areaNormal and cells | 576 | 0.47 | 0.349 |
| functionObjects.execute() | 575 | 0.438 | 0.4286 |
| functionObject::areaFractionError:write | 575 | 0.3631 | 0.3628 |
| virtual bool Foam::functionObjects::areaFractionError::write() | 3 | 0.3628 | 0.3463 |
| void Foam::reconstruction::davof::formAreaNormal() | 576 | 0.349 | 0 |
| void Foam::davofInit::quadraticFaces(Foam::volScalarField&, Foam::surfaceScalarField&) | 3 | 0.3393 | 0.1742 |
| ringLinear::fit::exchange | 576 | 0.2868 | 0 |
| void Foam::davofInit::detrixheAslamState(Foam::volScalarField&, Foam::scalarField&, Foam::scalarField&, Foam::scalarField&) | 3 | 0.1742 | 0 |
| virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.08889 | 0.08406 |
| davof::reconstruct::C normal model | 1 | 0.07582 | 0.07582 |
| void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 1 | 0.07582 | 0.07576 |
| virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 1 | 0.07576 | 0.0561 |
| functionObject::volumeFractionError:write | 575 | 0.06408 | 0.06398 |
| virtual bool Foam::functionObjects::volumeFractionError::write() | 3 | 0.06398 | 0 |
| void Foam::davofNormalModels::ringLinear::fit(Foam::vectorField&, Foam::label) | 1 | 0.0561 | 5.51e-05 |

### jgy

Run directory /roundP/jet/jgy, profiling of processor0 at time 0.0004; last line: ExecutionTime = 292.83 s  ClockTime = 294 s

| description | calls | totalTime (s) | childTime (s) |
|---|---|---|---|
| application::main | 1 | 294.4 | 294.1 |
| time.run() jgyprocessor0 | 400 | 294 | 233.9 |
| fvMatrix::solve.p_rgh | 2400 | 229.7 | 229.3 |
| lduMatrix::solver.p_rgh | 2400 | 229.3 | 0 |
| void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::zeroField; SuType = Foam::zeroField] | 800 | 3.699 | 2.91 |
| virtual void Foam::reconstruction::davof::reconstruct(bool) | 800 | 1.65 | 1.643 |
| void Foam::isoAdvection::timeIntegratedFlux() | 800 | 0.9541 | 0 |
| davof::reconstruct::C normal model | 800 | 0.9493 | 0.9486 |
| void Foam::davofNormalModel::select(Foam::scalar, const vectorField&, Foam::vectorField&, Foam::boolList&) | 800 | 0.9486 | 0.9373 |
| virtual void Foam::davofNormalModels::ringLinear::modelNormals(Foam::scalar, Foam::vectorField&) | 800 | 0.9373 | 0.6017 |
| void Foam::davofNormalModels::ringLinear::fit(Foam::vectorField&, Foam::label) | 800 | 0.6017 | 0.1118 |
| davof::reconstruct::E boundaries and report | 800 | 0.4029 | 0 |
| void Foam::isoAdvectorScheme::predictFaceFractions() | 800 | 0.3635 | 0 |
| void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::zeroField; SuType = Foam::zeroField] | 800 | 0.3037 | 0.003913 |
| davof::reconstruct::A areaNormal and cells | 800 | 0.1709 | 0.1301 |
| fvMatrix::solve.pcorr | 1 | 0.1309 | 0.1305 |
| lduMatrix::solver.pcorr | 1 | 0.1305 | 0 |
| void Foam::reconstruction::davof::formAreaNormal() | 800 | 0.1301 | 0 |
| ringLinear::fit::exchange | 800 | 0.1118 | 0 |
| davof::reconstruct::D positioning | 800 | 0.07884 | 0 |

### jpy

Run directory /roundP/jet/jpy, profiling of processor0 at time 0.0004; last line: ExecutionTime = 287.71 s  ClockTime = 290 s

| description | calls | totalTime (s) | childTime (s) |
|---|---|---|---|
| application::main | 1 | 289.2 | 288.9 |
| time.run() jpyprocessor0 | 400 | 288.8 | 230 |
| fvMatrix::solve.p_rgh | 2400 | 225.3 | 224.9 |
| lduMatrix::solver.p_rgh | 2400 | 224.9 | 0 |
| void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::zeroField; SuType = Foam::zeroField] | 800 | 4.684 | 3.904 |
| virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 800 | 2.657 | 1.209 |
| void Foam::isoAdvection::timeIntegratedFlux() | 800 | 0.9667 | 0 |
| void Foam::reconstruction::plicRDF::setInitNormals(bool) | 800 | 0.7802 | 0.1906 |
| void Foam::isoAdvection::limitFluxes(const SpType&, const SuType&) [with SpType = Foam::zeroField; SuType = Foam::zeroField] | 800 | 0.2776 | 0.003047 |
| void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1992 | 0.2172 | 0 |
| void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 1992 | 0.2119 | 0 |
| void Foam::reconstruction::plicRDF::interpolateNormal() | 800 | 0.1906 | 0 |
| fvMatrix::solve.pcorr | 1 | 0.1169 | 0.1167 |
| lduMatrix::solver.pcorr | 1 | 0.1167 | 0 |

### existing jgx at t = 4e-4 (for comparison)

| description | calls | totalTime (s) | childTime (s) |
|---|---|---|---|
| time.run() jgxprocessor0 | 400 | 280.5 | 228.4 |
| virtual void Foam::reconstruction::davof::reconstruct(bool) | 1 | 0.02192 | 0.01992 |
| void Foam::reconstruction::davof::formAreaNormal() | 1 | 0.0001343 | 0 |
| void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::zeroField; SuType = Foam::zeroField] | 800 | 3.399 | 2.701 |
| virtual void Foam::reconstruction::davof::reconstruct(bool) | 800 | 1.531 | 0.9757 |
| void Foam::reconstruction::davof::formAreaNormal() | 800 | 0.1123 | 0 |
| bool Foam::reconstruction::davof::correctFaceFractions() | 800 | 0.0002572 | 0 |
| fvMatrix::solve.p_rgh | 2400 | 225 | 224.6 |

### existing jpx at t = 4e-4 (for comparison)

| description | calls | totalTime (s) | childTime (s) |
|---|---|---|---|
| time.run() jpxprocessor0 | 400 | 264.8 | 220 |
| void Foam::reconstruction::plicRDF::setInitNormals(bool) | 1 | 0.01953 | 0.0001192 |
| void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1 | 0.0001192 | 0 |
| void Foam::isoAdvection::advect(const SpType&, const SuType&) [with SpType = Foam::zeroField; SuType = Foam::zeroField] | 800 | 4.075 | 3.484 |
| virtual void Foam::reconstruction::plicRDF::reconstruct(bool) | 800 | 2.453 | 1.122 |
| void Foam::reconstruction::plicRDF::setInitNormals(bool) | 800 | 0.7312 | 0.1622 |
| void Foam::reconstruction::plicRDF::interpolateNormal() | 800 | 0.1622 | 0 |
| void Foam::reconstruction::plicRDF::gradSurf(const volScalarField&) | 1992 | 0.1945 | 0 |
| void Foam::reconstruction::plicRDF::calcResidual(Foam::List<Foam::reconstruction::plicRDF::normalRes>&) | 1992 | 0.1968 | 0 |
| fvMatrix::solve.p_rgh | 2400 | 215.9 | 215.6 |

