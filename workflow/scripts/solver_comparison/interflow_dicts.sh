#!/bin/bash
# The interFlow dictionaries of item 88, in the current case. $1 = ifh or ifd (the solution controls of item 49,
# run_interflow_oscillation.sh) or ifr (those of cases/interFlowDroplet3D, the TwoPhaseFlow reference case).
set -u
A='"alpha.*"
    {
        advectionScheme      isoAdvection;
        reconstructionScheme plicRDF;
        vof2IsoTol           1e-8;
        surfCellTol          1e-8;
        isoFaceTol           1e-8;
        nAlphaBounds         3;
        snapTol              1e-12;
        clip                 true;
        nAlphaSubCycles      NSUB;
        nAlphaCorr           1;
        cAlpha               1;
        writeVTK             false;
        writeIsoFaces        false;
    }'
if [ "$1" != ifr ]; then
cat > system/fvSolution <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    ${A/NSUB/2}
    "pcorr.*"   { solver GAMG; smoother DIC; tolerance 1e-10; relTol 0; }
    p_rgh       { solver GAMG; smoother DIC; tolerance 1e-09; relTol 0.01; }
    p_rghFinal  { solver GAMG; smoother DIC; tolerance 1e-09; relTol 0; }
    "U.*"       { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-08; relTol 0; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 3; nCorrectors 2; nNonOrthogonalCorrectors 1; correctPhi no; pRefCell 0; pRefValue 0; }
EOF
else
cat > system/fvSolution <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    ${A/NSUB/1}
    "pcorr.*"   { solver GAMG; smoother DICGaussSeidel; tolerance 1e-10; relTol 0; }
    p_rgh       { solver GAMG; smoother DICGaussSeidel; tolerance 1e-10; relTol 1e-05; maxIter 20; minIter 5; }
    p_rghFinal  { solver GAMG; smoother DICGaussSeidel; tolerance 1e-12; relTol 0; maxIter 40; minIter 5; }
    "U.*"       { solver PBiCGStab; preconditioner DILU; tolerance 1e-20; relTol 0; minIter 10; }
}
PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 4; nNonOrthogonalCorrectors 0; correctPhi yes; pRefCell 0; pRefValue 0; }
EOF
cat > system/fvSchemes <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { div(rhoPhi,U) Gauss linear; div(phi,alpha) Gauss vanLeer; div(phirb,alpha) Gauss interfaceCompression; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
fluxRequired { default no; p_rgh; pcorr; alpha.water; }
EOF
foamDictionary -entry adjustTimeStep -set yes system/controlDict > /dev/null
fi
cat >> constant/transportProperties <<'EOF'

surfaceForces
{
    sigma                     0.07274;
    surfaceTensionForceModel  heightFunction;
    accelerationForceModel    gravity;
    deltaFunctionModel        alphaCSF;
}
EOF
