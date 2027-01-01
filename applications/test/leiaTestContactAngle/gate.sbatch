#!/bin/bash
#SBATCH -J gnbc-gate
#SBATCH -A special00005
#SBATCH -N 1
#SBATCH -n 16
#SBATCH --mem-per-cpu=3500
#SBATCH -t 01:30:00
#SBATCH -o gnbc-gate.%j.out
#SBATCH -e gnbc-gate.%j.err
# Build the clone and run the static gate of the contact line (STATUS 11.59 item 38), serial and on 4 ranks.
#   sbatch applications/test/leiaTestContactAngle/gate.sbatch        from the clone root
cd "${SLURM_SUBMIT_DIR:?}" || exit 1
ROOT=$PWD
module purge
module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core
module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
export LEIA_BLASTAMR_DIR="${LEIA_BLASTAMR_DIR:-$HOME/OpenFOAM/blastAMR-v2606-fix}"
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. "$ROOT/etc/leia-env.sh" || exit 1
echo "commit $(git rev-parse --short HEAD) on $(hostname)"
WM_NCOMPPROCS=$SLURM_NTASKS ./Allwmake > gnbc-build.$SLURM_JOB_ID.log 2>&1
echo "Allwmake rc=$?"; grep -n 'error:\|undefined reference' gnbc-build.$SLURM_JOB_ID.log | head -20
ls -la --time-style=full-iso "$FOAM_USER_APPBIN/leiaTestContactAngle" "$FOAM_USER_LIBBIN/libleiaCore.so" || exit 1
strings "$FOAM_USER_LIBBIN/libleiaCore.so" | grep -c contactRegionGNBC

run()   # cells per radius
{
    local d=runs/gnbc-gate-$SLURM_JOB_ID/R$1; mkdir -p "$d/system" "$d/constant"; cd "$d" || exit 1
    local n=$((3*$1)) nz=$((5*$1/2))
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n' blockMeshDict > system/blockMeshDict
    cat >> system/blockMeshDict <<DICT
scale 1e-3;
vertices ((0 0 0)(3 0 0)(3 3 0)(0 3 0)(0 0 2.5)(3 0 2.5)(3 3 2.5)(0 3 2.5));
blocks (hex (0 1 2 3 4 5 6 7) ($n $n $nz) simpleGrading (1 1 1));
boundary
(
    bottom { type wall; faces ((0 3 2 1)); }
    walls { type wall; faces ((0 4 7 3)(2 6 5 1)(1 5 4 0)(3 7 6 2)(4 5 6 7)); }
);
DICT
    local f
    for f in controlDict fvSchemes fvSolution decomposeParDict; do
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n' $f > system/$f; done
    echo 'application leiaTestContactAngle; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;' >> system/controlDict
    echo 'ddtSchemes { default Euler; } gradSchemes { default Gauss linear; } divSchemes { default none; } laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }' >> system/fvSchemes
    echo 'solvers {} levelSet { semiLagrangian { reconstruction cubicLatticeHessianConvex; stencil point; stencilBoundaryFaces inflowOnly; } }' >> system/fvSolution
    echo 'numberOfSubdomains 4; method hierarchical; coeffs { n (2 2 1); }' >> system/decomposeParDict
    blockMesh > log.blockMesh 2>&1 || { tail -20 log.blockMesh; exit 1; }
    leiaTestContactAngle > log.serial 2>&1; echo "R/h $1 serial rc=$?"
    decomposePar > log.decomposePar 2>&1
    mpirun -np 4 leiaTestContactAngle -parallel > log.np4 2>&1; echo "R/h $1 np 4 rc=$?"
    grep -E '^cap|PASS|FAIL| C  |PASSED|FAILED|ERROR|error' log.serial
    echo "--- FAIL or end on 4 ranks"; grep -E 'FAIL|PASSED|ERROR' log.np4
    cd "$ROOT" || exit 1
}
run 12; run 20
