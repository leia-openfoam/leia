#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem-per-cpu=3800
#SBATCH -t 00:29:00
#SBATCH -J wc_cbuild
#SBATCH -o inv-warpedcut/logs/%x.%j.out
#SBATCH -e inv-warpedcut/logs/%x.%j.err
# inv-warpedcut, code task (Addendum C): build libleiaDavof and davofInitDeformationFlow3D in the clone
# inv-warpedcut/leia. The other applications stay the copies of the main clone's binaries (they link
# libleiaDavof dynamically, and none of the ones run here includes isoAdvectorScheme.H).
I=${SLURM_SUBMIT_DIR:?}/inv-warpedcut
cd $I/leia || exit 1
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
export WM_NCOMPPROCS=8
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. etc/leia-env.sh || exit 1
L=$I/logs
echo "build node $(hostname) $(date) head $(git log --oneline -1)"
git status --short | head -20
python3 etc/leia-check-deps.py; echo "check-deps rc=$?"
etc/leia-stamp.sh src/davof leiaDavof
wmake src/davof > $L/wmake_clib.log 2>&1; rc=$?; echo "wmake lib rc=$rc"; tail -3 $L/wmake_clib.log | cut -c1-200
grep -n -i -E "error|warning" $L/wmake_clib.log | head -60
wmake applications/utilities/preProcessing/davofInitDeformationFlow3D > $L/wmake_cinit.log 2>&1; rc2=$?; echo "wmake init rc=$rc2"; tail -2 $L/wmake_cinit.log | cut -c1-200
grep -n -i -E "error|warning" $L/wmake_cinit.log | head -20
echo "md5 lib $(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8) (main $(md5sum ${SLURM_SUBMIT_DIR}/leia/platforms/$WM_OPTIONS/lib/libleiaDavof.so | cut -c1-8)) advector $(md5sum $(command -v davofAdvectorFoam) | cut -c1-8) initShear $(md5sum $(command -v davofInitShearFlow3D) | cut -c1-8) initDeformation $(md5sum $(command -v davofInitDeformationFlow3D) | cut -c1-8)"
echo "stamp $(strings $FOAM_USER_LIBBIN/libleiaDavof.so | grep -m1 -E '^[0-9a-f]{8}(-dirty)?$')"
nm -DC $FOAM_USER_LIBBIN/libleiaDavof.so | grep -E "davofCutFaceAdvect::timeIntegratedFaceFlux|isoAdvection::advect<Foam::davofCorrectedFlux" | cut -c1-220
ldd $(command -v davofAdvectorFoam) | grep leiaDavof
echo "BUILD-DONE rc=$rc rc2=$rc2 $(date)"
