#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem-per-cpu=3800
#SBATCH -t 00:29:00
#SBATCH -J wc_build
#SBATCH -o inv-warpedcut/logs/%x.%j.out
#SBATCH -e inv-warpedcut/logs/%x.%j.err
# inv-warpedcut: build libleiaDavof and davofInitShearFlow3D in the clone inv-warpedcut/leia (model:
# inv-kcxlcost/build.sbatch). The other applications and leia libraries are copied from the main clone's
# platforms (they link libleiaDavof dynamically; none of the ones run here includes davof.H).
I=${SLURM_SUBMIT_DIR:?}/inv-warpedcut
cd $I/leia || exit 1
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
export WM_NCOMPPROCS=8
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
[ -d platforms ] || cp -a ${SLURM_SUBMIT_DIR}/leia/platforms .
. etc/leia-env.sh || exit 1
L=$I/logs
echo "build node $(hostname) $(date) head $(git log --oneline -1)"
git status --short | head -20
wmakeLnInclude -u src/leiaLevelSet > $L/wmake_ln.log 2>&1; echo "lnInclude leiaLevelSet rc=$?"
etc/leia-stamp.sh src/davof leiaDavof
wmake src/davof > $L/wmake_lib.log 2>&1; rc=$?; echo "wmake lib rc=$rc"; tail -3 $L/wmake_lib.log | cut -c1-200
grep -n -i -E "error|warning" $L/wmake_lib.log | head -40
wmake applications/utilities/preProcessing/davofInitShearFlow3D > $L/wmake_init.log 2>&1; rc2=$?; echo "wmake init rc=$rc2"; tail -2 $L/wmake_init.log | cut -c1-200
grep -n -i -E "error|warning" $L/wmake_init.log | head -20
echo "md5 lib $(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8) (main $(md5sum ${SLURM_SUBMIT_DIR}/leia/platforms/$WM_OPTIONS/lib/libleiaDavof.so | cut -c1-8)) advector $(md5sum $(command -v davofAdvectorFoam) | cut -c1-8) initShear $(md5sum $(command -v davofInitShearFlow3D) | cut -c1-8) (main $(md5sum ${SLURM_SUBMIT_DIR}/leia/platforms/$WM_OPTIONS/bin/davofInitShearFlow3D | cut -c1-8))"
echo "libbin $FOAM_USER_LIBBIN appbin $FOAM_USER_APPBIN"
command -v davofAdvectorFoam davofInitShearFlow3D davofInitFields
ldd $(command -v davofAdvectorFoam) | grep leiaDavof
echo "BUILD-DONE rc=$rc rc2=$rc2 $(date)"
