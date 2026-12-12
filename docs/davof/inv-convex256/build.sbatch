#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem-per-cpu=3800
#SBATCH -t 00:29:00
#SBATCH -J cx_build
#SBATCH -o inv-convex256/logs/%x.%j.out
#SBATCH -e inv-convex256/logs/%x.%j.err
# inv-convex256: build libleiaDavof in the clone inv-convex256/leia (model: inv-wisps/build.sbatch). The
# applications and the other leia libraries are copied from the main clone's platforms (they link
# libleiaDavof dynamically).
I=${SLURM_SUBMIT_DIR:?}/inv-convex256
cd $I/leia || exit 1
module purge; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
export WM_NCOMPPROCS=8
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
[ -d platforms ] || cp -a ${SLURM_SUBMIT_DIR}/leia/platforms .
. etc/leia-env.sh || exit 1
L=$I/logs
echo "build node $(hostname) $(date) head $(git log --oneline -1)"
wmakeLnInclude -u src/leiaLevelSet > $L/wmake_ln.log 2>&1; echo "lnInclude leiaLevelSet rc=$?"
etc/leia-stamp.sh src/davof leiaDavof
wmake src/davof > $L/wmake_lib.log 2>&1; rc=$?; echo "wmake lib rc=$rc"; tail -3 $L/wmake_lib.log | cut -c1-200
grep -n -i -E "error|warning" $L/wmake_lib.log | head -30
echo "md5 lib $(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8) (main $(md5sum ${SLURM_SUBMIT_DIR}/leia/platforms/$WM_OPTIONS/lib/libleiaDavof.so | cut -c1-8)) interIso $(md5sum $(command -v davofInterIsoFoam) | cut -c1-8) advector $(md5sum $(command -v davofAdvectorFoam) | cut -c1-8)"
ldd $(command -v davofAdvectorFoam) | grep leiaDavof
echo "BUILD-DONE rc=$rc $(date)"
