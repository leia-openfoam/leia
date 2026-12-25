#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH -t 10
#SBATCH --mem-per-cpu=3800
#SBATCH -o inv-warpedcut/logs/%x.%j.out
#SBATCH -e inv-warpedcut/logs/%x.%j.err
# inv-warpedcut: builds ONLY the test instrument libwcCutFaceAdvectFix.so (LD_PRELOAD) of this clone.
# libleiaDavof.so and the applications are not rebuilt (md5 printed before and after).
W=${SLURM_SUBMIT_DIR:?}
P=$W/inv-warpedcut
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. $P/leia/etc/leia-env.sh || exit 1
echo "FOAM_USER_LIBBIN $FOAM_USER_LIBBIN"
echo "before: lib $(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8)"
cd $P/leia/applications/test/wcCutFaceAdvectFix || exit 1
wmake libso 2>&1 | tail -n 60
echo "after: lib $(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8) solver $(md5sum $(command -v davofAdvectorFoam) | cut -c1-8)"
ls -la $FOAM_USER_LIBBIN/libwcCutFaceAdvectFix.so
echo "FIXMD5 $(md5sum $FOAM_USER_LIBBIN/libwcCutFaceAdvectFix.so | cut -c1-8)"
nm -D -C $FOAM_USER_LIBBIN/libwcCutFaceAdvectFix.so | grep " T .*cutFaceAdvect"
echo "calls of the replaced functions in libgeometricVoF.so:"
objdump -d --no-show-raw-insn -C $FOAM_LIBBIN/libgeometricVoF.so | grep -E "call.*cutFaceAdvect::timeIntegrated(Area|FaceFlux)" | sed 's/.*callq *[0-9a-f]* //' | sort | uniq -c
echo "FIXBUILD-DONE $(date)"
