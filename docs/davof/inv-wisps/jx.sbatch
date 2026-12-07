#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 8
#SBATCH -t 30
#SBATCH --mem-per-cpu=3800
#SBATCH -o inv-wisps/logs/%x.%j.out
#SBATCH -e inv-wisps/logs/%x.%j.err
# inv-wisps X4: coarse jet, row JX = round P5's JK (jetU/JGu + the two cost keys) + ringLinearConvex true,
# t = 0 to 6e-4, 8 ranks, the clone's binary; then the D0 read-out of inv-debris (jetC/d0dict) at 3e-4, 6e-4.
W=${SLURM_SUBMIT_DIR:?}
I=$W/inv-wisps
module purge; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. $I/leia/etc/leia-env.sh || exit 1
echo "job $SLURM_JOB_ID node $(hostname) $(date)"
echo "md5 lib $(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8) davofInterIsoFoam $(md5sum $(command -v davofInterIsoFoam) | cut -c1-8)"
ldd $(command -v davofInterIsoFoam) | grep leiaDavof
SRC=$W/jetU/JGu
C=$I/jet/JX
rm -rf $C; mkdir -p $C; cp -r $SRC/0 $SRC/constant $SRC/system $C/
cd $C || exit 1
for k in "ringLinearStencilWhenNew true" "davofFewSyncs true" "ringLinearConvex true"; do
  sed -i "/^ *ringLinearExplicitCentroids true;/a\\        $k;" system/fvSolution
done
foamDictionary -entry startFrom -set startTime system/controlDict > /dev/null
foamDictionary -entry startTime -set 0 system/controlDict > /dev/null
foamDictionary -entry endTime -set 6e-4 system/controlDict > /dev/null
foamDictionary -entry writeInterval -set 1e-4 system/controlDict > /dev/null
sed -i '/^profiling/,/^}/ s/active *[a-z]*;/active true;/' system/controlDict
echo "diff fvSolution against round P5's JK:"; diff $W/jetC/K/JK/system/fvSolution system/fvSolution
echo "diff controlDict against round P5's JK:"; diff $W/jetC/K/JK/system/controlDict system/controlDict
decomposePar > log.decomposePar 2>&1; echo "decomposePar rc $?"
mpirun -np 8 davofInterIsoFoam -parallel > log.solver 2>&1; rc=$?
echo "ROW JX rc=$rc $(grep -a '^Time = ' log.solver | tail -n 1) steps $(grep -a -c '^Time = ' log.solver); $(grep -a '^ExecutionTime' log.solver | tail -n 1)"
reconstructPar -time '0.0003,0.0006' > log.reconstructPar 2>&1; echo "reconstructPar rc=$?"
cp $W/jetC/d0dict system/d0Dict
postProcess -dict system/d0Dict -fields '(alpha.water alphaf.water phi)' -time '0.0003,0.0006' > log.d0 2>&1; echo "d0 rc=$?"
grep -a '^D0 t .* partial' log.d0 | cut -c1-260
# p_rgh iterations and steps up to 6e-4 in JX and in round P5's JK and JSu (read only)
for L in $C/log.solver $W/jetC/K/JK/log.solver $W/jetC/K/JSu/log.solver; do
  awk -v L=$L '/^Time = / {t=$3+0; if (t <= 6.0000001e-4) n++} /Solving for p_rgh/ {if (t <= 6.0000001e-4) {split($0,a,"No Iterations "); it+=a[2]}} END {printf "PRGH %s steps_to_6e-4 %d p_rgh_iter %d\n", L, n, it}' $L
done
echo "JX-DONE $(date)"
