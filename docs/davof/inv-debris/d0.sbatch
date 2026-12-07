#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 20
#SBATCH --mem-per-cpu=3800
#SBATCH -J dbr_d0
#SBATCH -o inv-debris/logs/%x.%j.out
#SBATCH -e inv-debris/logs/%x.%j.err
# inv-debris D0 (diagnostic on copies of the stored fields of round JU): where are the low-alpha cells,
# and what does the DAVOF state hold on the jet inlet.
W=${SLURM_SUBMIT_DIR:?}
I=$W/inv-debris
module purge; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. $W/leia/etc/leia-env.sh || exit 1
echo "job $SLURM_JOB_ID node $(hostname) $(date)"
for row in JSu JGu; do
  cd $I/d0/$row || continue
  [ -d 0.0001 ] || reconstructPar -time '0.0001,0.0002,0.0003,0.0009,0.0018' > log.reconstructPar 2>&1
  cp $I/d0dict system/d0Dict
  postProcess -dict system/d0Dict -fields '(alpha.water alphaf.water phi)' -time '0.0001,0.0002,0.0003,0.0009,0.0018' > log.d0 2>&1; rc=$?
  echo "ROW $row rc=$rc"
  grep -a '^D0' log.d0
  [ $rc -ne 0 ] && tail -n 30 log.d0
done
echo "D0-DONE $(date)"
