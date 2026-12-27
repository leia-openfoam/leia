#!/bin/bash
#SBATCH -J sl-psolver
#SBATCH -A special00005
#SBATCH -N 1
#SBATCH -n 16
#SBATCH --exclusive
#SBATCH --constraint=i02
#SBATCH --mem-per-cpu=3500
#SBATCH -t 00:40:00
#SBATCH -o psolver.%x.%j.out
# STATUS 11.49 item 103: the linear solver of p_rgh, same tolerance, one prepared case, one arm after the other on one node.
#   sbatch -J sl-psolver-<mesh> --export=ALL,TREE=<tree>,CASE=<prepared case, not solved>,NAME=<mesh> pressure_solver_arms.sbatch
S=leiaSemiLagrangianLevelSetTwoPhaseFoam; : "${TREE:?}" "${CASE:?}" "${NAME:?}"
module purge
module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core
module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2 LEIA_BLASTAMR_DIR=$HOME/OpenFOAM/blastAMR-v2606-fix
cd "$TREE" || exit 1
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"; . ./etc/leia-env.sh || exit 1
[ -e "$CASE/log.$S" ] && { echo "refuse: $CASE was solved"; exit 1; }
R=$TREE/studies/slAmr/pressureSolver; mkdir -p "$R"; hostname
for arm in gamgDIC gamgDICGaussSeidel pcgGAMG; do
    D=$R/$NAME.$arm; [ -e "$D" ] && { echo "refuse: $D exists"; exit 1; }
    cp -r "$CASE" "$D" && cd "$D" || exit 1
    /usr/bin/python3 - "$arm" <<'P' || exit 1
import re, sys
arm = sys.argv[1]; p = "system/fvSolution"; s = open(p).read()
m = re.search(r"\n    p_rgh\n    \{(.*?)\n    \}", s, re.S)
assert m and "GAMG" in m.group(1) and re.search(r"smoother\s+DIC;", m.group(1)), "block of p_rgh not as expected"
b = m.group(1)
if arm == "gamgDICGaussSeidel":
    b = re.sub(r"smoother\s+DIC;", "smoother        DICGaussSeidel;", b)
elif arm == "pcgGAMG":
    b = re.sub(r"solver\s+GAMG;", "solver          PCG;", b)
    b = re.sub(r"smoother\s+DIC;", """preconditioner
        {
            preconditioner  GAMG;
            smoother        DIC;
            tolerance       1e-09;
            relTol          0;
            nVcycles        1;
        }""", b)
open(p, "w").write(s[:m.start(1)] + b + s[m.end(1):])
P
    srun --ntasks=16 --overlap --cpu-bind=none --kill-on-bad-exit=1 $S -parallel > log.$S 2>&1
    echo "$NAME $arm rc=$? $(bash "$TREE/workflow/scripts/foam_log_state.sh" log.$S) $(grep ClockTime log.$S | tail -1)"
    awk '/Solving for p_rgh/{n++; for(i=1;i<=NF;i++) if($i=="Iterations") s+=$(i+1)} /^Time = /{t++} END{print "   solves per step",n/t,"iterations per step",s/t}' log.$S
    cd "$TREE" || exit 1
done
for arm in gamgDICGaussSeidel pcgGAMG; do echo "== $arm against gamgDIC"
/usr/bin/python3 "$TREE/workflow/scripts/compare_metrics_csv.py" "$R/$NAME.gamgDIC/$S.csv" "$R/$NAME.$arm/$S.csv" --tol 1e-3 --skip ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME; done
echo "PSOLVER_DONE $NAME"
