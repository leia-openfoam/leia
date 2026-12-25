#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 8
#SBATCH -t 30
#SBATCH --mem-per-cpu=3800
#SBATCH -o inv-thinliquid/logs/%x.%j.out
#SBATCH -e inv-thinliquid/logs/%x.%j.err
# inv-thinliquid (docs/davof/REPORT-inv-thinliquid.md): rows of the 3D dam break from t = 0 to the
# last window end, one after the other on one node. Set-up of a row as inv-twophase/tp.sbatch
# (dambreak/{DP,DG}, base/constant, mkalphaf.py), with the mesh refined RES times per direction.
# Submit from $W.
# Env: ROWS  space-separated row specifications TAG:BASE:XKEYS:OPT
#              BASE  P | K | KCX | KCXL
#              XKEYS '-' or '+'-joined key=value tokens set in the alpha solver dictionary
#                    (an existing key is replaced, a new key is inserted)
#              OPT   '-' | slip (U of the patch defaultFaces, the z side walls: slip instead of noSlip)
#                    | w26 (windows "0.26 0.3", the stored protocol)
#      RES   1 (stored mesh, 145 152 cells) | 2 (every block's cell counts doubled)
#      WINS  window ends (default "0.1 0.2 0.26 0.3"), a restart from the stored state at each
#      LMD5  expected md5 (8 characters) of libleiaDavof.so
# A row whose folder exists is continued: finished windows are skipped, the time folders after
# the last finished window end are removed, the unfinished window starts again from that state.
W=${SLURM_SUBMIT_DIR:?}
I=$W/inv-thinliquid
: ${ROWS:?} ${LMD5:?}
RES=${RES:-1}
WINS0=${WINS:-"0.1 0.2 0.26 0.3"}
PY=/usr/bin/python3
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader,tcp OMPI_MCA_mtl=^ofi,psm2
export OMPI_MCA_mpi_yield_when_idle=1
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. $I/leia/etc/leia-env.sh || exit 1
echo "job $SLURM_JOB_ID ROWS [$ROWS] RES $RES WINS [$WINS0] node $(hostname) $(date) mpirun $(command -v mpirun)"
L5=$(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8); S5=$(md5sum $(command -v davofInterIsoFoam) | cut -c1-8)
echo "md5 lib $L5 solver $S5 ($FOAM_USER_LIBBIN)"; ldd $(command -v davofInterIsoFoam) | grep leiaDavof
if [ "$L5" != "$LMD5" ] || [ "$S5" != 58b14668 ]; then echo "MD5 DIFFERENT, STOP"; exit 3; fi
echo "md5 tpFO $(md5sum $I/tpFO | cut -c1-8) tpFO2 $(md5sum $I/tpFO2 | cut -c1-8) tlFO $(md5sum $I/tlFO | cut -c1-8) twophase originals $(md5sum $W/inv-twophase/tpFO | cut -c1-8) $(md5sum $W/inv-twophase/tpFO2 | cut -c1-8)"
$PY -c 'import numpy, sys; print("python", sys.version.split()[0], "numpy", numpy.__version__)'
uptime

# set a key of the alpha solver dictionary: replace the one existing line or insert a new one
setkey () {
  local k=$1 v=$2 n
  n=$(grep -c "^ *$k  *[^ ]*;" system/fvSolution)
  if [ "$n" = 1 ]; then sed -i "s/^\( *$k\)  *[^ ]*;/\1 $v;/" system/fvSolution
  elif [ "$n" = 0 ]; then sed -i "/^ *surfCellTol /a\        $k $v;" system/fvSolution
  else echo "KEY $k occurs $n times, STOP"; exit 5; fi
  echo "setkey $k -> $(grep "^ *$k " system/fvSolution | tr -s ' ')"
}

for spec in $ROWS; do
  IFS=: read TAG ROW XKEYS OPT <<< "$spec"
  WINS=$WINS0; [ "$OPT" = w26 ] && WINS="0.26 0.3"
  C=$I/runs/$TAG
  echo "===== ROW $TAG base $ROW keys [$XKEYS] opt [$OPT] RES $RES WINS [$WINS] $(date)"
  case $ROW in P) old=DP;; *) old=DG;; esac
  if [ -f $C/.row_done ]; then echo "row $TAG is finished and stored ($I/npz/$TAG.npz): skipped"; continue; fi
  if [ ! -f $C/.setup_done ]; then
    rm -rf $C; mkdir -p $C
    cp -r $W/dambreak/$old/0.orig $C/0.orig
    cp -r $W/dambreak/base/constant $C/constant
    cp -r $W/dambreak/$old/system $C/system
    cd $C || exit 1
    A='/^ *ringLinearExplicitCentroids true;/a\'
    if [ $ROW != P ]; then
      sed -i 's/^\( *ringLinearKernelWidth\) 1.0;/\1 0.75;/' system/fvSolution
      sed -i "$A        ringLinearStencilWhenNew true;\n        davofFewSyncs true;" system/fvSolution
      case $ROW in KCX|KCXL)
        sed -i "$A        ringLinearExplicitCCS true;" system/fvSolution
        sed -i "$A        ringLinearConvex true;" system/fvSolution;;
      esac
      [ $ROW = KCXL ] && sed -i "$A        ringLinearLimit true;" system/fvSolution
    fi
    sed -i 's/^startFrom .*/startFrom       latestTime;/; s/^writeInterval .*/writeInterval   0.02;/' system/controlDict
    sed -i 's/^writeFormat .*/writeFormat     ascii;/' system/controlDict
    foamDictionary -entry deltaT -set 0.001 system/controlDict > /dev/null
    case $ROW in
      P) ref=$W/roundKCXL/dam/DP;; K) ref=$W/dambreak2/DK;; KCX) ref=$W/roundKCX/dam/DKCX;; KCXL) ref=$W/roundKCXL/dam/DKCXL;;
    esac
    echo "----- audit 1: the base row against the stored row $ref (before keys, option, mesh, read-out)"
    for f in fvSolution fvSchemes controlDict decomposeParDict blockMeshDict setFieldsDict; do echo "--- $f"; diff <(grep -v '^ *//' $ref/system/$f | grep -v '^ *$' | sed 's/  */ /g') <(grep -v '^ *//' system/$f | grep -v '^ *$' | sed 's/  */ /g'); done
    for f in transportProperties g turbulenceProperties; do echo "--- constant/$f"; diff $ref/constant/$f constant/$f; done
    for f in U alpha.water p_rgh; do echo "--- 0.orig/$f"; diff $ref/0.orig/$f 0.orig/$f; done
    cp system/fvSolution fvSolution.base; cp system/blockMeshDict blockMeshDict.base; cp 0.orig/U U.base
    if [ "$XKEYS" != "-" ]; then
      for k in ${XKEYS//+/ }; do setkey "${k%%=*}" "${k#*=}"; done
    fi
    if [ "$OPT" = slip ]; then
      foamDictionary 0.orig/U -entry boundaryField/defaultFaces/type -set slip > /dev/null
    fi
    if [ "$RES" != 1 ]; then
      $PY - "$RES" <<'PY'
import re, sys
r = int(sys.argv[1])
t = open('system/blockMeshDict').read()
def f(m):
    return m.group(1) + '(%d %d %d)' % tuple(r*int(x) for x in m.group(2).split())
t2, n = re.subn(r'(hex \([0-9 ]+\) )\((\d+ \d+ \d+)\)', f, t)
assert n == 5, n
open('system/blockMeshDict', 'w').write(t2)
PY
    fi
    echo "----- audit 2: this row against its base row (keys, option, mesh)"
    diff fvSolution.base system/fvSolution; diff blockMeshDict.base system/blockMeshDict; diff U.base 0.orig/U
    echo "----- end audit"
    cp -r 0.orig 0
    blockMesh > log.blockMesh 2>&1; echo "blockMesh rc $?"; grep -a 'nCells' log.blockMesh | head -1
    setFields > log.setFields 2>&1; echo "setFields rc $?"
    echo "cells with alpha 1: $(grep -c '^1$' 0/alpha.water)"
    if [ $ROW != P ]; then $PY $W/dambreak/mkalphaf.py; fi
    postProcess -func writeCellCentres -time 0 > log.writeCellCentres 2>&1; echo "writeCellCentres rc $?"
    postProcess -func writeCellVolumes -time 0 > log.writeCellVolumes 2>&1; echo "writeCellVolumes rc $?"
    mkdir -p geom; mv 0/C 0/V geom/ 2>/dev/null; rm -f 0/Cx 0/Cy 0/Cz
    sed -i 's/^writeFormat .*/writeFormat     binary;/' system/controlDict
    sed -i "s/^numberOfSubdomains .*/numberOfSubdomains 8;/" system/decomposeParDict
    decomposePar > log.decomposePar 2>&1; echo "decompose rc $?"
    if [ "$RES" = 1 ]; then
      awk 'NR==FNR {if ($0 == "}") last = NR; next} FNR != last' $I/tpFO $I/tpFO >> system/controlDict
    else
      printf 'functions\n{\n' >> system/controlDict
    fi
    cat $I/tpFO2 $I/tlFO >> system/controlDict
    # TLR=1: the per-step split of the thin liquid by position (line TLR), read only
    [ "$TLR" = 1 ] && cat $I/tlFO2 >> system/controlDict
    echo "}" >> system/controlDict
    echo "read-outs appended: twophaseTP2 $(grep -c 'twophaseTP2' system/controlDict) twophaseTPW $(grep -c 'twophaseTPW' system/controlDict) thinliquidTLA $(grep -c 'thinliquidTLA' system/controlDict)"
    [ -d $I/dyn$RES ] && cp -r $I/dyn$RES dynamicCode
    touch .setup_done
  else
    cd $C || exit 1
    echo "row folder exists: continued"
  fi

  i=0; prev=0; TS=0; TP=0; ok=1
  for END in $WINS; do
    i=$((i+1)); rc=0
    if [ -f log.solver.$i ] && grep -a -q '^End' log.solver.$i && [ -d processor0/$END ]; then
      echo "window $i to $END already finished"; prev=$END
    else
      [ -f log.solver.$i ] && mv log.solver.$i log.partial.$i.$SLURM_JOB_ID
      for p in processor*; do
        for d in $p/*; do
          b=$(basename $d)
          echo "$b" | grep -q -E '^[0-9.]+$' || continue
          if awk -v a="$b" -v f="$prev" 'BEGIN {exit !(a > f + 1e-9)}'; then rm -rf "$d"; fi
        done
      done
      foamDictionary -entry endTime -set $END system/controlDict > /dev/null
      # --bind-to none (2026-12-25): Slurm hands out 8 hyperthreads that hwloc groups into 7 units,
      # mpirun then binds 7 ranks and leaves one floating over all 8, it shares a hyperthread with a
      # bound rank and the busy-waiting ranks stall (steps of 50 s instead of 0.8 s, job 59771706)
      mpirun --bind-to none -np 8 davofInterIsoFoam -parallel > log.solver.$i 2>&1; rc=$?
      mkdir -p $I/dyn$RES; cp -rn dynamicCode/. $I/dyn$RES/ 2>/dev/null
      prev=$END
    fi
    n=$(grep -a -c '^Time = ' log.solver.$i)
    pit=$(grep -a 'Solving for p_rgh' log.solver.$i | awk '{s=$0; sub(/.*No Iterations /,"",s); t+=s+0} END {print t+0}')
    ex=$(grep -a '^ExecutionTime' log.solver.$i | tail -n 1 | awk '{print $3}')
    last=$(grep -a '^Time = ' log.solver.$i | tail -n 1 | awk '{print $3}')
    TS=$((TS+n)); TP=$((TP+pit))
    echo "WIN $TAG $i END $END rc=${rc:-0} steps $n last $last p_rgh_iterations $pit ExecutionTime $ex TPH_lines $(grep -a -c '^TPH' log.solver.$i) TPW_lines $(grep -a -c '^TPW' log.solver.$i) TLA_lines $(grep -a -c '^TLA' log.solver.$i) limit_lines $(grep -a -c 'ringLinear limit on' log.solver.$i) ccs_lines $(grep -a -c 'ringLinear explicit planes positioned by CCS' log.solver.$i) $(date +%T)"
    if ! grep -a -q '^End' log.solver.$i; then tail -n 30 log.solver.$i | cut -c1-250; ok=0; break; fi
    # file quota (rule of 2026-12-25): keep only the restart states and the compared times
    for p in processor*; do
      for d in $p/*; do
        b=$(basename $d)
        echo "$b" | grep -q -E '^[0-9.]+$' || continue
        case $b in 0|0.1|0.2|0.24|0.26|0.28|0.3) ;; *) rm -rf "$d";; esac
      done
    done
  done
  echo "RESULT $TAG ROW $ROW RES $RES keys [$XKEYS] opt [$OPT] steps $TS p_rgh_iterations $TP ok $ok md5 lib $L5 solver $S5 host $(hostname) job $SLURM_JOB_ID"
  if [ $ok = 1 ]; then
    reconstructPar -time '0.1,0.2,0.24,0.28,0.3' -fields '(alpha.water U)' > log.reconstructPar 2>&1; echo "reconstructPar rc $?"
    mkdir -p $I/npz
    $PY $I/tl_post.py $C $RES $I/npz/$TAG.npz; prc=$?; echo "tl_post rc $prc"
    if [ $prc = 0 ] && [ -s $I/npz/$TAG.npz ]; then
      # the fields are stored on the cells of h: remove the row's field files (own files only)
      rm -rf processor* geom dynamicCode 0 0.1 0.2 0.24 0.28 0.3
      [ "$RES" != 1 ] && rm -rf constant/polyMesh
      touch .row_done
      echo "row $TAG stored, field files removed, files left in the row folder: $(find . -type f | wc -l)"
    fi
  fi
done
echo "TL-DONE $(date)"
