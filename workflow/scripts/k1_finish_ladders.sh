#!/bin/bash
# k1_finish_ladders.sh   (laptop, from the root of a checkout of feature/slls-amr; the host of the runs is the argument)
#   k1_finish_ladders.sh <ssh host> <root of the trees on that host>
# The last step of the campaign of STATUS 11.56: when the studies k1ShearN256 and k1DeformationN256 of the tree leia-kz16
# are complete, write the table kinematic_ladders from the studies k1* on the host (tmp/kz16/read16.sh there), pull the two
# small files into docs/sl-amr/sl-amr-article/data/tables-v2/ and print the comparison with the present block.
# It starts no run and changes nothing but these two files. No host name is stored in the repository.
H=${1:?ssh host}; R=${2:?root of the trees on the host}
ssh -o ConnectTimeout=15 "$H" "cd $R && for s in k1ShearN256 k1DeformationN256; do for c in leia-kz16/studies/slAmr/\$s/*_0*; do echo \"\$s \$(bash leia-kz16/workflow/scripts/foam_log_state.sh \$c/log.leiaSemiLagrangeLevelSetFoam) \$(grep ExecutionTime \$c/log.leiaSemiLagrangeLevelSetFoam | tail -1 | cut -c1-30) \$(grep -m1 'reconstruction ' \$c/system/fvSolution | tr -s ' ')\"; done; done; bash tmp/kz16/read16.sh 95 kinematic_ladders | tail -2" || exit 1
D=docs/sl-amr/sl-amr-article/data
rsync -a "$H:$R/tmp/kz16/tables/kinematic_ladders.csv" "$H:$R/tmp/kz16/tables/kinematic_ladders.tex" $D/tables-v2/ || exit 1
echo "--- the new block"; cat $D/tables-v2/kinematic_ladders.tex
echo "--- diff against the present block (first line excluded; no output = identical)"
diff <(sed 1d $D/tables/kinematic_ladders.tex) <(sed 1d $D/tables-v2/kinematic_ladders.tex)
