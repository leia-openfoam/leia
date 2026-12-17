# runs inside the image: G1, the curvature gate with the zero-set paraboloid geometry fit on five states
export HOME=/leia/home; source /usr/lib/openfoam/openfoam2606/etc/bashrc; cd /leia/leia-amr-zs; . etc/leia-env.sh
C=/leia/leia-amr-qv/studies/slAmr/qvDropOscN80CellFields/oscillatingDroplet3D_00000
for t in 0 0.00050086453 0.0010017291 0.0020034581 0.0029981327; do echo $t; done | xargs -P 5 -I{} bash -c "/leia/leia-amr-zs/workflow/scripts/curvature_on_state.sh $C {} /leia/tmp/cszs/cell_{} cubicLatticeZeroSetParaboloid"
echo ALLDONE
