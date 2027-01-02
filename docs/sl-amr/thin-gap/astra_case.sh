#!/usr/bin/env bash
# Run from the clone root, after sourcing OpenFOAM and etc/leia-env.sh.
# One existing allocation per invocation on SLURM. No child submissions.
# Usage: bash docs/sl-amr/thin-gap/astra_case.sh Mixed Deformation 64 8
set -eo pipefail
: "${FOAM_USER_APPBIN:?source etc/leia-env.sh}"
test "$WM_PROJECT_USER_DIR" = "$PWD"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
arm=$1
flow=$2
size=$3
np=$4
idx=$(case $size in 32|48) echo 00000;; 64) echo 00001;; 128) echo 00002;; *) exit 1;; esac)
study=astra$arm$flow
name=${study}${np}${5:-}
case_name=3D${flow,,}
if [[ $flow == Circle ]]; then case_name=2Dtranslation; fi
if [[ $flow == Poly ]]; then case_name=3Dshear; fi
dir="$PWD/studies/slAmr/$name/${case_name}_$idx"
config="config/slAmr/$study.yaml"
if [[ $size == 48 ]]; then
    # The intermediate point is a separate study, preserving all original
    # indices (including the cluster's 128 case). Change only the cell count.
    case "$flow" in Deformation|Translation|Shear) ;; *) exit 1;; esac
    name=${name}N48
    dir="$PWD/studies/slAmr/$name/${case_name}_$idx"
    test ! -e "$dir" || exit 1
    base=48
    if [[ $arm == Amr* ]]; then base=12; fi
    mkdir -p studies
    mid="studies/$name-48.yaml"
    test ! -e "$mid" || exit 1
    sed -e "s/^  N_CELLS:.*/  N_CELLS: ['$base']/" "$config" > "$mid"
    grep -Fq "  N_CELLS: ['$base']" "$mid"
    config="$mid"
fi
test ! -e "$dir" || { echo "Refusing to overwrite $dir"; exit 1; }
args=(--workflow-profile profiles/local --cores "$np" --jobs 1 --resources "tasks=$np"
      --configfile "$config" --config "study_name=$name" "np=$np")
if [[ $np == 1 ]]; then
    args+=(mode=serial)
    target="$dir/leiaSemiLagrangeLevelSetFoam.csv"
else
    target="$dir/.leia_reconstructed"
fi
if [[ -n ${SLURM_JOB_ID:-} ]]; then
    test "$np" -le "$SLURM_NTASKS"
    args+=("mpi_launcher=srun --ntasks={np} --overlap --cpu-bind=${ASTRA_CPU_BIND:-none} --kill-on-bad-exit=1")
fi
mkdir -p studies
file="studies/$name-$size"
snakemake "$target" "${args[@]}" -n > "$file.preview" 2>&1 || { tail -25 "$file.preview"; exit 1; }
grep -E '^(solve|reconstruct|total) ' "$file.preview" | tail -3
test "${DRY:-no}" != yes || exit 0
if [[ $arm == Amr* ]]; then
    # The base size is one quarter of the finest N on two levels.
    # Retain processor fields and write geometry at the scheduled times.
    snakemake "$dir/case_params.json" "${args[@]}" > "$file.render" 2>&1
    grep -q 'blastAMRgraded' "$dir/constant/dynamicMeshDict"
    grep -Eq 'maxRefinement +2;' "$dir/constant/dynamicMeshDict.blastAMRgraded"
    sed -i 's/\<orthogonal;/corrected;/g' "$dir/system/fvSchemes"
    sed -i 's/nNonOrthogonalCorrectors 0;/nNonOrthogonalCorrectors 1;/' "$dir/system/fvSolution"
    grep 'nNonOrthogonalCorrectors 1;' "$dir/system/fvSolution"
    grep 'Gauss linear corrected;' "$dir/system/fvSchemes"
    grep -E 'default +corrected;' "$dir/system/fvSchemes"
    sed -i '/^functions$/ {n;a\
    #includeFunc writeCellCentres\
    #includeFunc writeCellVolumes
    }' "$dir/system/fobjects"
    grep -q 'includeFunc writeCellCentres' "$dir/system/fobjects"
    if [[ ${5:-} == M4 ]]; then
        # The solver can write psi and alpha alone on the clipped last step.
        # Save its actual cell geometry even when runTime.writeTime() is false.
        stop=3
        if [[ $flow == Translation ]]; then stop=1.6; fi
        for field in CellCentres CellVolumes; do
            sed -i "/^functions$/ {n;a\\
    final$field { type write$field; libs (fieldFunctionObjects); timeStart $stop; executeControl timeStep; writeControl timeStep; }
    }" "$dir/system/fobjects"
        done
        grep 'finalCell' "$dir/system/fobjects"
    fi
fi
if [[ $flow == Poly ]]; then
    # The 3Dshear template hardcodes orthogonal schemes for hexes.
    # Change only the generated dictionaries before meshing.
    snakemake "$dir/case_params.json" "${args[@]}" > "$file.render" 2>&1
    pin=$(case $size in 32|48) echo 0.08;; 64) echo 0.04;; 128) echo 0.02;; esac)
    test "$(awk '$1=="maxCellSize"{sub(/;/,"",$2);print $2}' "$dir/system/meshDict")" = "$pin"
    sed -i 's/\<orthogonal;/corrected;/g' "$dir/system/fvSchemes"
    sed -i 's/nNonOrthogonalCorrectors 0;/nNonOrthogonalCorrectors 1;/' "$dir/system/fvSolution"
    grep 'nNonOrthogonalCorrectors 1;' "$dir/system/fvSolution"
    grep 'Gauss linear corrected;' "$dir/system/fvSchemes"
    grep -E 'default +corrected;' "$dir/system/fvSchemes"
fi
snakemake "$target" "${args[@]}" > "$file.workflow" 2>&1 || { tail -24 "$file.workflow"; exit 1; }
workflow/scripts/foam_log_state.sh "$dir/log.leiaSemiLagrangeLevelSetFoam"
grep 'lib.*SemiLagrangian' "$dir/leia.version"
grep -E '^[[:space:]]*reconstruction +[a-zA-Z]' "$dir/system/fvSolution"
tail -1 "$dir/leiaSemiLagrangeLevelSetFoam.csv"
