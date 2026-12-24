#!/bin/bash
# THE PUBLISHED BENCHMARK CASE WITH OUR interFlow BUILD (2026-12-22, STATUS 11.49 item 55; supervisor: "Pull the zip
# archive from the benchmark pre-print and examine the test case setup to see if there is any mistake somewhere").
#
# Source: the archive of Lippert, Tolle, Doerr, Maric, "A benchmark for surface-tension-driven incompressible
# two-phase flows" (arXiv 2212.02904), TUdatalib doi:10.48328/tudatalib-989, sepMultiphaseFoam.tgz, folder
# Setups/OpenFOAM-TwoPhaseFlow-setups/cases/hydrodynamic/oscillatingDroplet3D/templateCase. This script renders that
# template without change of its content (water-air, the capillary time step of derivedParameters.py with scale 1,
# decomposition simple (2 3 3) at resolution 100 as in the archive), runs setAlphaField and interFlow, and leaves
# postProcessing/interfaceHeight1 (the major semi-axis is half of the height above the boundary, as in the archive's
# CSV). The only edits are the ones that a newer TwoPhaseFlow or OpenFOAM version needs; each is printed.
#
# PRE-REGISTERED READ-OUT (2026-12-22, before the run; reference: the archive's oscillating_droplet_3D_interFlow.csv,
# water-air, resolution 100, fitted with a = c + A exp(-g t) cos(w t + phi) for t > 0.5 ms: interFlow-RDF g = 58.1 1/s,
# c/R = 0.9722, A/R = 0.0750, period +2.26 % against Lamb; interFlow-fP g = 75.6 1/s, c/R = 0.9927, A/R = 0.0510,
# period -4.92 %; Lamb 20.0 1/s):
#   V1 our build reproduces each published curve: g within 15 %, c/R within 0.005, the period within 1 %-point.
#      A failure of V1 means that the TwoPhaseFlow version (the archive: of2112; ours: commit 865555a with the plicRDF
#      file of the upstream master) or the rendering differs, and the comparison of our interFlow runs with the paper
#      needs this caveat.
#   V2 (reported) the same case with our settings of the level-set runs one at a time is NOT part of this script.
#
# Run inside the image with OpenFOAM and etc/leia-env.sh sourced:
#   bash run_benchmark_oscillating_droplet.sh <templateCase> <out dir> <RDF|fitParaboloid> [resolution=100]
set -u
TPL=$1; D=$2; MODEL=$3; RES=${4:-100}
rm -rf "$D"; mkdir -p "$D"; cp -r "$TPL"/0.org "$TPL"/constant "$TPL"/system "$D"/; cd "$D" || exit 1
python3 - "$MODEL" "$RES" <<'PY'
import math, re, sys
model, res = sys.argv[1], int(sys.argv[2])
solver = {"RDF": "interFlow-RDF", "fitParaboloid": "interFlow-fP"}[model]
L = 0.005; h = L/res
dt = math.sqrt((998.2 + 1.19)*h**3/(2*math.pi*72.74e-3))
dec = {50: (3, 1, 1), 100: (2, 3, 3), 200: (4, 5, 5)}[res]
vals = {"DELTA_T": repr(dt), "DOMAIN_LENGTH": "0.005", "RESOLUTION": str(res), "solver": "interFlow",
        "NDX": str(dec[0]), "NDY": str(dec[1]), "NDZ": str(dec[2]), "N_CORES_TOTAL": str(dec[0]*dec[1]*dec[2])}
env = {"solver": solver, "FLUID_PAIRING": "water-air"}
def render(text):
    out, stack = [], []          # stack of [taken already, active now]
    for line in text.splitlines():
        m = re.match(r"\s*<!--\((if|elif|else|end)\s*(.*?)\)-->\s*$", line)
        if m:
            kw, cond = m.group(1), m.group(2)
            if kw == "if":
                a = bool(eval(cond, {}, env)); stack.append([a, a])
            elif kw == "elif":
                a = (not stack[-1][0]) and bool(eval(cond, {}, env)); stack[-1] = [stack[-1][0] or a, a]
            elif kw == "else":
                a = not stack[-1][0]; stack[-1] = [True, a]
            else:
                stack.pop()
            continue
        if all(s[1] for s in stack):
            out.append(re.sub(r"\|-(\w+)-\|", lambda q: vals[q.group(1)], line))
    return "\n".join(out) + "\n"
for f in ["system/fvSolution", "system/blockMeshDict", "system/controlDict", "system/decomposeParDict",
          "constant/transportProperties"]:
    open(f, "w").write(render(open(f + ".template").read()))
open(".deltaT", "w").write(repr(dt))
print("rendered: solver", solver, "resolution", res, "deltaT", dt, "decomposition", dec)
PY
cat system/decomposeParDict | grep -v "^\s*$" | grep -i "method\|numberOf\|n  *(" | tr -s ' ' | tr '\n' ' '; echo
# ITEM 59 (2026-12-24): single changes against the archive's case. Every switch unset = the archive's case unchanged
# (arm B0 of item 59 proves it against the run of item 55).
#   BM_DIV="Gauss upwind"   the scheme of div(rhoPhi,U)            (archive: Gauss limitedLinearV 1)
#   BM_DDT=backward         ddtSchemes default                      (archive: Euler)
#   BM_DT_DIV=4             the time step divided by this integer   (archive: the capillary step, scale 1)
#   BM_OUTER=3 BM_CORR=2    PIMPLE nOuterCorrectors and nCorrectors (archive: 1 and 3)
#   BM_STF=heightFunction   surfaceForces surfaceTensionForceModel  (needs the TwoPhaseFlow build with that model)
#   BM_KE_FIELDS=5          write the fields of leiaKineticEnergyBudget every so many steps of the ARCHIVE's time
#                           step (the same instants in every arm) and keep the processor directories.
#                           NOTE (measured 2026-12-24): this edit rewrites system/controlDict, and foamDictionary
#                           prints deltaT with 6 digits (1.65328e-05 for 1.6532781410816546e-05). The arms B0 to
#                           B5 of item 59 and D1, D2 of item 61 ran with that rounded step. Since then the script
#                           writes deltaT last with every digit, unless BM_DT_ROUNDED=1 asks for the rounded step.
#   BM_DECOMP="3 3 1"       item 61: the numbers of the simple decomposition (archive: 2 3 3 at resolution 100)
if [ -n "${BM_DIV:-}" ]; then
    sed -i "s|^\(\s*div(rhoPhi,U)\s*\).*;|\1${BM_DIV};|" system/fvSchemes
fi
if [ -n "${BM_DDT:-}" ]; then
    sed -i "/^ddtSchemes/,/^}/ s|^\(\s*default\s*\).*;|\1${BM_DDT};|" system/fvSchemes
fi
DTDIV=${BM_DT_DIV:-1}
if [ "$DTDIV" != 1 ]; then
    DT0=$(foamDictionary -entry deltaT -value system/controlDict)
    foamDictionary -entry deltaT -set "$(python3 -c "print(repr($DT0/$DTDIV))")" system/controlDict > /dev/null
fi
if [ -n "${BM_DECOMP:-}" ]; then
    set -- $BM_DECOMP
    foamDictionary -entry numberOfSubdomains -set "$(($1*$2*$3))" system/decomposeParDict > /dev/null
    foamDictionary -entry coeffs.n -set "($1 $2 $3)" system/decomposeParDict > /dev/null
    set --
fi
[ -n "${BM_OUTER:-}" ] && foamDictionary -entry PIMPLE.nOuterCorrectors -set "$BM_OUTER" system/fvSolution > /dev/null
[ -n "${BM_CORR:-}" ] && foamDictionary -entry PIMPLE.nCorrectors -set "$BM_CORR" system/fvSolution > /dev/null
[ -n "${BM_STF:-}" ] && foamDictionary -entry surfaceForces.surfaceTensionForceModel -set "$BM_STF" constant/transportProperties > /dev/null
if [ -n "${BM_KE_FIELDS:-}" ]; then
    foamDictionary -entry functions.keFields -set "{ type writeObjects; libs (utilityFunctionObjects); objects (U p_rgh alpha.dispersed phi rhoPhi rho Kf_); writeOption anyWrite; writeControl timeStep; writeInterval $((BM_KE_FIELDS*DTDIV)); }" system/controlDict > /dev/null
fi
# foamDictionary rewrites the file with 6 digits (measured 2026-12-24: arm B0 of item 59 had deltaT 1.65328e-05 and
# differed from the run of item 55 by 1.7e-4 R). The time step is written last, with every digit.
DTFULL=$(python3 -c "print(repr($(cat .deltaT)/$DTDIV))")
[ "${BM_DT_ROUNDED:-0}" = 1 ] && DTFULL=$(foamDictionary -entry deltaT -value system/controlDict)
sed -i "s|^\(deltaT\s*\).*;|\1$DTFULL;|" system/controlDict
grep -q "^deltaT\s*$DTFULL;" system/controlDict || { echo "deltaT was not written"; exit 1; }
echo "arm: div(rhoPhi,U) = $(grep 'div(rhoPhi,U)' system/fvSchemes | tr -s ' ' | sed 's/^ //'); ddt = $(sed -n '/^ddtSchemes/,/^}/p' system/fvSchemes | grep default | tr -s ' ' | sed 's/^ //'); deltaT = $(foamDictionary -entry deltaT -value system/controlDict); nOuter = $(foamDictionary -entry PIMPLE.nOuterCorrectors -value system/fvSolution); nCorr = $(foamDictionary -entry PIMPLE.nCorrectors -value system/fvSolution); model = $(foamDictionary -entry surfaceForces.surfaceTensionForceModel -value constant/transportProperties); budget fields every ${BM_KE_FIELDS:-none} archive steps; decomposition = $(foamDictionary -entry coeffs.n -value system/decomposeParDict) ($(foamDictionary -entry numberOfSubdomains -value system/decomposeParDict) ranks)"
rm -rf 0; cp -r 0.org 0
blockMesh > log.blockMesh 2>&1 || { echo "blockMesh failed"; exit 1; }
setAlphaField > log.setAlphaField 2>&1 || { echo "setAlphaField failed: $(grep -m2 -A3 'FOAM FATAL' log.setAlphaField | tr '\n' ' ')"; exit 1; }
NP=$(foamDictionary -entry numberOfSubdomains -value system/decomposeParDict)
decomposePar -force > log.decomposePar 2>&1 || { echo "decomposePar failed"; exit 1; }
mpirun --bind-to none -np "$NP" interFlow -parallel > log.interFlow 2>&1
echo "interFlow rc=$? (a signal 6 after End is the known abort at library unload)"
grep -c "^Time = " log.interFlow; grep -m1 -A6 "FOAM FATAL" log.interFlow | cut -c1-200
ls postProcessing/interfaceHeight1/0/ 2>/dev/null
[ -n "${BM_KE_FIELDS:-}" ] || rm -rf processor*
