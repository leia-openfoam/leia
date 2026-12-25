#!/bin/bash
# THE CELL-POINT CLOSEST-POINT VELOCITY EXTENSION ON THE RECORDED VELOCITY, item 70 (2026-12-25, STATUS 11.49;
# supervisor: "isoAdvector uses IDW simply on PLIC centroids to move the interface forward ... Why don't we use that
# as well?" and "yes, pre-register and run the two replay arms").
#
# leiaReplaySLAdvection -extension -extSampling cellPoint: every band cell takes the recorded trace velocity
# (fvc::reconstruct of the flux in the coupled run) at its closest point x_p on the zero set of its own quadratic of
# psi^n, from OpenFOAM's cell-point interpolation (inverse-distance weights from the cell centres to the mesh
# points, linear in the tetrahedra: the interpolation of isoAdvector). The value is a function of the point, so all
# cells with the same closest point get the same velocity. -extNormalOnly keeps the normal speed only:
# u_ext = (u(x_p) . n_p) n_p. Band |psi/|grad psi|| < 6 h, as in item 48. A diagnostic of the replay utility only.
#
# ARMS (one change each; the record qvDropOscN80CellRec of the per-cell coupled run, mode clean, 8 ranks):
#   P  no extension (control: it must reproduce the plain replay of item 43, qvDropOscN80CellReplay_clean)
#   Q  -extension                                  the per-cell quadratic of item 48 (control of the falsification
#                                                  of 2026-12-19; stopped by its process id after 2.5 ms)
#   A  -extension -extSampling cellPoint           the full velocity vector
#   B  -extension -extSampling cellPoint -extNormalOnly   the normal speed only
#
# PRE-REGISTERED READ-OUT (2026-12-25, before the runs).
#   G0 (exact-solution gate, -extensionTest -testVelocity linear): a linear velocity on the quadratic sphere is
#      extended exactly by A and by B: relative L2 error at most 1e-10 serial and on 8 ranks, the same count of
#      band cells, no closest point "not found". FAIL = the implementation is wrong; nothing else is read. The
#      error for the quadratic test velocity is reported (second order expected; no threshold).
#   Controls. P: psi at 2.5 ms is byte-identical to the plain replay of item 43, or the read-out below is equal in
#      all printed digits. Q: J_P2 at 2.5 ms within 5 % of +0.448 (item 48).
#   X1 (the jump; the criterion of item 48 in the same form): |J_P2| at 2.5 ms at most 0.2 of the plain replay's
#      (0.274), and the water-side |dP0| at 25 ms at most 0.2 of 0.0164. FALSIFIED if either ratio exceeds 0.5.
#   X2 (consistency): m2 from the psi crossings within 2 % of |m2(0)| of the plain replay at the 10 write times.
#      X2 is also the check against a pass for the wrong reason: the interpolation averages the interface velocity
#      over about one cell. An arm that fails X2 has changed the motion of the interface, and its X1 is not a pass.
#   C1 (the curvature): the per-cell curvature residual (kappa R about 1, P2, P4; sl_psi_defect_locate.py, key
#      KRES) at 2.5, 5.0, 7.5, 10.0 ms against arm P at the same times. SUPPORTED if at most 0.5 of P at all four
#      times. FALSIFIED if above 1.0 of P at two or more times. Between: no verdict.
#   J  (one velocity per interface point): the mean, over the extend calls until the first write time (2.5 ms), of
#      the printed rms |du_ext| (the difference of the extended velocity between the two cells of the faces that
#      the zero set crosses). My hypothesis of item 48 (the per-cell quadratic is two-valued at the interface) is
#      SUPPORTED if Q has at least 3 times the value of A, FALSIFIED if Q has at most 1.5 times the value of A.
#   PREDICTION: A and B both pass X1 and X2, and |J_P2| of B is not larger than that of A. If A fails X1 and B
#      passes, the tangential part of the velocity (the kink of the shear) matters. If both fail X1, a
#      single-valued extension with this sampling does not remove the jump on the recorded velocity.
#   NOT TESTED HERE: the coupled loop. MEASURED today (item 68, replay RB): a recorded velocity roughens a level
#      set that leaves the level set of the recorded run. C1 can therefore fail in the replay for a reason that the
#      coupled run does not have; a failed C1 with a passed X1 and X2 is reported as such and decides nothing.
#
# ITEM 71 (2026-12-25, supervisor: "yes, repair the closest-point search and repeat the two arms"). RESULT of the
# arms above (STATUS item 70): X1 and C1 falsified, X2 passes, and up to a third of the band cells had no converged
# closest point on their own quadratic, so the arms gave no verdict on the idea. REPAIR: -extFoot interface. The
# closest point of every band cell is on the quadratic of an INTERFACE cell (the one whose centre is nearest to that
# closest point), found by sweeps over the face neighbours. ARMS: P (control, the new binary), A2 = A with -extFoot
# interface, B2 = B with -extFoot interface. One change against A and B: the closest-point search.
# PRE-REGISTERED READ-OUT (2026-12-25, before the runs):
#   G0 as above with GATEFLAGS="-extFoot interface" (1e-10 for the linear velocity, serial and 8 ranks, the same
#      count of band cells, no cell without a closest point).
#   N0 (the instrument): the count of band cells without a closest point (not converged, or outside the trust
#      radius; 1.5 h as first written, 2 h after the gate and before any arm, see STATUS item 71) is ZERO at every
#      extend call. If it is not zero but at most 0.1 % of the band at every
#      call, the arm is read and the share is stated. Above 0.1 %: the arm is not read.
#   X1, X2, C1 in the form above, against arm P.
#   L  (what made the band rough in item 70): the roughness of the layers L3 and L2 of B2 at 2.5 to 10 ms against
#      B (L3: 6.6, 22.7, 25.6, 33.7 e-3 cells; L2: 2.9, 7.8, 17.5, 20.3) and against P (L3: 0.7, 1.7, 2.6, 3.1).
#      If B2 has at most one third of B at three of the four times, the missing closest points made the roughness
#      of B. If B2 has more than two thirds of B at three of the four times, the variation of the interface
#      velocity along the interface makes it (the extension copies it into the band).
#   PREDICTION: N0 holds. A2 and B2 pass X1 and X2. I make no prediction for C1; L decides how its result is read.
#   What falsifies the idea in this replay: N0 holds and X1 has a ratio above 0.5 in B2. A velocity that is
#   constant along the normal, applied to the whole band, then does not remove the jump on the recorded velocity.
#
# Run inside the image from the root of a leia tree with etc/leia-env.sh sourced:
#   REC=<recorded case, absolute> PLAIN=<plain replay case, absolute> [REPLAY=<binary>] \
#       bash workflow/scripts/run_sl_cellpoint_extension_replay.sh gate
#   ... bash workflow/scripts/run_sl_cellpoint_extension_replay.sh arm <name> <stop time in s or 0> [extension flags]
#   ... bash workflow/scripts/run_sl_cellpoint_extension_replay.sh read <name>
#   ... bash workflow/scripts/run_sl_cellpoint_extension_replay.sh stats <name>
set -u
ROOT=$(pwd)
BIN=${REPLAY:-leiaReplaySLAdvection}
S=${REC:-$(ls -d $ROOT/studies/slAmr/qvDropOscN80CellRec/oscillatingDroplet3D_* | head -1)}
P=${PLAIN:-$ROOT/studies/slAmr/qvDropOscN80CellReplay_clean/oscillatingDroplet3D_00000}
WHAT=$1; shift
CEN="(0.003 0.003 0.003)"

if [ "$WHAT" = gate ]; then
    G=$ROOT/studies/slAmr/${GATENAME:-cpExtGate}/oscillatingDroplet3D_00000
    rm -rf "$G"; mkdir -p "$G/0"
    cp -r "$S/constant" "$S/system" "$G/"; cp "$S/0/psi" "$G/0/psi"
    foamDictionary -entry functions -set "{}" "$G/system/controlDict" > /dev/null
    foamDictionary -entry numberOfSubdomains -set 8 "$G/system/decomposeParDict" > /dev/null
    cd "$G" || exit 1
    decomposePar -force > log.decomposePar 2>&1
    for V in linear quadratic; do
        for ARM in "A:" "B:-extNormalOnly"; do
            A=${ARM%%:*}; F=${ARM#*:}
            $BIN -extensionTest -centre "$CEN" -radius 0.001 -extSampling cellPoint $F ${GATEFLAGS:-} \
                -testVelocity $V > log.gate.$A.$V.serial 2>&1
            mpirun --bind-to none -np 8 $BIN -parallel -extensionTest -centre "$CEN" -radius 0.001 \
                -extSampling cellPoint $F ${GATEFLAGS:-} -testVelocity $V > log.gate.$A.$V.parallel 2>&1
            for m in serial parallel; do
                echo "G0 $A $V $m: $(grep -h 'extension UText\|extensionTest' log.gate.$A.$V.$m | tr '\n' ' ')"
            done
        done
    done
    exit 0
fi

NAME=$1; shift
D=$ROOT/studies/slAmr/cpExtReplay_$NAME/oscillatingDroplet3D_00000

if [ "$WHAT" = arm ]; then
    STOP=$1; shift
    rm -rf "$D"; mkdir -p "$D"
    cd "$S" || exit 1
    cp -r constant system case_params.json "$D"/
    for p in $(ls -d processor*); do
        mkdir -p "$D/$p/0"; cp -r "$p/constant" "$D/$p/"; cp "$p/0/psi" "$D/$p/0/psi"
    done
    cd "$D" || exit 1
    foamDictionary -entry functions -set "{}" system/controlDict > /dev/null
    echo "arm $NAME: $BIN -mode clean $* ; record $S" > arm.txt
    mpirun --bind-to none -np "$(ls -d processor* | wc -l)" $BIN -parallel -mode clean "$@" -record "$S" \
        > log.leiaReplaySLAdvection 2>&1 &
    PID=$!
    if [ "$STOP" != 0 ]; then
        # stop this arm's own mpirun (by its process id) after the state of <STOP> is written; 3 h at most
        end=$(( $(date +%s) + 10800 ))
        while kill -0 $PID 2>/dev/null && [ $(date +%s) -lt $end ]; do
            last=$(ls processor0 | grep -E '^0\.[0-9]+$' | sort -g | tail -1)
            [ -n "$last" ] && awk -v a=$last -v b=$STOP 'BEGIN{exit !(a>=b)}' && { sleep 20; kill -TERM $PID; break; }
            sleep 30
        done
    fi
    wait $PID
    echo "replay rc=$?"
    exit 0
fi

if [ "$WHAT" = read ]; then
    cd "$D" || exit 1
    reconstructPar -withZero -fields '(psi)' > log.reconstructPar 2>&1; echo "reconstruct rc=$?"
    cp "$S/leiaSemiLagrangianLevelSetTwoPhaseFoam.csv" "$D/"     # the m2 reference column of gradient_jump_test only
    for c in "$P" "$D"; do
        (cd "$c" && { [ -f 0/C ] || postProcess -func writeCellCentres -time 0 > log.writeCellCentres 2>&1; })
        [ -f "$c/psi_m2.csv" ] && [ "$c" = "$P" ] && continue
        python3 "$ROOT/workflow/scripts/alpha_m2_metric.py" "$c" --field psi --centre 0.003 0.003 0.003 \
            --radius 0.001 --csv-out "$c/psi_m2.csv" > "$c/psi_m2.txt" 2>&1
    done
    python3 "$ROOT/workflow/scripts/gradient_jump_test.py" "$P" "$D" > "$D/gradient_jump_plain_vs_arm.txt" 2>&1
    python3 - "$P/psi_m2.csv" "$D/psi_m2.csv" > "$D/m2_plain_vs_arm.txt" <<'PY'
import csv, sys
a = list(csv.DictReader(open(sys.argv[1]))); b = list(csv.DictReader(open(sys.argv[2])))
a0 = abs(float(a[0]["m2CosCoefficient"])); worst = 0
for ra, rb in zip(a, b):
    d = (float(rb["m2CosCoefficient"]) - float(ra["m2CosCoefficient"]))/a0; worst = max(worst, abs(d))
    print(f"{float(ra['TIME']):.6g} plain {float(ra['m2CosCoefficient']):+.6e} arm {float(rb['m2CosCoefficient']):+.6e} diff/|m2(0)| {d:+.4f}")
print(f"# X2 worst |diff|/|m2(0)| = {worst:.4f} over {min(len(a), len(b))} write times")
PY
    T=$(ls | grep -E '^0\.0(02|05|07|10)' | sort -g | head -4 | tr '\n' ' ')
    python3 "$ROOT/workflow/scripts/sl_psi_defect_locate.py" . $T > psi_defect_locate.txt 2>&1
    # J: the mean of the printed rms |du_ext| over the extend calls until the first write time
    awk '/zero-set faces/ {for (i = 1; i <= NF; ++i) if ($i == "|du_ext|") {s += $(i+1); r += $(i+4); n++}}
         /written/ {exit}
         END {if (n) printf "J mean rms |du_ext| %.6e, mean rms |du| %.6e, over %d extend calls\n", s/n, r/n, n}' \
        log.leiaReplaySLAdvection > ext_jump.txt
    P1=$(ls "$P" | grep -E '^0\.002' | head -1)
    [ -n "$P1" ] && [ -f "$D/$P1/psi" ] && { cmp -s "$P/$P1/psi" "$D/$P1/psi" && echo "psi at $P1: byte-identical to the plain replay" || echo "psi at $P1: differs from the plain replay"; } > cmp_plain.txt
    echo "== $NAME"; cat arm.txt cmp_plain.txt ext_jump.txt m2_plain_vs_arm.txt 2>/dev/null
    sed -E "s/J_mean.*\| P0/| P0/" gradient_jump_plain_vs_arm.txt
    grep -E "^KRES|^ROUGH" psi_defect_locate.txt
    exit 0
fi
if [ "$WHAT" = stats ]; then
    # statistics of the extend calls of the new slot (added with the result, 2026-12-25): the band counts, the
    # count of candidate cells without a converged closest point, and the rms differences per quarter of 886 calls
    L=$D/log.leiaReplaySLAdvection
    echo "== $NAME"
    awk '/UnewExt: [0-9]+ band cells/ {nb += $3; nf += $7; k++; if ($7 > mf) mf = $7;
             if (k==1||k==50||k==100||k==200||k==354||k==708||k==1417||k==2126||k==2835||k==3544) h = h sprintf("  %d: %d / %d\n", k, $3, $7)}
         /UnewExt: sampling/ {for (i = 1; i <= NF; ++i) { if ($i == "found") {lost += $(i+1)} if ($i == "|du_ext|") {j = $(i+1); r = $(i+4); u = $(i+7)} }
              q = int(c/886); J[q] += j; Rw[q] += r; U[q] += u; N[q]++; c++}
         END {printf "calls %d mean band cells %.0f mean not converged %.0f max %d lost %d\n", k, nb/k, nf/k, mf, lost;
              for (q = 0; q < 5; ++q) if (N[q]) printf "  quarter %d: rms |du_ext| %.3e  rms |du| %.3e  rms |u| %.3e  ratio ext/raw %.3f  ext/|u| %.3f\n", q, J[q]/N[q], Rw[q]/N[q], U[q]/N[q], J[q]/Rw[q], J[q]/U[q];
              printf "  step: extended / not converged\n%s", h}' "$L"
    awk '/UnewExt: foot interface/ {k++; for (i = 1; i <= NF; ++i) { if ($i == "sweeps,") {sw += $(i-1); if ($(i-1) > swm) swm = $(i-1)}
              if ($i == "converged,") {nc = $(i-2); if (nc > ncm) ncm = nc; ncs += nc; tr = $(i+1); if (tr > trm) trm = tr; trs += tr}
              if ($i == "mean") {mm += $(i+1)} if ($i == "largest") {if ($(i+1) > mx) mx = $(i+1)} }}
         END {if (k) printf "  foot interface: calls %d, sweeps mean %.1f max %d; not converged: sum %d max %d; outside the trust radius: sum %d max %d; foot to interface-cell centre: mean %.3f h, largest %.3f h\n", k, sw/k, swm, ncs, ncm, trs, trm, mm/k, mx}' "$L"
    exit 0
fi
echo "unknown command $WHAT"; exit 1
