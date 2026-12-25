#!/bin/bash
#SBATCH -A special00004
#SBATCH -p deflt_short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem-per-cpu=3800
#SBATCH -t 00:20:00
#SBATCH -J wc_pbuild
#SBATCH -o inv-warpedcut/logs/%x.%j.out
#SBATCH -e inv-warpedcut/logs/%x.%j.err
# inv-warpedcut, code task (Addendum C): the patch of cutFaceAdvect.C against OpenFOAM-v2606 for the upstream
# report. (1) makes the patched file from the installed source by three edits, (2) writes the unified diff,
# (3) applies the diff to a fresh copy with patch(1) and compares (round trip), (4) compiles the patched file
# alone into libwcPatchedCutFaceAdvect.so (a check of the patch, loaded with LD_PRELOAD by the job cg_p1, never
# linked by anything). Nothing of OpenFOAM and nothing of leia's libraries is changed.
I=${SLURM_SUBMIT_DIR:?}/inv-warpedcut
module purge; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; module load gcc/11.5.0-z7mc openmpi/4.1.8-6xzv
export WM_NCOMPPROCS=4
source "$HOME/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
. $I/leia/etc/leia-env.sh || exit 1
REL=src/transportModels/geometricVoF/cellCuts/cutFace/cutFaceAdvect.C
D=$I/patchcheck
rm -rf $D; mkdir -p $D/a/$(dirname $REL) $D/b/$(dirname $REL) $D/c/$(dirname $REL) $D/lib/Make
cp $WM_PROJECT_DIR/$REL $D/a/$REL
echo "source $WM_PROJECT_DIR/$REL md5 $(md5sum $D/a/$REL | cut -c1-32) lines $(wc -l < $D/a/$REL)"
python3 - $D/a/$REL $D/b/$REL <<'PY'
import sys
src = open(sys.argv[1]).read().split('\n')
def at(n, text):
    assert src[n - 1] == text, 'line %d is %r, expected %r' % (n, src[n - 1], text)
at(272, '            pTimes_tri[0] = ((fPts_tri[0] - x0) & n0)/Un0;')
at(287, '                const scalar phi_tri = phi*magSf_tri/magSf;')
at(394, '    const labelList order(Foam::sortedOrder(pTimes));')
at(452, '        calcSubFace(face(identity(pTimes.size())), fPts, pTimes, time);')
at(464, '        for (const scalar timeI : order)')
at(465, '        {')
out = []
for i, l in enumerate(src, 1):
    if i == 287:
        out.append('                const scalar phi_tri = phi*magSf_tri/magSfSum;')
    elif i == 452:
        out.append('        const scalarField signedTimes(-sign(Un0)*pTimes);')
        out.append('        calcSubFace(face(identity(pTimes.size())), fPts, signedTimes, time);')
    elif i == 464:
        out.append('        for (const label oI : order)')
    else:
        out.append(l)
    if i == 272:
        out += ['',
                '            // Sum of the triangle area magnitudes (larger than magSf on a',
                '            // non-planar face)',
                '            scalar magSfSum = 0;',
                '            for (label pi = 0; pi < nPoints; ++pi)',
                '            {',
                '                magSfSum +=',
                '                    mag',
                '                    (',
                '                        0.5',
                '                       *(fPts[(pi + 1) % nPoints] - fPts_tri[0])',
                '                       ^(fPts[pi] - fPts_tri[0])',
                '                    );',
                '            }',
                '']
    if i == 465:
        out.append('            const scalar timeI = pTimes[oI];')
open(sys.argv[2], 'w').write('\n'.join(out))
PY
echo "python rc=$?"
cd $D
diff -u a/$REL b/$REL > cutFaceAdvect-v2606.patch; echo "diff rc=$? (1 = files differ)"
echo "hunks $(grep -c '^@@' cutFaceAdvect-v2606.patch) added $(grep -c '^+[^+]' cutFaceAdvect-v2606.patch) removed $(grep -c '^-[^-]' cutFaceAdvect-v2606.patch)"
awk 'length($0) > 81 {print "LONG LINE", NR, length($0)}' b/$REL | head
cp a/$REL c/$REL
(cd c && patch -p1 < ../cutFaceAdvect-v2606.patch); echo "patch rc=$?"
cmp b/$REL c/$REL && echo "ROUNDTRIP equal: the patch applied to the installed source gives the patched file"
cat cutFaceAdvect-v2606.patch
cp b/$REL lib/cutFaceAdvect.C
printf 'cutFaceAdvect.C\n\nLIB = $(FOAM_USER_LIBBIN)/libwcPatchedCutFaceAdvect\n' > lib/Make/files
cat > lib/Make/options <<'OPT'
/* inv-warpedcut: OpenFOAM-v2606 cutFaceAdvect.C with cutFaceAdvect-v2606.patch applied, compiled alone as a
   check of the patch (LD_PRELOAD). Never linked by any application or library. */
EXE_INC = \
    -I$(LIB_SRC)/finiteVolume/lnInclude \
    -I$(LIB_SRC)/meshTools/lnInclude \
    -I$(LIB_SRC)/fileFormats/lnInclude \
    -I$(LIB_SRC)/surfMesh/lnInclude \
    -I$(LIB_SRC)/dynamicMesh/lnInclude \
    -I$(LIB_SRC)/transportModels/geometricVoF/lnInclude

LIB_LIBS = \
    -lOpenFOAM \
    -lfiniteVolume \
    -lmeshTools \
    -lgeometricVoF
OPT
wmake libso lib > $I/logs/wmake_patched.log 2>&1; rc=$?; echo "wmake rc=$rc"; tail -2 $I/logs/wmake_patched.log | cut -c1-200
grep -n -i -E "error|warning" $I/logs/wmake_patched.log | head -20
echo "md5 patched lib $(md5sum $FOAM_USER_LIBBIN/libwcPatchedCutFaceAdvect.so | cut -c1-8) leiaDavof $(md5sum $FOAM_USER_LIBBIN/libleiaDavof.so | cut -c1-8)"
nm -DC $FOAM_USER_LIBBIN/libwcPatchedCutFaceAdvect.so | grep " T " | grep -c "Foam::cutFaceAdvect::"
echo "PBUILD-DONE rc=$rc $(date)"
