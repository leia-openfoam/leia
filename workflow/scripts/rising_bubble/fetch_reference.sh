#!/bin/bash
# The published data of the rising-bubble benchmark (STATUS.md 11.49 item 90). They are NOT in this repository: the
# providers give no licence for redistribution (Bonn: "we make our data available on this website", please cite the paper;
# L. Gamet's case files: CC BY-NC-SA on the OpenFOAM wiki, no licence in the GitHub repository; Dortmund: copyright).
#
#   fetch_reference.sh <folder>      downloads, checks the sha256, unpacks; needs curl, python3, tar
#
#   adelsberger/  3D test cases 1 and 2, no-slip walls: DROPS, NaSt3DGPF, OpenFOAM (interFoam). Adelsberger, Esser, Griebel,
#                 Gross, Klitz, Ruettgers, WCCM XI 2014, IGPM report 393.
#   gamet/        case 2 in 2D and 3D, slip side walls: interFlow (plicRDF, RDF curvature), interIsoFoam, interFoam, N = 20
#                 to 320; and the two case archives. L. Gamet, IFP Energies nouvelles; the runs belong to the validation of
#                 Gamet, Scala, Roenby, Scheufler, Pierson, Computers & Fluids 213, 104722, 2020.
#   featflow/     2D test cases 1 and 2, MooNMD (group 3): Hysing et al., Int. J. Numer. Meth. Fluids 60, 1259-1288, 2009.
set -eu
D=${1:?folder}; mkdir -p "$D"/{adelsberger,gamet,featflow}; cd "$D"
get() { # sha256 file url
    [ -f "$2" ] || curl -fsSL --max-time 600 -o "$2" "$3"
    echo "$1  $2" | sha256sum -c -
}
B=https://archive.ins.uni-bonn.de/wissrech.ins.uni-bonn.de/research/projects/risingbubblebenchmark
while read -r s f; do get "$s" "adelsberger/$f" "$B/$f"; done <<'L'
db617631d966df349549b729c44c216f6ae056f15c37171231de9e709c7f6842 TC1_centerOfMass.zip
ee6f94eb4b4b74ab0c96056ba50fa9e5161be1ec2caf86a436bb17702ae130a2 TC1_diameter.zip
37cb998a692dccd0440d00fa3dc991f083e9258f2b4e02377f76a632d9585a68 TC1_riseVelocity.zip
5053a0dfe2ca818ea4dde178e5da55b4488a8c4d70801f71ba7d34a287a99123 TC1_sphericity.zip
2852d7b1bb7357623f03fbe5f8711f30449623cda84c300fcaf1489d73347a73 TC2_centerOfMass.zip
ff074b446d0812a4d2f511ffd9af48838bca47b930a22cd3e80e2a72dfa2325a TC2_diameter.zip
aa64d06fecd3fa4670e05975257cfd9f9171524347986da494fd7fea1b6842fc TC2_riseVelocity.zip
83ea4c34c7927bee3eb70253e4f1483cdc9528bac7b9bd29f218c6760d2d1736 TC2_sphericity.zip
L
B=https://raw.githubusercontent.com/jnmlujnmlu/OpenFOAMTeaching/master/LionelGamet
while read -r s f; do get "$s" "gamet/$f" "$B/$f"; done <<'L'
cffea9aab113963b253cb65765b59c9c5df5e906999fdd8587e3f12e0d7f54d0 HysingBenchmark_Results.tar.gz
1a5099baf2e127d093d1f2abd491bc357b49147169d2952c1110ef7d4a0264e6 HysingBenchmark_3D_wikitut.zip
503a5cdd366b9062c65b9ac686781045b3e63d5c8415e2ad40d18dc15edf38ad HysingBenchmark_2D_wikitut.zip
L
B=https://wwwold.mathematik.tu-dortmund.de/~featflow/media/bubble
while read -r s f; do get "$s" "featflow/$(basename "$f")" "$B/$f"; done <<'L'
b738b47f3f426bf05f75c7af55125e0bf9074e8bd05f9865d0231ec6fe349c12 quantities/c1g3l4.txt
3d840a5406bd3362bff608812adb775a2c33fba0e721a490e1d9d5cb97c56d1f quantities/c2g3l4.txt
973a74e58202a6e8070adebccb9433219a7f1f1680462d3a5c9d717554582ff6 shapes/c1g3l4s.txt
41bcd7edeb82a1e6427523a28ec42e642880ebe497a3f81512cc3bd38aba5cd1 shapes/c2g3l4s.txt
L
python3 -I - <<'P'
import glob, os, zipfile
for z in glob.glob("adelsberger/*.zip") + glob.glob("gamet/*.zip"):
    zipfile.ZipFile(z).extractall(os.path.dirname(z))
P
tar xzf gamet/HysingBenchmark_Results.tar.gz -C gamet
echo "reference data complete in $D"
