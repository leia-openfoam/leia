#!/bin/bash
# The arXiv package of the pre-print "A semi-Lagrangian level-set method with a quadratic
# least-squares fit on cubic meshes" (make arxiv-sl-amr).
#
#   1. builds ms.tex with latexmk into _build/ (the bibliography with bibtex);
#   2. collects the sources into _build/arxiv/ WITH their relative paths: every *.tex of this
#      folder (ms, macros, authors, abstract, sec_*, fig_*), data/tables/*.tex, every CSV that
#      a source file names (the pgfplots figures read data/tables/*.csv), every graphic that a
#      source file includes (from data/figures/, the \graphicspath of ms.tex), and ms.bbl of
#      the build (arXiv does not run bibtex on a .bib file). arXiv publishes the sources, so
#      every line that is only a comment is removed from the copies (working notes, RESULT-TODO
#      markers, file paths); KEEP_COMMENTS=1 keeps them. A comment at the end of a line stays,
#      because it can control the spacing; a file with a verbatim or a listing is not touched;
#   3. writes _build/sl-amr-preprint-arxiv.tar.gz with the files at the top level of the
#      archive, as arXiv expects;
#   4. unpacks the archive into a clean temporary folder and compiles it there with pdflatex
#      alone, three passes (what arXiv runs), and reports pages, undefined references and
#      citations;
#   5. prints the checklist and writes it to _build/arxiv-CHECKLIST.md.
#
# The tables are NOT regenerated here: the package takes data/tables as it is. Regenerate
# them first with  python3 workflow/scripts/make_sl_amr_tables.py  (from the repository root),
# or run this script with REGENERATE_TABLES=1 if studies/slAmr is present.
# Nothing is submitted here.
set -e
cd "$(dirname "$0")"
HERE=$(pwd)
REPO=$(cd ../../.. && pwd)
NAME=sl-amr-preprint-arxiv
mkdir -p _build

if [ "${REGENERATE_TABLES:-0}" = "1" ]; then
  ( cd "$REPO" && python3 workflow/scripts/make_sl_amr_tables.py ) > _build/make_tables.log 2>&1 \
    || { echo "table generation failed, see $HERE/_build/make_tables.log"; exit 1; }
fi

# 1. the build
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=_build ms.tex > _build/latexmk.log 2>&1 \
  || { echo "build failed, see $HERE/_build/latexmk.log and $HERE/_build/ms.log"; exit 1; }
# bibtex with -outdir can leave the .bbl next to ms.tex (or not find refs.bib); take the
# bibliography of the regular build then, or run bibtex in the build folder.
[ -f _build/ms.bbl ] || { [ -f ms.bbl ] && cp ms.bbl _build/ms.bbl; }
[ -f _build/ms.bbl ] || ( cd _build && BIBINPUTS=..: BSTINPUTS=..: bibtex ms > bibtex.log 2>&1 )
[ -f _build/ms.bbl ] || { echo "no _build/ms.bbl: the build did not run bibtex (no \\cite in the text yet?)"; }

# 2. the sources, with their relative paths
OUT=_build/arxiv
rm -rf "$OUT"
mkdir -p "$OUT/data/tables"
cp ./*.tex "$OUT"/
[ -f _build/ms.bbl ] && cp _build/ms.bbl "$OUT"/
ls data/tables/*.tex > /dev/null 2>&1 && cp data/tables/*.tex "$OUT/data/tables/"
if [ "${KEEP_COMMENTS:-0}" != "1" ]; then
  for f in "$OUT"/*.tex "$OUT"/data/tables/*.tex; do
    [ -f "$f" ] || continue
    grep -q 'verbatim\|lstlisting' "$f" && continue
    sed -i '/^[[:space:]]*%/d' "$f"
  done
fi
MISSING=""
# every CSV a source file names (pgfplots: \addplot table {data/tables/x.csv}, \pgfplotstableread)
for f in $(cat ./*.tex data/tables/*.tex 2> /dev/null | grep -v '^[[:space:]]*%' \
           | grep -o '[A-Za-z0-9_./-]*\.csv' | sort -u); do
  if [ -f "$f" ]; then
    mkdir -p "$OUT/$(dirname "$f")"; cp "$f" "$OUT/$f"
  else
    MISSING="$MISSING $f"
  fi
done
# every included graphic, searched as written and under data/figures/ (the \graphicspath)
for g in $(cat ./*.tex | grep -v '^[[:space:]]*%' \
           | grep -o '\\includegraphics\(\[[^]]*\]\)\?{[^}]*}' | sed 's/.*{//; s/}//' | sort -u); do
  found=0
  for base in "$g" "data/figures/$g"; do
    for ext in "" .pdf .png .jpg .jpeg; do
      if [ -f "$base$ext" ]; then
        mkdir -p "$OUT/$(dirname "$base$ext")"; cp "$base$ext" "$OUT/$base$ext"; found=1; break 2
      fi
    done
  done
  [ $found -eq 1 ] || MISSING="$MISSING $g"
done

# 3. the archive: the files at its top level
( cd "$OUT" && tar czf "../$NAME.tar.gz" . )

# 4. the test: a clean folder, the archive alone, pdflatex three times
TMP=$(mktemp -d)
tar xzf "_build/$NAME.tar.gz" -C "$TMP"
if ( cd "$TMP" && pdflatex -interaction=nonstopmode ms.tex > c1.log 2>&1 \
       && pdflatex -interaction=nonstopmode ms.tex > c2.log 2>&1 \
       && pdflatex -interaction=nonstopmode ms.tex > c3.log 2>&1 ); then
  NPAGES=$(pdfinfo "$TMP/ms.pdf" 2> /dev/null | awk '/^Pages/{print $2}')
  NUNDEF=$(grep -c 'LaTeX Warning: \(Reference\|Citation\).*undefined' "$TMP/ms.log" || true)
  TEST="compiles from the archive alone: ${NPAGES:-?} pages, $NUNDEF undefined references or citations"
  cp "$TMP/ms.pdf" "_build/$NAME-test.pdf"
  rm -rf "$TMP"
  STATUS=0
else
  TEST="DOES NOT COMPILE from the archive alone, see the logs in $TMP"
  STATUS=1
fi

# 5. the checklist
PAGES=$(pdfinfo _build/ms.pdf 2> /dev/null | awk '/^Pages/{print $2}')
if [ -f abstract.tex ]; then
  ABS=$(grep -v '^[[:space:]]*%' abstract.tex | tr -s '[:space:]' ' ' | wc -c)
else
  ABS="abstract.tex does not exist; 0"
fi
TODO=$(cat ./*.tex | grep -c '^[[:space:]]*%[[:space:]]*\(RESULT-TODO\|CITE-TODO\|CHECK\)' || true)
SKIPPED=""
for f in $(grep -o '\\inputifexists{[^}]*}' ms.tex | sed 's/.*{//; s/}//'); do
  [ -f "$f" ] || SKIPPED="$SKIPPED $f"
done
for f in $(cat ./*.tex | grep -v '^[[:space:]]*%' | grep -o '\\tableifexists{[^}]*}' | sed 's/.*{//; s/}//'); do
  [ -f "$f" ] || SKIPPED="$SKIPPED $f"
done
if [ "${KEEP_COMMENTS:-0}" = "1" ]; then
  COMMENTS="KEEP_COMMENTS=1: the comment lines are IN the package."
else
  COMMENTS="The comment-only lines were removed from the package ($(cat "$OUT"/*.tex "$OUT"/data/tables/*.tex 2> /dev/null | grep -c '^[[:space:]]*%' || true) left); comments at the end of a line remain, read them."
fi
COMMIT=$(cd "$REPO" && git rev-parse --short HEAD 2> /dev/null || echo unknown)
cat > _build/arxiv-CHECKLIST.md <<EOF
# arXiv submission checklist (sl-amr pre-print), generated $(date -I)

- Package: _build/$NAME.tar.gz ($(ls -R "$OUT" | grep -c '\.') files): ms.tex, ms.bbl (pre-built bibliography), macros, authors, abstract, sec_*.tex, fig_*.tex, data/tables/*.tex and the CSV files of the pgfplots figures, with the relative paths of the repository. $TEST.
- Build in the repository: latexmk, pdflatex + bibtex; ${PAGES:-?} pages (_build/ms.pdf).
- Sections or tables that do not exist yet and are skipped by the manuscript:${SKIPPED:- none}.
- CSV files or graphics that a source names and that do not exist (an input guarded by \\IfFileExists is skipped by the manuscript; anything else is an error):${MISSING:- none}.
- Open markers in the sources of the repository (comment lines that start with RESULT-TODO, CITE-TODO or CHECK): $TODO. They must be zero before the submission.
- Comments: arXiv publishes the sources. $COMMENTS
- Abstract: $ABS characters with macros. The METADATA abstract of arXiv is limited to 1920 characters, plain text.
- Tables: generated by workflow/scripts/make_sl_amr_tables.py from studies/slAmr; in the repository, the first line of every table body names its studies and commits.
- Repository commit of this package: $COMMIT (tag it before the submission, so that the citation of the repository is stable).
- NOT SUBMITTED. The author submits after reading the PDF.
EOF
echo "package: $HERE/_build/$NAME.tar.gz; ${PAGES:-?} pages; $TEST"
cat _build/arxiv-CHECKLIST.md
exit $STATUS
