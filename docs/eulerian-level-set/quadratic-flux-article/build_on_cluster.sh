cd $HOME/tex-eul || exit 1; module use /shared/spmodules_2026_01/linux-rhel9-x86_64/Core; T=$(ls -d /shared/spmodules_2026_01/linux-rhel9-x86_64/Core/texlive/* | tail -1); module load texlive/$(basename $T .lua)
M='\pdfmapfile{+lm.map}\pdfmapfile{+cm.map}\pdfmapfile{+cmextra.map}\pdfmapfile{+symbols.map}\input{ms}'; L="pdflatex -jobname=ms -interaction=nonstopmode"
timeout 25 $L "$M" > b.log; timeout 10 bibtex ms > /dev/null; timeout 25 $L "$M" > b.log; timeout 25 $L "$M" > b.log
echo RESULT; grep -aE "Overfull|^!|undefined|Output written" b.log; pdffonts ms.pdf | awk 'NR>2{print $2,$3}' | sort | uniq -c; rm -f pg-*.png; pdftoppm -r 80 -png ms.pdf pg
