#!/bin/bash
# usage: scripts/build_chapter.sh N chapters/chNN_name.tex  -> build/chN/chtest.pdf (run from repo root)
N=$1; F=$2; D=build/ch$N; mkdir -p $D
for i in 1 2; do pdflatex -interaction=nonstopmode -halt-on-error -output-directory=$D "\def\CHN{$N}\def\CHFILE{$F}\input{chtest}" >$D/log.txt 2>&1; done
grep -E "^!|^l\.[0-9]+|Overfull \\\\hbox \(([2-9][0-9]|[1-9][0-9]{2,})" $D/log.txt | head -30; grep -c "undefined" $D/log.txt | sed 's/^/undefined-refs-lines: /'; ls -la $D/chtest.pdf
