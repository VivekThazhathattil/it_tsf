#!/bin/bash
# usage (repo root): scripts/build_book.sh            full build (4 passes: TOC, question list, refs settle)
#                    FAST=1 scripts/build_book.sh      1 pass, no question list (cached aux keeps TOC/refs from last full build)
#                    FAST=1 ONLY=10,11 scripts/build_book.sh   same, only these chapters retypeset
mkdir -p build
python scripts/make_main.py || exit 1
N=4; [ "$FAST" = 1 ] && N=1
for i in $(seq $N); do pdflatex -interaction=nonstopmode -output-directory=build main.tex >build/main_log.txt 2>&1; [ "$FAST" = 1 ] || cp build/main.qout build/main.qlist; done
grep -E "^!|Output written" build/main_log.txt | head
[ "$FAST" = 1 ] && cp build/main.pdf build/ITTSF_fast.pdf || cp build/main.pdf ITTSF_notes.pdf
