# Task: figure QA for the website's new figures
The site shows figures/chNN_more*_*.pdf (converted to SVG) inside answers. Many were never viewed after their last edit. Audit ALL figures matching your assigned chapter prefixes (glob figures/chNN_more*.pdf).
## Procedure
1. Render each PDF to PNG at about 70 dpi (pdftocairo -png -r 70 -singlefile) into a temp dir under the system temp (NOT the repo). Build contact sheets (PIL: 6-8 figures per sheet, each with its filename caption) and view them; then open individually any figure that looks suspicious at 110 dpi.
2. Check each for: clipped or overlapping axis labels/tick labels/legend entries, legends covering data, empty/flat plots, NaN gaps, wrong units, unreadable tiny fonts, curves that contradict the caption in the chapter (read the \caption and the text that cites it: grep the figure name in the chapter), JFM style (colours k,r,b,c,m,g, distinct line styles, no titles, labelled axes with units).
3. Fix problems in the generating script (scripts/figNN_more*_*.py; find it with grep -l 'chNN_more..._name' scripts/*.py), re-run ONLY that script (some scripts regenerate several figures; that is fine; scripts that take minutes: run in background and wait; caches go to the system temp dir, never into the repo). If a fix changes numbers quoted in the text or caption, update the text with an exact-string replacement and log it in notes/corrections_chNN.md. Prefer fixing labels/limits/legend placement (use tight_layout or constrained layout and `loc` choices) over changing data.
4. Re-render and re-view every figure you changed.
## Rules
- Do not add or delete questions, do not touch other text. Do not run web/ scripts or git or the book build. Do not delete figure files. Do not touch chapters not assigned to you.
- Final report (max 5 lines): number of figures viewed, number fixed (names), anything left broken or doubtful.
