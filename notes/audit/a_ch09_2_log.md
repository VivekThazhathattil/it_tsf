# a_ch09_2 log: chapters/ch09_problems_ii.tex, questions 27-51

## Substantive errors found (all fixed)
- Q42 (IQ09#1): the claim that the 56k upstream path "still had two analogue-to-digital conversions" was wrong; it has one (at the exchange). Fixed. "3 dB adds half a bit per use" was wrong for the B log2 formula; it is one bit/s per Hz. Fixed. "V.34 standard" at 33.6 kbit/s flagged as quoted from memory.
- Q31 (10.3): the example called absolute differences "errors" next to a mean-SQUARE error of 0.3634 (confusing: 0.70 vs squared 0.49). Now says "absolute error". Entropy-coding gap statement (1.53 dB) now correctly attributed to entropy coding and flagged as quoted from memory.
- Q51 (JQ09#4): "same as the 6 dB-per-bit rule" was inaccurate for m active channels (6.02/m dB per bit); corrected.
- Q43 (IQ09#2): "Gaussian channel the cheapest to use" is wrong/misleading (Gaussian noise is the worst case); intuition rewritten (matched test channel).
- Q29 (10.1): "every extra bit buys a strict decrease of distortion" had the direction muddled; rewritten (and d(x,x)=0 assumption stated). Q34 (10.6): "consistent with 10.1" noted that d is infinite there.
- Q49 (JQ09#2): one Monte-Carlo value changed 0.794 -> 0.796 (+-0.002), recomputed. Q40 (PP#8): strictness proof of C2<2C1 was incomplete (maximiser argument added).
- All other numbers recomputed (numpy/scipy) and confirmed: 9.9, 9.10, 10.2-10.10 examples, LEC-p10#4, PP#8 ratios, PP#15 thresholds, IQ09#1-6 tables, JQ09#1 (d,k) capacities and the n=200 count (0.5324), JQ09#2 entropy rates, JQ09#3, JQ09#4 table and equal split (18.57).

## Per question
27 (9.9) FIXED P>0 caveat; CLARIFIED; GLOSS+2 (continuous variable has no atoms / atom)
28 (9.10) CLARIFIED (h_b defined); GLOSS+1 (posterior)
29 (10.1) FIXED consequence sentence, d(x,x)=0 stated
30 (10.2) OK; GLOSS+1 (jointly convex)
31 (10.3) FIXED (abs error wording, entropy-coding statement); GLOSS+1 (dB)
32 (10.4) OK (example iteration recomputed); GLOSS+1 (log-concave)
33 (10.5) CLARIFIED ("Use" paragraph made schematic/hedged)
34 (10.6) CLARIFIED; GLOSS+1 (backward channel)
35 (10.7) CLARIFIED (D_0 defined)
36 (10.8) OK; GLOSS+1 (Fano)
37 (10.9) CLARIFIED (erasure freedom sentence, why q near 1/2)
38 (10.10) CLARIFIED (relative entropy not a distance, q/p notation, beta); GLOSS+2 (relative entropy, tilted law)
39 (LEC-p10#4) CLARIFIED (caption); GLOSS+2 (confusability graph, zero-error capacity)
40 (PP#8) FIXED (strictness proof completed); CLARIFIED; GLOSS+1
41 (PP15) CLARIFIED (p>1/2, slip sentence removed); GLOSS+1 (separation theorem)
42 (IQ1) FIXED (see above); GLOSS+1 (SNR/dB)
43 (IQ2) FIXED (intuition); GLOSS+1 (linear MMSE)
44 (IQ3) CLARIFIED; GLOSS+1 (differential entropy)
45 (IQ4) CLARIFIED (gap stated); FIG ch09_audit_bscbec (scripts/fig_audit_ch09_bscbec.py)
46 (IQ5) CLARIFIED (Q defined); GLOSS+2 (DPI, hard decision); FIG ch09_audit_bpsk (scripts/fig_audit_ch09_bpsk.py)
47 (IQ6) OK
48 (JQ1) CLARIFIED (count definition); GLOSS+1 (transfer matrix)
49 (JQ2) FIXED (0.796); GLOSS+1 (interleaver)
50 (JQ3) CLARIFIED (sum channel, cascade defined); GLOSS+1 (subadditivity)
51 (JQ4) FIXED (6/m dB); GLOSS+1 (water-filling); FIG ch09_audit_wf (scripts/fig_audit_ch09_wf.py)

Totals: 26 glossa (whole file; all mine, none pre-existing in range), 3 figures, ~9 fixes.
Doubtful: V.34/56k modem historical details are from memory; the log-concave uniqueness of Lloyd-Max and the 1.53 dB high-rate gap are known results quoted from memory.
