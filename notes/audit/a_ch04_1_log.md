# a_ch04_1 audit log (ch04_channels_coding.tex, questions 1-50)
Added `\providecommand{\glossa}[2]{#1}` after the first `\end{keybox}`. All numbers recomputed with numpy (two-regime game 0.531/0.278/0.398, Q*=0.438, pi*=0.482; MI values; cascade 0.18/0.320; Gaussian-mean numbers; repetition errors n=3,5,9,23,101; C(1000,100)~2^464; pentagon blocks disjoint; ternary BA C=0.860; converse bounds).
## Substantive errors / inaccuracies (fixed)
- Q48 (#165): converse bound at rate 0.8 was quoted as 0.34; exact value is 1-(0.531+0.001)/0.8=0.335, so 0.33.
- Q21 (#138): "fewer than 1507 samples cannot work / 1507 samples with a good code suffices" overstated an asymptotic statement; rewritten (1507 is the leading-order estimate, finite-blocklength overhead needed).
- Q35 (#152): sentence "capacity is independent of the input law only for ..." conflated the number C with the optimal input law; rewritten.
- Q44 (#161): random energy model / freezing analogy stated as exact; softened (qualitative, from memory).
- Q9 (#125): "extra data are wasted" overstated (n=10 gives 1.29 not 1.73 bit); reworded to the correct upper-bound statement.
- Q34 (#151): example said throwing away the worst two leaves max error 0.001 (true, but the lemma keeps the best half only; three messages already qualify); clarified.
## Per question
1 CLARIFIED (+GLOSS 1: minimax theorem; "PDFs"->"probability tables")
2 OK
3 OK
4 GLOSS+1 (Kuhn--Tucker)
5 OK
6 CLARIFIED (subgrid-model sentence)
7 OK
8 OK
9 FIXED (wasted-data claim)
10 CLARIFIED (synergy sentence, intuition paragraph)
11 OK
12 OK
13 OK
14 OK (gloss one-time pad is in 11 below, see Q11)
15 OK
16 OK
17 OK
18 OK
19 OK
20 OK
21 FIXED (finite-n claim)
22 GLOSS+1 (AEP), CLARIFIED (matrix reference), FIG audit_hamcube
23 OK
24 OK
25 OK
26 OK
27 OK
28 GLOSS+1 (Chernoff information)
29 CLARIFIED ("these two extremes")
30 OK
31 GLOSS+1 (independence number)
32 OK
33 OK
34 FIXED (example), GLOSS+1 (expurgation), FIG audit_expurgation
35 FIXED (input-law sentence)
36 OK
37 OK
38 OK
39 OK
40 GLOSS+1 (strong converse)
41 OK
42 OK
43 CLARIFIED ("cone head" -> noise cloud, points to figure), GLOSS+1 (Fano's inequality)
44 FIXED (REM analogy softened), GLOSS+1 (random energy model)
45 GLOSS+1 (union bound)
46 OK
47 OK
48 FIXED (0.34->0.33), GLOSS+1 (Fano's inequality)
49 OK
50 GLOSS+2 (cut-set bound, superposition coding)
Note: the one-time-pad gloss sits in Q11 (#128) and the vN/Sion gloss in Q1; Q11 is therefore GLOSS+1 and the "OK (gloss...)" remark in Q14 above should read Q11. Q10 and Q11 counts: Q10 CLARIFIED, Q11 CLARIFIED? no - Q11 GLOSS+1 (one-time pad).
## Totals
Errors fixed 6, glosses 14, figures 2 (figures/ch04_audit_hamcube.pdf, figures/ch04_audit_expurgation.pdf; scripts/fig_audit_ch04_hamcube.py, scripts/fig_audit_ch04_expurgation.py).
## Doubtful
- Q30: "feedback does not increase capacity of a DMC (proved in the next chapter)" not checked against ch05.
- Q50 cut-set/decode-forward/Han--Kobayashi statements are standard network-IT results, quoted from memory, not re-derived.
