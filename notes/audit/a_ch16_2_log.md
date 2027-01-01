# Audit log a_ch16_2 (ch16, questions 48-93)
Numbers recomputed with numpy/scipy (BPSK entropies, pilot table, uplink budget, SIC Monte Carlo, 3-user BC, cut-set, MIMO Monte Carlo, CRDSA simulation, p552 maximisation, BSC BC table); all agreed except the items below.

## Substantive errors (fixed)
- 65 (iq-2): cut-set gap was wrong. The sum inequality alone gives 1.161 bit at rho=1, but then the single-user inequalities vanish; the cut-set sum rate (same rho in all three) is max_rho min(...) = 0.928 bit (rho~0.31), gap 0.136 bit, not 0.369. For p1=10,p2=4: 2.265 bit (not 2.395). The "individual bounds are the same" claim and the array gain "2, i.e. 3 dB" (equal powers only; 1.90 for 10,4) corrected.
- 81 (p564): corner (1,0.5) described with the wrong decoding order (R1=I(X1;Y|X2) needs user 2 decoded first). Fixed.
- 77 (p552)(c): "sum bound <1 does not exclude (1/2,1/2)" was wrong (sum 1 violates the strict sum bound); replaced by a direct argument plus a compactness remark; numeric maximum 0.467 confirmed.
- 60 (split): corner B/A decoding orders were described backwards. Fixed.
- 52 (threemac): "Y uniform whatever the inputs" was false (only for uniform inputs; H(Y)<=1 in general). Fixed.

## Per question
48 GLOSS+1 (diversity order); numbers OK.
49 GLOSS+1 (Fano); OK.
50 GLOSS+1 (superposition coding), blank line inserted; OK.
51 OK.
52 FIXED (see above).
53 GLOSS+1 (differential entropy); numbers 0.9968/0.9128/1.7063/1.495 confirmed.
54 GLOSS+1 (proportional fairness); OK.
55 GLOSS+1 (pilot symbols), pilot formula flagged "quoted from memory"; table confirmed.
56 OK (blank line inserted).
57 GLOSS+1 (noise figure); all link-budget numbers confirmed.
58 CLARIFIED ("at least P_e1" softened to "about P_e1 or more"); table confirmed by 2e6-symbol simulation.
59 OK (equal-rate point 0.433, alpha, time sharing 0.347, slice numbers confirmed).
60 FIXED (above), CLARIFIED.
61 OK.
62 CLARIFIED (strong user cancels the weak message, the weak user cannot cancel the strong one).
63 CLARIFIED (complex-use convention stated), protocol facts flagged "from memory".
64 OK.
65 FIXED (above).
66 CLARIFIED (MIMO Monte Carlo reading rewritten; numbers 2.5/4.8/8.3/11.6 confirmed).
67 OK.
68 CLARIFIED (0.9993 is a total).
69 FIXED typo (log argument parenthesis).
70 CLARIFIED wording.
71 OK (alpha*=0.35, rates confirmed).
72 GLOSS+1 (2-core); CRDSA table reproduced (0.298, 0.482, 0.53, 0.476, 0.364).
73 OK.
74 OK.
75 CLARIFIED (epsilon-to-zero detail in P_k - epsilon).
76 OK.
77 FIXED (above).
78 OK.
79 OK.
80 OK.
81 FIXED (above), blank line inserted.
82 OK.
83 GLOSS+1 (Mrs. Gerber), FIG ch16_bscbc (script scripts/fig_audit_ch16_bscbc_multmac.py), wording "convex curve" -> concave boundary; table confirmed.
84 FIG ch16_multmac (same script; region requested as sketch); OK.
85 OK.
86 OK.
87 blank line inserted; OK.
88 OK (deterministic BC reading checked by joint entropy).
89 OK.
90 OK.
91 attribution flagged "from memory".
92 CLARIFIED last sentence.
93 OK.
(GLOSS also +1 on jointly typical in 75.)

Totals: 5 substantive errors fixed, 12 glosses (Q48,49,50,53,54,55,57,72,75,83 plus none elsewhere = 10 distinct questions), 2 figures.
