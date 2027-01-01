# a_ch01_3: ch01, questions 87-129 (note-20240927-12 ... cp-p224)

## Substantive errors / weaknesses found (fixed)
- Q98 (lec-p2-2): hierarchy "singular ⊃ non-singular" was wrong (singular codes are outside the non-singular class); fixed to "all codes ⊃ non-singular ⊃ UD ⊃ prefix-free". Muddled remark about code (b) replaced by the counter-example {0,01,10}.
- Q106 (pp-24): part (b) example used complementary sets {1,4},{2,3} (the same question), so it showed nothing; replaced by two different sets with alpha=0.7 ({1,2} vs {1,3,4}), same information, different residual uncertainty (numbers checked).
- Q111 (iq-5): tie rules A/B were described ambiguously (rule A as stated did not give lengths 2,2,2,3,3); rewritten as explicit merge sequences, verified lengths, variances 0.16/1.36, L=2.2.
- Q91 (note-18): Markov example formula E X_n=0.25+0.75*0.6^n assumed start at X_0=1 while talking about X_1; made explicit.
- Q97 (answers-21): "r=0 error 1-p_max strictly below 1" contradicted the point of eps=1; clarified; stray reference to "the remark" about R(D) rewritten. Table recomputed exactly (all numbers confirmed).
- Q89 (note-15): "differs from the invariant set T^{-1}A_1" was wrong (T^{-1}A_1 is not itself invariant); corrected to differ by null set from every T^{-k}A_1 and hence from A_2.
- Q100 (lec-p2-10): confusing H=infinity sentence rewritten.
- Q125 (jq-10): application paragraph logic ("geometric has max entropy, so...") and "same constant as particle positions" fixed.
- Q115 (iq-9): circular "unreachable" sentence fixed.
- Q110 (iq-4): "compare with merge sort" was answered only with n log2 n; added true merge-sort worst case (25 for n=10, 573 for n=100).

## Per question (order of \begin{qa} in ch01)
87 (note-20240927-12): GLOSS+1 (limsup). Numbers checked.
88 (-14): GLOSS+1 (ergodic). OK.
89 (-15): FIXED (invariant-modulo-null wording), GLOSS+1.
90 (-16): FIXED (countable union over N for Pr(B)=0).
91 (-18): FIXED (X_0=1 start explicit; numbers 0.7, 0.308, 0.2545 checked).
92 (-19): GLOSS+2 (sigma-algebra, preimages). Example checked.
93 (-20): CLARIFIED (example (a)/(b) closing sentence), GLOSS+1 (tower property).
94 (-21): OK.
95 (-22): OK.
96 (20241227-2): GLOSS+1 (rate-distortion). Numbers checked (1.75, 12.5%, 31%).
97 (answers-21): FIXED, CLARIFIED (see above); table recomputed.
98 (lec-p2-2): FIXED (hierarchy), GLOSS+1 (dangling suffixes). Kraft sums, S-P sets checked.
99 (lec-p2-7): OK (all numbers recomputed: H=1.8464, L=1.9, Shannon 2.4).
100 (lec-p2-10): CLARIFIED, GLOSS+1 (complete code). Gamma partial sum checked.
101 (lec-p2-12): GLOSS+1 (dyadic). Table values recomputed (H, L, fraction of ones, H/L).
102 (lec-p2-13): CLARIFIED (CDF as uniformiser), FIG sfe_intervals (figures/ch01_sfe_intervals.pdf, scripts/fig_audit_ch01_sfe.py). Example numbers checked.
103 (pp-1): OK.
104 (pp-2): OK (numbers checked).
105 (pp-3): OK (H=h_b(p)/p, Huffman 2.800 for p=1/3 recomputed; p>=1/2 sequential optimal confirmed).
106 (pp-24): FIXED (part b example).
107 (iq-1): OK (H(S)=3.274 checked).
108 (iq-2): OK (records k=1,3,5,17,29,41 recomputed).
109 (iq-3): OK (counting argument for 12/13/14 coins re-derived by hand).
110 (iq-4): FIXED/CLARIFIED (merge sort), GLOSS+1 (decision tree). Table values and Stirling checked; S(12)=30 left flagged "from literature".
111 (iq-5): FIXED (tie rules), FIG huff_tiebreak (figures/ch01_huff_tiebreak.pdf, scripts/fig_audit_ch01_hufftie.py).
112 (iq-6): OK (H_3=1.493, L=1.6, 1.95 checked).
113 (iq-7): GLOSS+1 (conditioning reduces entropy), CLARIFIED. Example numbers checked.
114 (iq-8): OK (grouping check 1.4591 verified).
115 (iq-9): FIXED (sentence), GLOSS+1 (52!). Numbers checked.
116 (jq-1): GLOSS+1 (entropy rate). Parse and pointer pairs verified. Simulation numbers not recomputed.
117 (jq-2): OK (interval [0.776830,0.781134), width, 54.3 bits checked).
118 (jq-3): CLARIFIED (Elias robustness claim flagged "quoted from memory"). Gamma/delta table and lengths checked.
119 (jq-4): OK (Huffman L=2.70, H=2.666, canonical table checked).
120 (jq-5): GLOSS+1 (plug-in estimate), 4.755. Measurement numbers on the book's own text not recomputed (bias estimate 0.31 checked).
121 (jq-6): GLOSS+1 (move-to-front). BANANA BWT and MTF output checked.
122 (jq-7): GLOSS+1. rANS example (states 1,1,15,24,101,161, decoding) re-run by hand; entropy 1.1568 checked.
123 (jq-8): GLOSS+1 (branching factor). Perplexities 17.3, 10.0, 5.9, 4.2, 4.1 checked.
124 (jq-9): GLOSS+1 (two-part code). Table totals checked (rounding 926.6/926.7 only).
125 (jq-10): GLOSS+1 (maximum entropy), FIXED application paragraph. Numbers checked.
126 (jq-11): GLOSS+1 (XOR). OK.
127 (jq-12): GLOSS+1 (rejection). Rejection and Knuth-Yao numbers checked.
128 (jq-13): OK (C values and 2.625 vs 2.52 checked).
129 (cp-p224): OK.

Totals: figures 2, glosses 24 (autonomous, \glossa), errors/weaknesses fixed 10.
