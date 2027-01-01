# a_ch01_1 audit log (ch01, questions 1-43; ends at the qa tagged 20250116#49)
Numbers recomputed with numpy/scipy (entropies, r(n,eps) table, typical-set sizes/probabilities, Huffman block rates, Stein/NP test, entropy of C/(k ln^2 k)). Added \providecommand{\glossa} after the first \end{keybox}. No figures added (chapter already well illustrated).
## Substantive errors fixed
- Q10: probability of one string with k=30 ones was written 2^-103; correct value 2^-110.3 (30*3.32+70*0.152 bits).
- Q16: "exact optimal set has weight 2^-19.8" was imprecise: 2^-19.8 is the best deterministic threshold set (alpha=0.080); the exactly optimal randomised test at eps=0.1 gives 2^-20.4. Text now says about 2^-20 with both values.
- Q30: Code 1 delay claim ("wait for the next 0", "delayed by up to two symbols") was wrong; the decoder needs only one extra bit of look-ahead. Rewritten.
- Q43: f example -log P(X_1|X_2) is not a sensible function of a one-sided sequence; replaced by indicator X_1=X_2. "1% error" clarified to standard error = 1% of U (800 T_int verified).
- Q18: "generic bound 66.3" was unclear (it uses the 53-bit index, not n(H+delta)); clarified.
## Per question
1 GLOSS+1 (quantised); numbers OK (4.047 bits, 2^H=16.6)
2 OK
3 GLOSS+1 (injective/pigeonhole); counts 4,10,26,68 and ratio 2.618 OK
4 CLARIFIED (error probability stated in words); example OK
5 OK (table 43/55/63/70 verified)
6 OK
7 OK
8 OK (V=0.904, 59.1/55.8 verified)
9 OK (table verified)
10 FIXED (2^-110), CLARIFIED (roughly = on the exponent), GLOSS+1 (law of large numbers)
11 OK
12 GLOSS+1 (Chebyshev); example numbers verified (0.759, 2^52.9, 0.382, 2^47.2)
13 OK (n=1000: error 0.00094, rate 0.556 verified)
14 OK
15 OK (Huffman 0.645, 0.470 verified)
16 FIXED (weight 2^-20 vs 2^-19.8)
17 GLOSS+1 (Neyman-Pearson); note on randomised tests; k*=36, alpha=0.080, beta=2^-19.8 verified
18 CLARIFIED (generic bound)
19 CLARIFIED (TV defined, tails sentence reworded); numbers OK
20 OK
21 OK
22 GLOSS+1 (probability simplex)
23 GLOSS+1 (integral test); C=0.474 and ~4 bits after 1e7 terms verified
24 OK
25 OK
26 OK
27 OK
28 OK
29 OK
30 FIXED (delay)
31 OK
32 OK
33 OK
34 OK (ties, variances 0.16/1.36 verified by hand)
35 GLOSS+1 (dyadic interval); constructions OK
36 OK
37 OK (SFE example verified)
38 OK
39 OK (block rates 0.533, 0.480, 0.470 verified; 0.645)
40 OK
41 OK
42 OK
43 FIXED/CLARIFIED, GLOSS+1 (almost surely)
Doubtful left: figure captions for ch01_classes (k=30 value) and ch01_telegraph (switch counts 23/74) not re-checked against the images.
