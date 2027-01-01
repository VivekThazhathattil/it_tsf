# a_ch01_2 audit log: ch01_source_coding.tex, questions 44-86 (order of \begin{qa})

## Substantive errors fixed
- Q55 (canonical codes): Kraft sum for lengths (2,2,3) was stated as 7/8; correct value is 1/4+1/4+1/8 = 5/8.
- Q68 (bit-plane): counting argument said fraction 2^{-k} (and "<0.1%" for k=10); correct is 2^{1-k} (<0.2%), strings of length at most N-k (consistent with Q83 and Q76).
- Q59 (Chernoff): sample sizes for non-typicality <= 1e-3 recomputed: exact n>=258 (was 260), Chernoff n>=367 (was 370).
- Q51: bimodal H_Delta=1.96 holds only with bins centred on the peaks (2.10 if an edge sits on a peak); stated.
- Q82: "equals H(q_t|q_{t-1})" softened to approximately (quantised AR(1) is not exactly Markov); "Delta << 0.31" softened.
- Q69: tail contributions to H recomputed: about 8% (Gaussian) and 10% (t3) instead of 7.8%/9.5%.
- Q52: scatter at N=1193 recomputed (0.038), written as "about 0.04".

## Per question
44 OK + GLOSS+1 (Kolmogorov-Sinai entropy rate)
45 OK (numbers rechecked)
46 CLARIFIED (replaced muddled "hierarchy" sentence by three levels a/b/c) + GLOSS+1 (sandwich argument)
47 CLARIFIED (the single sequence 0^n vs the other 2^n-1)
48 OK (H(X^10)=5.994 verified) + GLOSS+1 (failure of strong converse)
49 OK (Bayes numbers verified)
50 OK
51 FIXED (bin alignment of bimodal entropy)
52 FIXED (scatter figure); bias numbers verified by simulation
53 OK (all numbers verified: 0.759, 0.927, 2^55.5, 0.132)
54 OK (Bernoulli and Gaussian losses verified)
55 FIXED (Kraft sum 5/8) + FIG ch01_canonical_intervals
56 OK
57 OK (m, rates, ratios verified for p=0.1, 0.01, 0.001; 1% / 3% claims verified)
58 OK + GLOSS+1 (Laplace's method); numbers verified
59 FIXED (n thresholds, 22600/258=88) + GLOSS+1 (moment generating function)
60 OK (HMM conditional entropies 0.8486, 0.5932, 0.5724, 0.5698, 0.56946 verified exactly) + GLOSS+1 (hidden Markov process)
61 CLARIFIED (Huffman vs Shannon lengths sentence); block excesses verified
62 FIXED (dangling "Q1 of this section" -> \qref); minimal-set numbers verified
63 OK (stretched-exponential entropy 1.432, flatness 25.2, bin 1.87 verified)
64 OK (all numbers, pair Huffman 4.1260 verified)
65 OK (3838380, 373585604, tail probabilities verified)
66 CLARIFIED (information defined as mutual information I(d;m))
67 OK (intervals, bits, 141/512 verified by hand)
68 FIXED (counting fraction)
69 FIXED (percentages); table and entropies/spreads verified (6.047, 5.767, 1.02, 1.55)
70 OK (block redundancies 0.531, 0.176, 0.064, 0.024, 0.011, 0.0012, 0.0053, 0.0068 verified); Gallager bound quoted from memory, flagged as such in the text already
71 OK
72 OK + GLOSS+1 (Krichevsky-Trofimov); table of one simulated record NOT re-run (left as is)
73 OK (suffix-free argument and delay law checked by hand)
74 OK (verified with lgamma)
75 OK (rates verified, k=2..14; Huffman-block rates verified) + FIG ch01_tunstall_tree
76 CLARIFIED ("both students" -> both observations, the slip identified)
77 OK (544.0, 257.0, 0.678, block values verified)
78 CLARIFIED (the maximum has smaller entropy because peaked; "coarser summary" was misleading); numbers verified
79 OK (all Renyi entropies and Campbell table verified) + GLOSS+1 (Holder)
80 OK (table verified exactly)
81 OK (table verified)
82 FIXED (see above)
83 OK
84 OK (KL values 0.208, 0.415 verified by hand)
85 OK + GLOSS+1 (Kolmogorov 0-1 law)
86 OK

## Totals
Errors fixed: 4 real (Q55, Q68, Q59, Q51), plus 3 softenings/rounding (Q52, Q69, Q82). Glosses: 9 new. Figures: 2 (scripts/fig_audit_ch01_codes2.py). Not re-run: zlib/LZ experiment tables (Q72, Q76, Q83), PIV Monte Carlo (Q66), bit-plane entropies (Q68).
