# cp_q048 report (Q934..Q957)
DUP Q934 -> ch01:q-kraftconv (converse L<H impossible; contrapositive of E[L]>=H)
DUP Q935 -> ch01 tag 20250102#13 (SCT achievability/converse, no label) and ch01:q-props
DUP Q936 -> ch01:q-props (typical set properties) and ch01 20250102#13
DUP Q937 -> ch01:q-kraft (Kraft-McMillan) with ch01:q-kraftconv
DUP Q938 -> ch02:cp-q801 and ch01:cp-q857 (stationary ergodic, entropy rate)
WROTE Q939 -> ch01:cp-q939
WROTE Q940 -> ch21:cp-q940
WROTE Q941 -> ch01:cp-q941
DUP Q942 -> ch01:cp-q946 (same theorem; correction noted below)
DUP Q943 -> ch05:q182 (source-channel separation)
DUP Q944 -> ch20:diffent (differential entropy vs quantised entropy; Gaussian R(D) covered in rate-distortion chapter)
DUP Q945 -> ch21:huffblock (and ch01 20250116#39, block Huffman)
WROTE Q946 -> ch01:cp-q946
DUP Q947 -> ch01:q-kraftconv
WROTE Q948 -> ch01:cp-q948
DUP Q949 -> ch01:q-kraftconv (equality iff dyadic) / ch01:cp-p330
DUP Q950 -> ch01 20250116#39 and ch01:cp-p329 (the +1 term)
DUP Q951 -> ch01:more-shannon-huffman
WROTE Q952 -> ch21:cp-q952
WROTE Q953 -> ch01:cp-q953
DUP Q954 -> ch01 20250116#39 (block coding, Ber(0.1) numbers) and ch21:huffblock
DUP Q955 -> ch01:cp-q946 / ch01:q-thm
DUP Q956 -> ch01 20250116#34 (Huffman algorithm, example); optimality proof is in the new ch21:cp-q957
WROTE Q957 -> ch21:cp-q957
Counts: WROTE 8 (ch01: 5, ch21: 3), DUP 16, SKIP 0.
Corrections/caveats: Q942 as stated ("any UD code has L<H+1") is false; only L>=H holds for all UD codes, the upper bound is existence (stated in cp-q946). Q952 source Huffman code labels c,d swapped; harmless. Q941: source glossed the non-ergodic case; stated fixed-rate limit = max of mode entropies, variable-length mean = average. All numbers verified in python. Several DUP targets (ch01 #13, #34, #39) have no label, referenced by tag. No figures.
