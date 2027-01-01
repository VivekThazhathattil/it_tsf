# cp_q052 report (Q1022..Q1046)
DUP Q1022 -> ch04:[20250227#138] (channel coding theorem in words) and [20250227#136] (capacity formula)
DUP Q1023 -> ch04:[20250304#157] (comment on C = max I) and [20250304#156]
DUP Q1024 -> ch04:more2-capdiff (capacity vs rate vs achievable vs mutual information)
DUP Q1025 -> ch05:fig-mip ([20250306#172], BSC capacity)
DUP Q1026 -> ch05:q173 (BEC capacity) and ch05:more5-bscbec (BEC vs BSC)
DUP Q1027 -> ch04:[20250304#160] (state channel coding theorem)
DUP Q1028 -> ch04:[20250305#165] (converse, Pe >= 1 - C/R - 1/(nR)) and ch05:q168
DUP Q1029 -> ch05:[20250325#209] (power constraint makes capacity meaningful)
WROTE Q1030 -> ch04:cp-q1030
DUP Q1031 -> ch21:limit (how far practical codes are from the limit); also ch19:more-ebn0, ch19:q-optical
DUP Q1032 -> ch04:[20250304#160]
DUP Q1033 -> ch04:more2-capdiff
DUP Q1034 -> ch04:[20250305#162] and [20250305#164] (achievability for R<C)
DUP Q1035 -> ch04:[20250305#165] and ch05:q168
DUP Q1036 -> ch04:note-answers-27 and [20250305#162]
DUP Q1037 -> ch05:q170 (joint typicality decoding in the random-coding proof) and ch04:[20250305#162]
DUP Q1038 -> ch04:[20250305#165] (converse via Fano)
DUP Q1039 -> ch05:fig-mip, ch05:q173, ch05:more5-bscbec and AWGN interview question in ch05 (capacities of BSC, BEC, Gaussian)
DUP Q1040 -> ch21:limit, ch21:turbo, ch21:ldpc, ch21:polar
DUP Q1041 -> ch21:limit and ch04 finite-blocklength BSC question (n needed for rate R)
WROTE Q1042 -> ch04:cp-q1042
DUP Q1043 -> ch04:[20250305#162]/#163/#164 (random-coding achievability)
DUP Q1044 -> ch05:q170
DUP Q1045 -> ch04:[20250305#165]
DUP Q1046 -> ch04:note-answers-27 and [20250304#161] (random coding proves existence)
Counts: WROTE 2, DUP 23, SKIP 0. Chapter 04: 2.
Notes: no source errors needing substantive correction; the source's "R>C leads to Pe not -> 0" is the weak converse (as in the answer). Q1025 source says C=1 at p=1 (correct, receiver inverts). Numbers verified in numpy (entropy rate 0.3786 bit by brute force over 2^14 blocks). Some existing chapter questions have no \label; they are cited by their notebook tag. Q1030 (comparison) overlaps in part with ch06 [20250325#235] and ch04:cp-p368, but adds the entropy-rate capacity of Markov additive noise.
