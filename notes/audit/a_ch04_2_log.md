# Audit log a_ch04_2: chapters/ch04_channels_coding.tex, questions 51-100 (by order of \begin{qa}); first = ch04:more-kkt, last = ch04:jq-2
All numbers recomputed with numpy/scipy (throw-away scripts); no qa block, label or tag changed; braces/dollars checked per block.

## Substantive errors / unsupported claims (fixed)
- 58 (sphere): claim "demanding all weight-0.11n patterns costs at least half of the rate" was not supported (GV gives only 0.240 < 0.25, true value between 0.240 and 0.500). Rewritten; the thin-walled-pipe analogy was meaningless, replaced by the 0.9^n volume fraction; last-paragraph sentence about the Hamming bound rewritten.
- 69 (codetable): lower bound for n=1000, k=500 is 4.5e-14, not 3.7e-15 (two places fixed).
- 81 (Answers#4): "uniform distribution is the worst case for the average error" is false; replaced by the correct argument (compress first; maximal error bounds every message law).
- 75 (decoders): bounded-distance decoder does miscorrect (about 0.03 % in re-simulation), table said 0; 0.293 -> 0.292. Explained the 0.295 observed as sampling error.
- 93 (iq-1): the posterior-bisection table (25.3 / 30.5 / 41.4 questions) could not be reproduced; re-simulated with the saved script scripts/audit_ch04_twenty_questions.py (21.2, 27.9, 42.3 +- SE), table and overhead sentences replaced, "ratio tends to 1" removed (not visible in the data).
- 98 (iq-6): van Lint--Tietavainen theorem overstated ("only perfect codes"); now "only possible parameters", flagged from memory.
- Minor numbers: 54 (0.368 -> 0.369 at n=400), 66 (p_e 0.261 -> 0.262, q 0.0836 -> 0.083).

## Per question
51 CLARIFIED (D, P_Y^* defined) GLOSS+2 (KKT, information radius)
52 CLARIFIED (convergence argument attributed, figure caption no longer claims an unproven reason) GLOSS+1 (alternating maximisation)
53 CLARIFIED (concavity sentence, cost function b defined) GLOSS+1 (Lagrangian form)
54 FIXED (0.369) CLARIFIED (Hamming distance) GLOSS+1 (union bound)
55 CLARIFIED (final paragraph was garbled) GLOSS+1 (syndrome decoding)
56 CLARIFIED (last paragraph) GLOSS+1 (strong converse)
57 OK numerically (R0, Rcrit, Er, n values verified) GLOSS+2 (Chernoff tilting, Legendre transform)
58 FIXED (see above) GLOSS+1 (Stirling)
59 OK (checked) GLOSS+1 (achievable)
60 OK numerically; 3-bit quantisation claim flagged "from memory" GLOSS+2 (differential entropy, data-processing inequality)
61 CLARIFIED (overlap sentence was wrong/vague) GLOSS+1 (time-sharing)
62 OK (0.514, 39 %, ten-hop 0.121/0.773 verified) GLOSS+1 (data-processing inequality)
63 OK (verified 1.078, 2.078, 54 %, 69 %, 1.44)
64 OK (all numbers verified incl. 4.005 Mbit/s, tolerable delta 0.0255/0.0169) GLOSS+1 (normal approximation)
65 CLARIFIED (converse step via rate-distortion made explicit) GLOSS+1 (rate-distortion function)
66 FIXED (numbers) CLARIFIED (p_c, p_f, entropies explained, PIV)
67 OK (1.062, 1.174, 1.531, 1.078 verified) GLOSS+1 (common-mode noise)
68 OK (all numbers verified) GLOSS+1 (Jensen)
69 FIXED (see above) CLARIFIED (finite-length heuristic had mixed units) GLOSS+1 (perfect codes)
70 OK (0.519, 0.378, 0.119 verified) GLOSS+1 (outage)
71 CLARIFIED (D defined, 1 defined) ; ternary and failure examples verified vs BA
72 CLARIFIED (ambiguity sentence) ; exhaustive table and P_amb re-verified GLOSS+1 (Fano plane)
73 CLARIFIED (rank argument "at least ... exactly") ; table re-verified exactly GLOSS+1 (rank)
74 OK (0.6214, 0.531, 0.390 verified) GLOSS+1 (Gallager-symmetric)
75 FIXED (see above) GLOSS+1 (typicality decoder)
76 OK (all verified: 0.9128/0.4859/0.2639, sigma 0.979, 1.59 dB) GLOSS+1 (normalised noise level, Eb/N0)
77 OK (exact errors, bounds, R0 values, d=20 ratio 0.215, n=20 average 1.5e-3 verified) GLOSS+1 (Bhattacharyya parameter)
78 OK (repetition numbers, Gallager exponents verified) GLOSS+1 (typical noise patterns)
79 OK (47.0, 49.99, 0.964, 47.2, 52.8 verified) GLOSS+1 (typical set)
80 OK
81 FIXED (see above)
82 OK
83 OK
84 OK (12 messages, 3.58 bit)
85 OK
86 OK
87 OK (0.525, 0.0095, 29.9 kbit/s verified)
88 OK numerically; FIG audit_clouds (packing schematic)
89 OK GLOSS+1 (Markov's inequality)
90 CLARIFIED (D defined); derivative and numbers (0.336, 0.500) verified
91 OK (whole table and sign change at c about 1.38 verified) GLOSS+1 (Toeplitz)
92 OK (pi, 0.8165, 0.996, q*, lag-2 numbers verified) GLOSS+1 (stationary law)
93 FIXED (see above) GLOSS+1 (noiseless feedback)
94 CLARIFIED (zero codeword exception) GLOSS+1 (expurgation)
95 OK (Z-channel example verified) GLOSS+1 (AEP)
96 OK (exact I(X^n;Y)/n for n=1..11 re-computed; n=9,10,11 differ from the text only in the 3rd decimal by rounding) FIG audit_deletion
97 OK (table verified) GLOSS+2 (Plotkin bound, short list / list decoding)
98 FIXED (see above)
99 OK (threshold 0.42944, stalls 0.275/0.327, 0.281 verified) GLOSS+2 (sparse parity-check matrix, bit-to-check message)
100 OK (N=8 values, polarisation fractions, error sums verified) GLOSS+1 (frozen bits)

## Figures added
- figures/ch04_audit_clouds.pdf, scripts/fig_audit_ch04_clouds.py, label ch04:fig-audit-clouds (in 88)
- figures/ch04_audit_deletion.pdf, scripts/fig_audit_ch04_deletion.py, label ch04:fig-audit-deletion (in 96)
## Doubtful / left for the user
- 93: the sim numbers depend on how the question set S is chosen; the new table is from the saved script (24 runs only at N=1e6).
- 52: Csiszar--Tusnady attribution quoted from memory; 58: MRRW bound quoted from memory; 60, 98: flagged from memory.
- Figures of existing questions (e.g. ring, becchain captions) were not regenerated or re-read.
