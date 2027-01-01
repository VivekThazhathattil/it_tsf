# a_ch05_3 audit log (ch05, questions 81-119)
Numbers recomputed with numpy/scipy (EPI table, burst rates, Costa R(alpha), PAM mutual information and SNR targets, pilot-rate table, hard-decision capacity, Blahut-Arimoto runs, cost-constrained BSC, Fano inversions, strong-converse bound, BEC finite-blocklength, correlated-noise feedback with and without feedback, Gaussian dispersion example). All tabulated values reproduced except the one noted below.

## Substantive errors / doubtful claims (fixed)
- 91: "optimal input unique ONLY if rows linearly independent" is false as stated (dependent rows only make non-uniqueness possible); reworded to "guaranteed unique when independent".
- 115: undefined symbols U, V in the converse chain R(D) <= I(U;V) ...; rewritten with S^n, \hat S^n, X^n, Y^n and the three steps named.
- 85: "BPSK/Shannon ratio 0.9999998 at -20 dB" not reproduced (numerics give ~0.99999); replaced by "above 0.9999".
- 82: "a doubling of power adds only half a bit" is per real use, but the question is in bit/s/Hz (adds 1 bit/s/Hz); fixed.
- 84: "direct subtraction X=U-S" mislabelled (U=X+alpha S); now "direct cancellation X=-S".
- 92: "bound attained only if optimal output law of 1 is optimal input of 2 and ..." was vague/overstated; replaced by a clear equality condition (other stage noiseless/invertible).
- 93: pitfall (iii) badly worded, (iv) "sublinear when some P_X=0" asserted without proof; reworded and flagged "quoted from memory".
- 95: "cannot be attained" now flagged as quoted from the literature.
- 118: Gaussian broadcast/interference "capacity region larger with feedback" overstated; reworded (MAC capacity region known, BC/IC only achievable regions).
- 107: odd sentence "for R->infinity tends to 1, never more" replaced by the concrete value 0.167 for R=0.6, C=0.5; delta defined.

## Per question
81 GLOSS+1 (entropy power), CLARIFIED (table legend: MI/lower/upper)
82 FIXED (half bit vs 1 bit/s/Hz), GLOSS+1 (Jensen)
83 GLOSS+1 (Nyquist), CLARIFIED (per-sample SNR step written out)
84 FIXED (cancellation wording), GLOSS+1 (Gelfand-Pinsker); formulas and table verified
85 FIXED (ratio at -20 dB), GLOSS+1 (constellation); table and dB targets verified
86 GLOSS+1 (in-phase/quadrature); OK
87 GLOSS+1 (pilots); table of best tau verified
88 GLOSS+1 (spreading code); numbers verified
89 OK (verified C=1.7716, lambda*=0.414)
90 OK (table verified)
91 FIXED (uniqueness claim), GLOSS+1 (optimality / Kuhn-Tucker logic); BA numbers verified
92 FIXED/CLARIFIED (tightness condition), GLOSS+1 (data processing)
93 CLARIFIED (pitfalls), Z-channel run verified (26 iterations, gap 7.5e-7)
94 OK (numbers verified)
95 CLARIFIED (h_b defined, literature flag)
96 OK
97 CLARIFIED (common-mistake sentence)
98 GLOSS+1 (water-filling), CLARIFIED (K_Y defined); numbers verified
99 GLOSS+1 (water-filling); numbers verified, duplicate of 98 left as is
100 OK
101 GLOSS+1 (packing set)
102 CLARIFIED (TV and divergence defined)
103 OK (0.143 / 0.187 verified)
104 CLARIFIED (wording of "first-order correct"); numbers verified
105 OK (0.25 / 0.290 verified)
106 OK
107 FIXED/CLARIFIED (R=0.6 value, delta and decoding regions defined); strong-bound numbers verified
108 OK
109 CLARIFIED (delta, Q^{-1}), GLOSS+1 (dispersion), FIG ch05_bec_blocklength
110 CLARIFIED (notation for noisy feedback)
111 CLARIFIED (trapdoor flagged as quoted)
112 OK
113 FIG ch05_harq (cumulative information vs transmissions)
114 OK (example verified by hand)
115 FIXED (undefined U, V)
116 OK
117 GLOSS+1 (Kalman)
118 FIXED (MAC/BC/IC wording), CLARIFIED (Q^{-1}), GLOSS+1 (dispersion); n=284 verified
119 OK

Totals: errors/doubtful fixed 10, glosses 17, figures 2 (scripts/fig_audit_ch05_harq.py, scripts/fig_audit_ch05_bec_blocklength.py).
Left for user: references (Gallager deletion bound, Ozarow/Leung, trapdoor 0.694, Cover-Pombra, "see the product channel question in the problem-set chapter" in 89) are quoted from memory/not re-checked; 98 and 99 are near-duplicates (kept, no block removed).
