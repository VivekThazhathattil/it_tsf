# a_ch38_2 log (ch38, qa blocks 37-71: PS#P49 .. user Q10)
Substantive errors / wrong numbers (fixed):
- IQ38#4: error exponents listed as -1,-3,-6,-12 (first is -2); rewritten.
- JQ38#14: E = 8.4e13 J corrected to 8.3e13 J (recomputed).
- JQ38#17: numerical check amplitudes (0.011, 30) did not reproduce; recomputed 0.007 and 42 (Euler, dt=1e-3, window 60<t<65).
- JQ38#3: 32-bit hash collision count 7e4 corrected to 8e4 (1.18*2^16=77162); typo "I" in sum.
- JQ38#10 (Monte-Carlo pi, IQ38#10): trapezoid claim 1e-6 with 1e3 points wrong for this integrand (computed 3.7e-5); fixed.
- user Q10: 99.99% energy for m=0.99 needs 9th harmonic, not 7th; fixed.
- JQ38#9: normal-equations error 8e-7 -> ~6e-7 (library dependent), QR/lstsq numbers refreshed.
- user Q8: pendulum check "8e-11" replaced by "below 1e-10"; T0 and amplitude defined.
Per question:
37 P49 OK. 38 P50 OK. 39 IQ1 OK (recomputed all). 40 IQ2 CLARIFIED (temperature wording) + GLOSS+1 (Poisson).
41 IQ3 GLOSS+1 (principal value). 42 IQ4 FIXED, GLOSS+1 (quadratic convergence). 43 IQ5 FIXED (table column spec), GLOSS+1 (optimal stopping); numbers recomputed.
44 IQ6 OK (all Penney probabilities recomputed exactly). 45 IQ7 OK. 46 IQ8 OK (recomputed). 47 IQ9 CLARIFIED (coordinate set-up), FIXED (mistake sentence).
48 IQ10 FIXED. 49 JQ1 OK. 50 JQ2 OK. 51 JQ3 FIXED. 52 JQ4 OK. 53 JQ5 OK. 54 JQ6 OK. 55 JQ7 OK. 56 JQ8 OK.
57 JQ9 FIXED, GLOSS+1 (condition number). 58 JQ10 OK. 59 JQ11 GLOSS+1 (unit roundoff), FIG ch38_fdnoise (scripts/fig_audit_ch38_fdnoise.py).
60 JQ12 GLOSS+1 (asymptotic range). 61 JQ13 OK. 62 JQ14 FIXED. 63 JQ15 OK. 64 JQ16 OK. 65 JQ17 FIXED, GLOSS+1 (Hopf bifurcation).
66 JQ18 CLARIFIED (currency). 67 JQ19 OK. 68 P681 OK (symbolic check). 69 Q8 FIXED, CLARIFIED. 70 Q9 OK (sn rectangle map checked in text; not rerun). 71 Q10 FIXED.
Totals: errors fixed 8 (+1 numeric softened), rewritten/clarified 5, glosses 8, figures 1.
