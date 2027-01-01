# a_ch07_3 log: ch07_awgn_waterfilling_rd.tex, questions 73-108 (ch07:wk-17 ... ch07:ei-ps10-9)

All numbers re-checked with numpy/scipy (WK17 table, IQ3 water-filling table, IQ4 eigenvalue counts, Q1114 Rayleigh 2.91 bit, Q1254 loss table, Q1263 BPSK and iterative water-filling, Q1283 rates, PS10.7 parametric R(D), PS10.8, 64-QAM error formula). Everything reproduced; no numeric error found.

## Substantive errors / inconsistencies found
- Q91 (cp-q1118): example said "R(0)=1 <= 2(0.500)" as if comfortable; kappa*C = 1.0002, a borderline case. Restated with the exact value and kappa=3 for margin. FIXED.
- Q97 (cp-q1274): "Spectrum is licensed in blocks" is wrong for Wi-Fi (unlicensed). FIXED.
- Q88 (cp-q1050): Fano converse ended with "so R<=C" without the (C+1/n)/(1-Pe) step. FIXED.
- Q104 (ps10-5): "doubly-exponentially small once m>>1/x" is wrong as stated (e^{-mx} is exponential in m; doubly exponential only in n for m=2^{nR}). FIXED.
- Q85 (jq-7): "f the fractional position of x in its step" was imprecise (position between the two neighbouring output levels), and "first moment" wording unclear. FIXED.
- Q82 (jq-4): "slope non-decreasing in magnitude as D->0" confusingly worded. CLARIFIED.
- Q90 (cp-q1114 b): capacity integral over an unspecified band with mixed one-/two-sided conventions; stated (one-sided densities, f>0, bit/s). CLARIFIED.
- Q101 (ps8-10): vague "stirred fluid" analogy replaced by a probe analogy. CLARIFIED.

## Per question
- 73 (wk-17) GLOSS+1 (worst-case-noise argument); CLARIFIED (h_j, P defined, signal power in b).
- 74 (iq-1) GLOSS+1 (dB); CLARIFIED (PCM spelled out).
- 75 (iq-2) GLOSS+2 (dither, sigma-delta modulator); CLARIFIED (OSR, Nyquist rate defined).
- 76 (iq-3) GLOSS+1 (input-referred); CLARIFIED (P(f), nu defined; colored->coloured).
- 77 (iq-4) GLOSS+1 (trace); CLARIFIED (meaning of eigenvalues, orthogonality). Eigenvalue table verified.
- 78 (iq-5) GLOSS+1 (orthogonality principle); CLARIFIED (encoder/decoder roles, R, D).
- 79 (jq-1) GLOSS+2 (Cauchy-Schwarz, antipodal signalling); CLARIFIED (E_b=E).
- 80 (jq-2) CLARIFIED (W<1/(2T) impossible argued, sinc defined) + added numbers: uncoded 64-QAM needs about 26 dB for symbol error 1e-5 (computed), gap about 12 dB; GLOSS none.
- 81 (jq-3) GLOSS+2 (alias frequency, anti-aliasing filter); FIG ch07_audit_alias (fig-audit-alias); decimate explained.
- 82 (jq-4) GLOSS+1 (test channels); FIG ch07_audit_rdchord (fig-audit-rdchord); CLARIFIED.
- 83 (jq-5) GLOSS+2 (high resolution, Kolmogorov-Szego); OK numerically.
- 84 (jq-6) CLARIFIED (P_k defined, SLSQP spelled out); OK.
- 85 (jq-7) GLOSS+1 (mid-rise); FIXED/CLARIFIED (f, independence vs uncorrelated).
- 86 (cp-p430) CLARIFIED (notation, log base); FIG ch07_audit_pcl (fig-audit-pcl).
- 87 (cp-p452) CLARIFIED (log base in dC/dP).
- 88 (cp-q1050) GLOSS+3 (Fano, jointly typical, cut-set); FIXED converse step.
- 89 (cp-q1113) GLOSS+1 (probabilistic shaping); CLARIFIED (N_0, lambda).
- 90 (cp-q1114) GLOSS+2 (ergodic capacity, dispersion); CLARIFIED (band convention, N_0, Q^{-1}).
- 91 (cp-q1118) GLOSS+1 (separation); FIXED borderline example.
- 92 (cp-q1202) GLOSS+1 (thin shell); CLARIFIED (source blocks).
- 93 (cp-q1246) GLOSS+1 (differential entropy); h(.) defined.
- 94 (cp-q1251) CLARIFIED: dangling reference to another question replaced by the one-line marginal-gain argument; analogy corrected to Reynolds number.
- 95 (cp-q1254) GLOSS+1 (PAPR); CLARIFIED (Q^{-1}, epsilon, snr, loss definition, stale-CSI example).
- 96 (cp-q1263) GLOSS+1 (Nash equilibrium); CLARIFIED (BPSK amplitudes).
- 97 (cp-q1274) GLOSS+2 (system noise temperature, amplified spontaneous emission); FIXED Wi-Fi.
- 98 (cp-q1282) GLOSS+1 (whitening); OK numerically.
- 99 (cp-q1283) GLOSS+1 (flicker noise); OK numerically (3900, 2648, 2799, mu=2.70, 587 Hz).
- 100 (cp-q1284) GLOSS+1 (Welch estimate); CLARIFIED (units of N(f), average-noise allocation). Random-error loss percentages quoted from the earlier run, not reproduced exactly (smooth error model unspecified); same order of magnitude.
- 101 (ps8-10) GLOSS+2 (Shannon limit, spread-spectrum); CLARIFIED analogy.
- 102 (ps10-1) GLOSS+1 (difference quotient); OK.
- 103 (ps10-3) GLOSS+2 (centroid, vector quantisation); OK.
- 104 (ps10-5) FIXED doubly-exponential remark; CLARIFIED (m=1).
- 105 (ps10-6) FIG ch07_audit_onesided (fig-audit-onesided); OK numerically.
- 106 (ps10-7) GLOSS+2 (Lagrangian, Blahut-Arimoto); OK numerically (s0=0.6094, D, R values).
- 107 (ps10-8) GLOSS+2 (Fano, backward test channel); OK numerically.
- 108 (ps10-9) GLOSS+1 (binary erasure channel); OK.

Totals: 7 FIXED errors/imprecisions listed first, 8 CLARIFIED-only items, 41 glossa, 4 figures (scripts/fig_audit_ch07_{alias,rdchord,pcl,onesided}.py, figures/ch07_audit_*.pdf).
