# a_ch07_2 log: ch07_awgn_waterfilling_rd.tex, questions 37-72

Numbers re-checked with numpy/scipy (OFDM, rwf, BPSK soft/hard, MIMO, spectrum rates, ADC loading, DNS bits, wfmis, AR(1) R(D), PAM gap, mixture rates, coloured-noise capacity, wake eigenvalues, flow capacity, circulant solve). Everything not listed below reproduced.

## Substantive errors / inconsistencies found
- Q43: slope of fair-bit source at D=0.11 is 3.01, not 3.00. FIXED.
- Q39: rate for D=1% is 125 bit (computed 125.2), not 126. FIXED.
- Q45: highest coded frequency at 30 dB is 635 Hz (computed), not 637. FIXED.
- Q51: the "9.8 dB gap at BER 1e-6" contradicts Q65 (9.0 dB at 1e-6, 9.76 dB at 1e-7); restated as symbol-error probability about 1e-7. Loss at 1 m is 40.0 dB, not 40.1. FIXED.
- Q53: 10% error cost quoted as 1e-3 bit (0.09%) at P=4; formula gives 7e-4 bit (0.06%). FIXED.
- Q62: hexagon G derivation did not follow from the stated polar moment (missing factor 1/n and V^{2/n}); rederived, value 0.08019 unchanged. FIXED.
- Q63: 0.105 vs 0.104 bit (Laplace vs Gaussian) made consistent. FIXED.
- Q70: caption of coloured-noise figure said B in units of the corner frequency; the numbers (B=2, noise power 0.95) correspond to B in units of 1/tau. FIXED.
- Q72: "0.352 bit for power spread uniformly" reproduced only for uniform spread over 0<St<1; stated. FIXED.

## Per question
- 37 CLARIFIED (defined (x)^+).
- 38 GLOSS+1 (cyclic prefix); CLARIFIED (ISI spelled out).
- 39 GLOSS+1 (reverse water-filling); FIXED 125 bit.
- 40 GLOSS+2 (ideal entropy coding, Lloyd-Max); CLARIFIED (redundant 0.25/0.254 sentence).
- 41 GLOSS+1 (backward channel).
- 42 CLARIFIED (BSC, Q, binary entropy defined).
- 43 FIXED (3.01); GLOSS+1 (Legendre transform); CLARIFIED (binary entropy).
- 44 GLOSS+2 (SVD, array gain); CLARIFIED (dB axis meaning).
- 45 FIXED (635 Hz).
- 46 GLOSS+1 (heavy tails).
- 47 GLOSS+1 (maximum-entropy bound).
- 48 OK.
- 49 CLARIFIED (garbled sentence on first-layer reconstruction); GLOSS+1 (successive refinability).
- 50 OK (numbers reproduced: 3.98e4, 1.38e6, 1.01e7 bit; 32230, 730918 active modes).
- 51 FIXED (gap statement, 40.0 dB); CLARIFIED (isotropic, gap meaning); GLOSS+2 (dBm, noise figure).
- 52 GLOSS+1 (worst-noise/best-input).
- 53 FIXED (7e-4 bit, 0.06%); GLOSS+1 (second order).
- 54 GLOSS+2 (syndrome, random binning).
- 55 GLOSS+1 (superposition coding).
- 56 GLOSS+1 (Jensen's inequality).
- 57 GLOSS+1 (time sharing).
- 58 GLOSS+1 (Welch periodogram).
- 59 GLOSS+1 (innovation variance).
- 60 GLOSS+1 (Euler's theorem).
- 61 CLARIFIED (cell-density sentence); GLOSS+1 (high resolution).
- 62 FIXED (hexagon G derivation); GLOSS+1 (lattice).
- 63 FIXED (0.104); GLOSS+1 (Boltzmann weight).
- 64 GLOSS+1 (E_b/N_0).
- 65 GLOSS+2 (constellation, shaping); CLARIFIED ("about 9 dB more power than the Shannon minimum").
- 66 CLARIFIED (S, S-hat, X, Y defined); GLOSS+1 (data-processing inequality).
- 67 GLOSS+1 (eigenfunctions); CLARIFIED (boundedness caveat).
- 68 CLARIFIED (rows vs columns convention made explicit).
- 69 OK (solution vector reproduced, residual 7e-16).
- 70 FIXED (caption); GLOSS+1 (Ornstein-Uhlenbeck).
- 71 GLOSS+1 (Toeplitz).
- 72 FIXED (uniform-spread band); GLOSS+2 (receptivity, Kolmogorov-Sinai entropy rate).

Totals: 9 numerical/consistency fixes, 12 clarifications, 36 glosses, 0 figures (existing figures already cover the questions).

## Doubtful, left for the user
- Q45/Q50/Q61/Q63/Q40 table values taken as computed by the original author and spot-checked only (Q40 ECSQ and Q61/Q63 BA/Lloyd-Max not fully recomputed).
- Q51: the 9.8 dB gap now attributed to Pe about 1e-7 per Q65's computed table; many textbooks quote 9.8 dB for 1e-6 (different convention, nearest-neighbour counting), so wording may be adjusted to taste.
- Q50: the statement "dissipation range, k_max eta about 1.5" is from memory.
