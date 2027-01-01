# a_ch21_1 log (ch21, questions 1-48)
## Substantive errors found and fixed
- Q6 (LZ78 simulation): text said 0.62 bit = 34% above H=0.469; 0.62/0.469 is ~32%, rerun gives 0.615 (31%). Changed to "about 30%" (text and caption).
- Q22 (turbo): claimed d_min "some tens"; original turbo code has small d_min. Reworded, flagged from memory.
- Q24/Q25/Q37: (5,10) threshold 0.3415 -> 0.3416 (recomputed 0.34155).
- Q34 (Golay): soft union-bound Eb/N0 for 1e-4 is 5.2 dB (not 5.3), gain 4.5 dB (not 4.4); recomputed.
- Q40 (Hamming BER/FER): coding gain at BER 1e-4 is 0.3 dB (exact), not 0.5-0.7.
- Q41 (CRC toy): flipping the 4th bit from right gives remainder 011, not 110; 110 belongs to the x^4 bit. Text corrected.
- Q42 (MAP): t=-2.47 and P_MAP=0.0578 at pi0=0.9 (were -2.49, 0.0572).
- Q44 (Golay exam): garbled "half-way" sentence for (c) replaced (1.9e-3 is 50% above (a)).
- Q45: entropy 2.40 / mean length 2.46 for the quoted code (were 2.36/2.42); simulation percentages re-checked (~41/49-52/41/58%).
- Q46 (ARQ): k* for p=1e-4 is 550 (was 560), p=1e-5 1770 (was 1780), grid optimum at 1e-3 is 164 (was 161); flatness claim made quantitative.
- Q35: RS burst of 8 bits can touch two bytes; corrected.
- Q37: LP threshold 0.4961 is for unrounded weights (rounded ones give ~0.495), noted; stability-condition sentence rewritten.
- Q32: MDS benchmark statement softened (guessing possible).
## Per question
1 OK (recomputed). 2 OK (block values 0.645/0.533/0.493 checked). 3 CLARIFIED, GLOSS+1 (dyadic interval). 4 CLARIFIED (dyadic-interval sentence made exact), figure exists. 5 OK. 6 FIXED, GLOSS+1 (stationary ergodic). 7 FIXED (bzip2 bpc flagged from memory). 8 OK (Golomb 5.76 bits/run recomputed). 9 GLOSS+1 (differential entropy). 10 CLARIFIED (centroid reconstruction; ECSQ numbers verified). 11 FIXED (TCQ claim flagged from memory; lattice G values checked). 12 OK, GLOSS+1 (reverse water-filling); DCT variances/gains verified. 13 FIG ch21_audit_zigzag, JPEG2000 20% flagged from memory. 14 OK (825 GB; DCT percentages are seed dependent, not rerun). 15 OK. 16 OK. 17 FIXED wording (iii). 18 OK. 19 OK. 20 FIG ch21_audit_rsline, Voyager flagged from memory. 21 FIG ch21_audit_trellis; metrics table verified. 22 FIXED, GLOSS+1 (extrinsic information). 23 OK. 24 FIXED (0.3416); DE iteration counts verified. 25 FIXED, GLOSS+1 (MAP threshold). 26 OK (all fractions verified). 27 OK. 28 FIXED (table values flagged from memory; BPSK limits recomputed). 29 OK. 30 OK. 31 OK. 32 FIXED wording. 33 OK (thresholds recomputed). 34 FIXED. 35 FIXED. 36 OK. 37 FIXED. 38 OK. 39 OK. 40 FIXED. 41 FIXED. 42 FIXED. 43 OK (exhaustive checks reproduce 16/80/88). 44 FIXED. 45 FIXED. 46 FIXED. 47 OK. 48 OK (Elias averages recomputed).
## Figures (new files, scripts in scripts/fig_audit_ch21_*.py)
ch21_audit_trellis (Q21), ch21_audit_rsline (Q20), ch21_audit_zigzag (Q13).
## Glosses (yellow): 5 (dyadic interval, stationary ergodic, differential entropy, reverse water-filling, extrinsic information) + MAP threshold = 6. \providecommand{\glossa} added after the keybox.
## Left uncertain
Seed-dependent simulation numbers (Q14 DCT fractions, Q35/Q43 plots, Q41 Monte Carlo) were not rerun; Q34 gains approximate.
