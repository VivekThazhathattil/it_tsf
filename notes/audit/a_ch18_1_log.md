# a_ch18_1 log (ch18, questions 1-36)
## Substantive errors found (fixed)
- Q31 (more-hd): full-duplex DF formula min{C(S_SR), C((sqrt S_SD+sqrt S_RD)^2)} was wrong (full coherence rho=1 leaves no fresh source power; it even exceeded the cut-set bound, 3.43 vs <=3.27, near d=0.44). Replaced by the block-Markov max over rho of min{...}; best FD position d~0.46 with 3.26 bit; HD best position text corrected (keeps rising towards the source, limit C(4 S_SD)=2.68). New figure figures/ch18_more_hd_fixed.pdf (script scripts/fig_audit_ch18_hdfix.py); old ch18_more_hd.pdf left untouched, no longer referenced (its black FD curve is wrong between d~0.3 and 0.5).
- Q4 (df): claimed DF optimal for "reversely degraded" channel; false (relay useless there). Corrected.
- Q15 (etw): theorem statement self-contradictory (R-1 vs half-bit); rewritten, constants flagged "from memory".
- Q36 (more-hklp): best lambda for I=10 is ~0.001 with sum 3.46 (not 0.025/3.43, recomputed by LP); "time sharing 3.33" is unboosted TDMA (3.83 with doubled power, inconsistent with Q32) - clarified; HK single-split LP does not beat boosted TDMA at I=10.
- Q32 (more-regimes): table entries off by 0.01 (5.67, 3.33, 0.99, 1.00, 3.83, 5.05, 6.65) recomputed.
- Q35 (more-coop): crossover of selective DF with direct is ~7 dB (re-simulated), not 8 dB.
- Q18 (dof-ia): dimension counting "leave 1 dimension" wrong; should be N-(K-1) (and N-1 after alignment).
- Q26 (linearnc): transfer matrix h x h_k not invertible in general; now h x h from h chosen edges. Removed a wrong butterfly remark.
- Q7: "compute-and-forward" is not quantise-map-forward; fixed. Q8: Cover-El Gamal 1979 is not the deterministic relay reference; now Aref 1980 / El Gamal-Aref 1982 (flagged from memory). Q21: DPC is done at transmitter 2, not receiver 2.
- Q10/Q12: "time-division" numbers are unboosted-power values; stated explicitly (boosted is 2.20 sum at S=10).
## Per question
1 CLARIFIED (SNR symbols defined, E defined), GLOSS+1 (coherently)
2 CLARIFIED, GLOSS+1 (Fano)
3 CLARIFIED (DF gap 0.085, d=0.3 wording); numbers recomputed OK
4 FIXED (reversely degraded claim), GLOSS+1 (superposition); numbers OK
5 CLARIFIED (constraint RHS, constant gap flagged), GLOSS+1 (maximal-ratio combining); numbers OK
6 CLARIFIED (S symbols, silent slot 2); numbers/threshold OK
7 FIXED (compute-and-forward), crossover d~0.62 stated, 100 dB flagged
8 FIXED (reference), GLOSS+1 (physically degraded), "best known" softened
9 OK
10 FIXED (TDMA unboosted vs boosted, "at most"), CLARIFIED (TIN/TDMA expansions)
11 CLARIFIED (MAC defined); numbers OK
12 CLARIFIED ("valley" claim, TDMA unboosted)
13 OK (numbers verified)
14 CLARIFIED (I(A;B|C)), GLOSS+1 (Fourier-Motzkin); region matches El Gamal-Kim/Chong et al.
15 FIXED (theorem statement), GLOSS+1 (genie-aided), symbol T_1; constants flagged from memory
16 GLOSS+1 (power-level counting); W curve and numbers verified
17 OK (shift example and table verified)
18 FIXED (dimension counting)
19 CLARIFIED (numeric check flagged, re-verified with another seed), GLOSS+1 (zero-forcing filter)
20 CLARIFIED; BMC 0.617/0.694 recomputed; Schalkwijk/Hekstra-Willems flagged from memory
21 FIXED (DPC at Tx 2), GLOSS+1 (dirty-paper coding), optimality claim flagged
22 CLARIFIED (credit split flagged)
23 CLARIFIED, GLOSS+1 (data-processing inequality); 2.68 vs 2.20 verified
24 OK (cut values and flow verified)
25 CLARIFIED (fixed routing gives 1, tree packing explained; the XOR example verified)
26 FIXED (matrix size, F_2 remark), GLOSS+2 (finite field, Schwartz-Zippel); probabilities verified
27 CLARIFIED (BPSK sum = XOR); timing numbers OK
28 CLARIFIED (symbols), GLOSS+1 (joint typicality); 2.34 verified
29 CLARIFIED (constant flagged)
30 FIXED (table: Ozarow wording, source-coding row), GLOSS+1 (entropic region)
31 FIXED (see above), FIG ch18_more_hd_fixed
32 FIXED (table values), CLARIFIED
33 GLOSS+1 (circulant); all table numbers and M=64 check 1.4920 verified
34 CLARIFIED, numbers verified (AF chain, BSC cascade 0.559)
35 FIXED (crossover 7 dB), GLOSS+1 (diversity order); MC table re-simulated, consistent within noise
36 FIXED (LP numbers, TDMA caveat), GLOSS+1 (linear program)
Also added \providecommand{\glossa} after the keybox. Totals: 18 glosses, 1 new figure.
