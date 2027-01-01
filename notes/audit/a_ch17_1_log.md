# a_ch17_1 log (ch17, questions 1-39)
Added `\providecommand{\glossa}[2]{#1}` after the first `\end{keybox}`.

## Substantive errors / inconsistencies found (first)
- Q2 (and Q1, Q9, Q13): the "exact discrete entropies" in the old figure ch17_sw_savings came from a density-grid approximation (script fig17_sw.py), not from true rounding. Exact rounding to bins of width 0.5 sigma gives H(X)=3.062 (not 3.047) and savings 0.198/0.687/1.083/1.450 at rho=0.5/0.8/0.9/0.95 (formula: 0.208/0.737/1.198/1.686). Text rewritten; new figure ch17_audit_sw_savings.pdf (script scripts/fig_audit_ch17_savings.py); old figure no longer referenced. Q1, Q9, Q13 examples now label 3.05/4.9/2.31/1.85 as high-resolution estimates and quote the exact values. (Q34 already used the exact 2.374.)
- Q18: "lower convex envelope is slightly lower" was wrong (g(0.05)=0.298 vs envelope 0.229); fixed, with the line formula; "25% of the rate" clarified (25% above conditional rate, 20% of the WZ rate). All other numbers (Dc=0.0075, g=0.424, 0.229, 0.046) verified.
- Q8: "region collapses to a single corner" for independent sources was wrong (region is a quadrant, cheapest point is the corner). Fixed.
- Q9: Huffman coding of single symbols gives up to 1 bit per symbol, not per block; now block coding with 1/n overhead.
- Q31: "exact" claim contradicted "ties counted as errors"; clarified. "quadrupled" was wrong for 200->1000 (x5); fixed.
- Q37: random-linear-code numbers at n=20 re-simulated (30 matrices): 0.059 and 0.018 instead of "0.05 and 0.03"; text updated.
- Q36: agreement "within 5%" -> about 6% (exact 2.05 vs 2.18 at dt/T=0.025).
- Q12: n=8000 FER percentages replaced by what 20-frame re-runs show (0 up to p=0.07, 10-30% at 0.08, all fail at 0.09); BP threshold 0.084 flagged as quoted from memory (Hb(0.084)=0.416 verified).
- Q29: submodularity/near-monotonicity claim softened (mutual information is only nearly monotone, Krause et al.).
- Q23: "R_j > H(U_j|U_j')-like" replaced by the correct I(X_j;U_j|U_j') = I(X_j;U_j) - I(U_j;U_j') (uses the Markov chain).

## Verified numerically, unchanged
Q3 (bins), Q5 example (2^-40), Q10 (8.49, 2.72, 2.49, 0.33; pair constraints added), Q11 (worked decoding, 0.044), Q14 (0.1958, 0.713), Q15, Q17 (0.963, 2.161, 1.198), Q19 (0.2546 bit, 3.577), Q20 (0.007, 0.5), Q21 (1/11, 0.431, 0.931), Q22, Q24 (beta=2.3775, 2.249, corners (0.784,1.465), 2.124, 0.125), Q25 (1.5, 1.33, 1.245, 1.221), Q26 (0.143, 0.0875, 0.0628, 0.135 etc.), Q27, Q28 (2.048, 1.730, 2.196, 68%, 1.858), Q29 (0.80, 0.33, 0.10, 0.013), Q31 (0.0874, 0.837/0.678/0.585, 3e-14, 0.02), Q32 (0.0679, 1.988, 1.025, 0.963), Q33 (0.121, 0.0475, 2.03, 1.20), Q34 table (re-simulated: matches), Q35 (all rates 16.54/11.49/5.05, 8.54/3.49, 6.21/1.28), Q36, Q37 (0.691, 0.553, 0.497, normal approx), Q38, Q39.

## Per question
1 FIXED (example numbers labelled, exact values) + GLOSS+1 (mutual information)
2 FIXED (exact entropies) + FIG ch17_audit_sw_savings (script fig_audit_ch17_savings.py) + GLOSS+1 (conditional Gaussian)
3 CLARIFIED (wrap-around mod 9) + GLOSS+1 (bin index)
4 CLARIFIED (region shape wording)
5 GLOSS+1 (random binning)
6 OK
7 OK
8 FIXED (independent case), CLARIFIED (uniform 4-bit, hash)
9 FIXED (block code), flagged from memory (Witsenhausen/Orlitsky, Csiszar), exact 2.37 noted
10 CLARIFIED (pair constraints), proof sketch cross-referenced
11 GLOSS+1 (syndrome)
12 FIXED (FER numbers), flagged threshold, GLOSS+1 (belief propagation)
13 CLARIFIED (high-res label, "0.1-0.3 bit" softened, DVC claim flagged), GLOSS+1 (bit-planes)
14 GLOSS+1 (Markov chain)
15 CLARIFIED (random binning remark, gradient remark softened)
16 GLOSS+1 (test channel)
17 CLARIFIED (attribution flagged), GLOSS+1 (precisions add)
18 FIXED (envelope text, percentage)
19 GLOSS+1 (space-filling loss), CLARIFIED (2.38 approximation)
20 GLOSS+1 (dirty paper)
21 GLOSS+1 (physically degraded)
22 OK
23 FIXED (I(X;U|U) explanation), flagged Wagner-Anantharam
24 GLOSS+1 (reverse water-filling)
25 CLARIFIED (sigma_z meaning, floor formula)
26 OK
27 GLOSS+1 (binary adder channel), flagged Gastpar attributions
28 CLARIFIED (constraint for shared channel)
29 FIXED (submodular claim), CLARIFIED, GLOSS+1 (submodular)
30 flagged: all citations quoted from memory (added to reference list)
31 FIXED (exactness wording, quadrupled), GLOSS+1 (Hamming ball)
32 OK
33 OK
34 CLARIFIED (binning convention), verified table by simulation
35 GLOSS+1 (reverse water-filling)
36 FIXED (6%), CLARIFIED
37 FIXED (n=20 numbers), GLOSS+1 (varentropy)
38 GLOSS+1 (relative entropy)
39 OK

Totals: 20 glossa; 1 new figure.
Not done: inserting blank lines between bold paragraphs (they are already separated by blank lines or by environment ends).
