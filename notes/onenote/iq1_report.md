# iq1 report (ch01-ch07): 42 new questions in notes/onenote/iq1.tex
No figures, no git, no builds, no edits to chapters/*.tex. Verification scripts (numpy/scipy/networkx) lived in the session scratchpad, not in the repo. Existing titles of all 7 chapters (about 630) and the staged notes were checked for duplicates; topics found already covered and therefore NOT written: one-bit ADC 2/pi loss (ch03), cross-entropy = MLE = KL (ch02), GLRT/Wilks Bernoulli (ch03), Poisson count testing (ch03), BSEC capacity (ch04), TV/Hellinger/KL ordering (ch02), SQNR 6.02b+1.76 for random signals (ch07), unit-ball volume (ch20), Fano used as a tool (but no standalone proof: written as IQ03#1).

## ch01 (9)
1 dice pair vs sum entropy (H=5.170, 3.274, loss 1.896) | 2 fixed-length coding of k dice rolls (k=3: 8 bits, records k=1,3,5,17,29,41) | 3 12-coin puzzle information bound | 4 sorting lower bound log2 n! | 5 minimum-variance Huffman (variance 0.16 vs 1.36, same mean 2.2) | 6 ternary Huffman with dummy symbol (1.6 vs 1.95 digits) | 7 entropy of a mixture, two bounds | 8 why log (axioms, grouping property) | 9 entropy of a shuffled deck (225.58 bits) and PRNG seeds.
Verified by computation: all numbers; 12-coin claim by exhaustive search over strategies (12 coins with type: yes, 13: no; 13 coins identity only: yes; 14: no); Huffman codes by implementation; grouping identity.
Caveat: minimal comparison count 30 for n=12 is quoted from the literature (not recomputed).

## ch02 (5)
1 Kelly / horse race (growth 0.0290 bit, simulation 2000 paths) | 2 entropy rate of a hidden-Markov (noisy) chain, sandwich bounds (0.7666 bit) | 3 entropy rate of a random walk on a graph vs log2 lambda_max | 4 log-sum inequality and joint convexity of KL | 5 collision (birthday) estimator of Renyi-2 entropy and population size.
Verified: all by computation (exact enumeration up to n=14 for the HMM; networkx for graphs; random tests for log-sum/joint convexity; simulation for collisions).
Caveat: "star graph has rate equal to log2 lambda_max" noted explicitly (equality is not only for regular graphs).

## ch03 (6)
1 Fano inequality proof, tightness, numbers | 2 data processing vs "processing seems to add information" | 3 coin 0.5 vs 0.51: sample sizes (normal 27 060, exact 27 096, Stein, Chernoff) | 4 greedy MI sensor placement (brute force vs greedy) | 5 MLE under misspecification (Exp fitted by Gaussian) | 6 weight of evidence, base rate, prosecutor's fallacy.
Verified: all numbers computed (Fano checked on 20 000 random joints; exact binomial thresholds; brute force over C(12,k) sets; posterior probabilities).
Caveat: submodularity and the 1-1/e guarantee are quoted theory (Nemhauser et al.), the 0.963 worst ratio is from 300 random kernels only.

## ch04 (6)
1 noisy twenty questions (bound 37.5 vs repetition 300 vs posterior bisection 41.4, simulated) | 2 random linear codes vs unstructured codes on the BSC (simulated) | 3 ML vs minimum distance vs typicality decoding (Z-channel example) | 4 deletion channel (bounds, exact I(X^n;Y)/n for n<=11) | 5 adversarial vs random errors, GV/Hamming/Plotkin, list decoding | 6 perfect codes (Hamming, Golay, repetition; checked by computer).
Caveats: the deletion-channel lower bound 1-h(d), the order-0.1 value at d=0.5, the list-decoding capacity theorem and the classification of perfect binary codes are quoted from the literature; the finite-n deletion numbers are explicitly marked as not the capacity.

## ch05 (4)
1 constellation-constrained (BPSK, 4/8/16-PAM) capacity vs Shannon, SNR gaps | 2 real vs complex factor 2 in the AWGN capacity | 3 pilot-aided fading rate (lower bound, exact E1 formula, Monte-Carlo check) | 4 GPS-type signal below the noise floor (capacity check, processing gain).
Caveats: GPS signal level -20 dB and chip/data rates are orders of magnitude from memory; the pilot rate is a lower bound, not the non-coherent capacity.
Only 4 written: this chapter's existing 84 questions leave few non-duplicate classic topics.

## ch06 (7)
1 KL between multivariate Gaussians (derivation, Monte-Carlo check) | 2 entropy of a Gaussian mixture (bounds, quadrature table) | 3 MI invariance and copula entropy (rank-based estimate) | 4 Cauchy entropy ln 4pi, Student-t comparison | 5 Hadamard inequality via entropy | 6 entropy from a sample covariance: Wishart bias, N<=d (digamma formula checked by simulation) | 7 near-orthogonal vectors, exp(n eps^2/4), Johnson-Lindenstrauss (simulated).
Verified: all by computation.

## ch07 (5)
1 telephone line capacity and modem rates | 2 oversampling and first-order sigma-delta (simulated, 3 dB vs 9 dB per octave) | 3 water-filling for a one-pole low-pass channel (formula + discretised check) | 4 degrees of freedom 2WT: eigenvalues of the time/band limiting operator (numerical) | 5 remote (noisy-sensor) rate-distortion, floor mmse (simulated test channel).
Caveats: modem rates 33.6/56 kbit/s and the digital-downlink explanation quoted from common knowledge; logarithmic width of the Slepian transition region is literature (observed widths 5,6,6 only).

Totals: ch01 9, ch02 5, ch03 6, ch04 6, ch05 4, ch06 7, ch07 5 = 42. Labels ch0N:iq-k are unique (checked); 18 tables, no figures.
