# a_ch20_1 log: chapters/ch20_foundations_probability_entropy.tex, questions 1-50
Numbers recomputed with numpy/scipy (scratchpad scripts). Added `\providecommand{\glossa}[2]{#1}` after the `\gloss` line. Existing `\gloss` untouched. New figures: figures/ch20_audit_joint.pdf (script scripts/fig_audit_ch20_joint.py), figures/ch20_audit_bayes.pdf (scripts/fig_audit_ch20_bayes.py).

## Substantive errors found and fixed
- Q8 (Chernoff/Hoeffding): exact binomial tail Pr(>=70 of 100) is 3.9e-5, not 1.6e-5; Hoeffding e^-8 = 3.4e-4 (was 3.1e-4); Chernoff 2.7e-4 (was 2.5e-4); ratio to truth is 7-9, not ~15.
- Q23 (interaction): dual total correlation was said to be 1 bit for both XOR and three copies; correct values are 2 bits (XOR) and 1 bit (copies), opposite ranking to total correlation (1 and 2).
- Q40 (MI vs rho): claim "r_I >= |rho| in general" is false (two correlated +-1 variables, rho=0.9: I=0.71 bit < 1.20, r_I=0.79); corrected. Also the histogram MI numbers for noise 0.1 are resolution limited (rerun: 2.12, 1.43, 1.37 bit; x^3 case 0.98 -> 1.37; true about 3 bit); caveat added (existing figure ch20_more_mi_vs_rho not regenerated, its 0.8-2 bit statement left).
- Q41 (KL direction): question asks to show the triangle inequality fails but only asymmetry was shown; counterexample added (Bernoulli 0.5, 0.25, 0.05: 1.198 > 0.208+0.325). Reverse divergence of moment-matched fit 1.35 (was 1.34), forward of mode-seeking fit 11.4 (was 11.3).
- Q24 (KL): triangle failure was asserted without example; same counterexample added; which direction the 0.443/1.307 nats belong to now stated.
- Q48 (MI triangle): "XOR is the extreme case" was wrong (XOR has I(X;Z)=I(Y;Z)=0); replaced by X,Z independent, Y=(X,Z). Intuition paragraph rewritten (was garbled).
- Q47: "equal-width tertile classes" is contradictory (tertiles are equal-probability); reworded.
- Q37: saturation of mixture entropy needs peak separation about 6 s0, not 3 s0 (checked: I=0.99 bit at half-separation 3 sigma, 0.73 at 1.5 sigma).
- Q39/Q5: Q5 2.7e-4 rather than 3e-4 (rounding only).

## Per question
1 OK
2 CLARIFIED (TKE per unit mass), GLOSS+1 (intermittency); derivative skewness -0.4 and flatness numbers are quoted from memory (not changed)
3 CLARIFIED (covariance defined, rho_fluid -> density, rho_uv value flagged from memory), FIG ch20_audit_joint (quadrants + Y=X^2)
4 OK; FIG ch20_audit_bayes (area picture), numbers 0.794, 0.083 verified
5 CLARIFIED (2.7e-4), GLOSS+1 (integral time scale); T_I=0.1D/U is an order of magnitude from memory
6 CLARIFIED (tail sentence: deviation of order sigma, ~sqrt(n) std of the mean), GLOSS+1 (converges in distribution)
7 FIXED (extremal law has mass 1/(2k^2) at each of +-k sigma; earlier wording gave variance 2 sigma^2), CLARIFIED
8 FIXED (numbers, see above), CLARIFIED (tilted law)
9 OK (Bernstein 5.7e-6, exact 2.1e-7, Hoeffding 0.45 verified)
10 OK
11 OK (Huffman average 2.667 verified)
12 CLARIFIED (monotonicity from (b)+(c), Rényi remark reworded), GLOSS+1 (sketch of the squeeze argument)
13 OK (3.274, 5.047, 2^H values verified; English 4.1 bit and Shannon 1951 ~1 bit/letter are from memory)
14 CLARIFIED (Jensen step), FIXED (mixing example claimed a mixture PDF has larger entropy than "either patch": only larger than the average)
15 GLOSS+1 (finite part); numbers 1.047, 7.69, 9.73 verified
16 OK (1.419 nats verified)
17 CLARIFIED (stray ":.", "thermodynamics", Jaynes sentence), GLOSS+1 (Lagrangian); lambda=-0.371, p_i, H=2.328 verified
18 OK (2.047, 1.943, 1.792 verified)
19 OK (2.931, 0.163 verified)
20 OK (1.722, 0.722, 0.278 verified)
21 CLARIFIED (Gaussian derivation shown, I(X;X^2) infinite for continuous X, I<=min H only discrete, KL wording)
22 OK (0.461 and 0.183 bit verified)
23 FIXED (dual total correlation), GLOSS+1 (redundancy/synergy)
24 FIXED (triangle example, direction of the two Gaussian divergences), CLARIFIED; 0.443/1.307 nats, 3.16, 2.98/1.02 verified
25 CLARIFIED (H(g(X))<=H(X) comes from chain rule, not log-sum); example 0.1395 and 0.1258 bit verified
26 OK, GLOSS+1 (Markov chain arrows); 0.531, 0.320, 0.211 verified
27 CLARIFIED (proof of Fano rewritten step by step); P_e>=0.247 (verified) and 0.009 for 0.1 bit
28 OK
29 GLOSS+1 (convolution with the heat kernel); Barron 1986 / Stam-Blachman attributions from memory
30 OK (0.0585, 0.159 verified)
31 CLARIFIED (Cramér-Rao chain of inequalities, EPI equality item), FLAGGED robust-code statements and Diggavi-Cover 2001 as from memory; negentropy 0.104, 0.255 verified
32 GLOSS+1 (multifractal); 1.875, 1.574, 0.669, 0.300, 0.152, D_2=0.786, S_2=0.664 verified; Arikan/Campbell/Meneveau-Sreenivasan from memory
33 OK (449.7/11, 0.117, 0.1187 verified)
34 GLOSS+1 (exponential tilt); 8.8e-38 = 2^-123.1 verified
35 GLOSS+1 (concavity/bias); table of plug-in and Miller-Madow values re-simulated (4.79/4.97, 5.006/5.039, 3.71/4.21) agrees
36 CLARIFIED (derivation of the (Kx-1)(Ky-1) bias); 0.061, 37%, 0.0164 verified
37 FIXED (6 s0), numbers 4.38, 1.047, N=1.0 verified
38 OK (2^46.9, 6^10, 25.85 verified)
39 OK (0.254, 1.000, 0.799, 0.583, KL gains 0.153/0.322/0.008 verified)
40 FIXED (r_I claim, numerical caveat)
41 FIXED (triangle example, 1.35, 11.4); 0.531, 0.737, 0.667 verified
42 CLARIFIED (error 0.45 vs bound, n for evidence, TV/D wording), GLOSS+1 (likelihood ratio); Pinsker derivation, all table numbers verified
43 OK (0.84 bit, 4.38 J/K, 4.6e23 bits, 3.35 J/K, 7.7e-11 J/K, Schottky 0.44 at 0.42 checked by reasoning/known values)
44 CLARIFIED (units); 3.211, 1.164, 2.506, 0.459, 0.318 nat verified
45 OK (mixture entropies 2.047, 2.533, 2.960, 3.042, 3.047 verified)
46 CLARIFIED (intuition for concavity/convexity rewritten); BSC numbers verified
47 FIXED (tertile wording), GLOSS+1 (tertile); 1.574, 1.571, 2.913, 0.231, rho=0.52 verified
48 FIXED (see above)
49 CLARIFIED (simulation marginals), GLOSS+1 (chi-square degrees of freedom); I=0.0161, G=8.93, Pearson 9.77, p=0.0028, phi=0.16 verified; simulation mean 1.006, tail 0.053 (text 1.02, 0.052)
50 CLARIFIED (clustered waiting times), GLOSS+1 (Poisson process); 3.765, 3.402, 3.453, 7.09 verified

Totals: 16 glossa, 2 figures, 10 substantive corrections (Q7, 8, 14, 23, 24, 37, 40, 41, 47, 48).
