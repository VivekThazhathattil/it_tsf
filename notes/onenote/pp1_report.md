# pp1 report (page 1 "Information theory", 56 images, items Q1..Q40)
Mapping image -> Q was taken from the page XML order (Q1..Q30 hold the images; Q31..Q40 contain no content). Existing-chapter identifiers: Assignment-x.y#n are the tags of chapters/ch08/ch09 (no labels there); chNN:label otherwise.
Note on pasted solutions: errors found and handled inside the written questions: Q15 (product form has the wrong inequality direction: must be > 1/2), Q22 (claim "I is linear in p(x)" wrong; derivative has a stray "1+" and the 2nd derivative omits a term), Q26(b) ("concave property" of D should be convexity), Q7 (last line says I(X;Y) instead of I(X;Z)), Q9 ((c) is labelled rho=0 but means rho=-1).

## Q-by-Q (page | item | status)
1 | Q1 entropy of functions 2^X, cos X (img 01) | WRITTEN ch01:pp-1 (general fact also in Assignment-2.5#313, 2.7#315, ch01 20250109#24; this one is the specific 2^X / cos X question)
1 | Q2 minimum entropy (img 02) | WRITTEN ch01:pp-2
1 | Q3 coin flips until first head, H(X) and questions (img 03,04) | WRITTEN ch01:pp-3 (fair-coin value H=2 also appears in ch20 geometric example; general p, questions strategy and Huffman comparison are new)
1 | Q4 differential entropy: uniform, exponential, Laplace, sum of normals (img 05) | DUP Assignment-8.2#368 (exp, Laplace, normal sum); uniform: ch06 20250325#242
1 | Q5 max differential entropy on [a,b] (img 06) | WRITTEN ch06:pp-5 (ch06:more-maxent only lists the uniform case via Lagrange; this gives the D(f||u) proof and numbers)
1 | Q6 additive channel, X in {0,+-1,+-2}, Z~U[-1,1] (img 07,08) | WRITTEN ch06:pp-6
1 | Q7 jointly Gaussian Markov chain, I(X;Z) (img 09,10) | DUP Assignment-8.3#369
1 | Q8 two conditionally iid looks, I(X;Y1,Y2)=2I-I(Y1;Y2), C2<2C1 (img 11) | WRITTEN ch09:pp-8 (Assignment-9.1#377 treats only the Gaussian case)
1 | Q9 two correlated looks, rho=1,0,-1 (img 12,13,14) | DUP Assignment-9.1#377
1 | Q10 output power constraint E[Y^2]<=P (img 15) | WRITTEN ch06:pp-10
1 | Q11 fading channel I(X;Y|V)>=I(X;Y) (img 16) | DUP Assignment-9.3#379
1 | Q12 all power in slot 1 versus spread power (img 17) | WRITTEN ch06:pp-12
1 | Q13 fading (a) + (b) examples where conditioning increases/decreases MI (img 18,19) | DUP (a) Assignment-9.3#379; (b) ch20:more4-condindep (common cause / collider) and ch03 202511302018 explaining away
1 | Q14 differential entropy exponential, sum of normals (img 20) | DUP Assignment-8.2#368 (same as Q4)
1 | Q15 Bernoulli source over BSC, condition H(a)+H(p)<1 (img 21) | WRITTEN ch09:pp-15 (corrects the product-form inequality)
1 | Q16 max entropy with E X, E ln X given: Gamma (img 22,23) | WRITTEN ch06:pp-16
1 | Q17 minimum relative entropy under linear constraints (img 24,25) | WRITTEN ch02:pp-17 (ch02:more6-pythag treats only a one-moment example; this is the general Lagrange + Gibbs proof)
1 | Q18 max entropy with given marginals (img 26,27) | WRITTEN ch22:pp-18 (ch22:ipf is the general seed-table problem)
1 | Q19 AEP theorem 3.1.1 and WLLN proof (img 28,29) | DUP ch01 20250102#12 (typical set properties, proof of AEP by WLLN) and 20250102#10
1 | Q20 uniform maximises entropy (Lagrange) (img 30,31) | DUP ch01 20250109#21 (H<=log|A| in two ways; Lagrange is a third derivation of the same result)
1 | Q21 KL, symmetric KL, Euclidean for p,q1,q2 (img 32) | WRITTEN ch20:pp-21
1 | Q21 MI of the two joint tables, Matlab code (img 33,34) | WRITTEN ch20:pp-21b
1 | Q22 convexity: sketch (img 35,36,37), entropy concave argument (img 38), MI convex/concave (img 39) | entropy concavity DUP ch01 20250102#9 (img 36-38 incl. figures C.8, C.9 are a convex-function sketch and entropy plots, used as context); MI convexity: WRITTEN ch04:pp-22b (ch04 20250222#119 states the correct result; this explains the pasted error)
1 | Q23 zero/non-zero MI examples (img 40,41,42) | WRITTEN ch03:pp-23
1 | Q24 value of a question H(X)-H(X|Y)=h_b(alpha) (img 43) | WRITTEN ch01:pp-24
1 | Q25 relative entropy not symmetric, 1/2,1/4,1/4 vs uniform (img 44,45) | DUP Assignment-4.10#338, ch20:kl, ch20:more-kl-direction (numbers 0.0850, 0.0817 bit checked, same result)
1 | Q26(a) H(X|Y)=H(X) iff independent (img 46) | DUP ch03 (MI zero iff independent; pitfall box near ch03.tex line 518) and ch20 correlation-ratio answer
1 | Q26(b) D((P+Q)/2||Q)<=D(P||Q)/2 (img 46) | WRITTEN ch02:pp-26b
1 | Q26(c) H(X+Y)>=H(X) for independent X,Y (img 47) | DUP Assignment-2.9#317
1 | Q26(d) I(X;Y)-I(X;Y|Z)<=H(Z) (img 47) | WRITTEN ch20:pp-26d
1 | Q27 random questions I(X;Q,A)=H(A|Q), two questions <=2x (img 48,49) | DUP Assignment-6.7#353
1 | Q28 entropy bounds via Jensen, collision probability (img 50,51,52,53) | WRITTEN ch20:pp-28
1 | Q29 bottleneck I(X1;X3)<=log k (img 54,55) | WRITTEN ch02:pp-29
1 | Q30 entropy of functions of a random variable (img 56) | DUP Assignment-2.7#315 (and 2.5#313)
1 | Q31..Q40 | EMPTY: no text and no images under these labels on the page

## Images (all 56 read)
01 Q1 | 02 Q2 | 03,04 Q3 | 05 Q4 (DUP) | 06 Q5 | 07,08 Q6 | 09,10 Q7 (DUP) | 11 Q8 | 12,13,14 Q9 (DUP) | 15 Q10 | 16 Q11 (DUP) | 17 Q12 | 18,19 Q13 (DUP) | 20 Q14 (DUP) | 21 Q15 | 22,23 Q16 | 24,25 Q17 | 26,27 Q18 | 28,29 Q19 (DUP) | 30,31 Q20 (DUP) | 32 Q21 (pp-21) | 33,34 Q21 (pp-21b) | 35 Q22 statement | 36,37 Q22 (a)(b) text and figures C.8/C.9 (context for the convex/concave discussion, DUP entropy concavity) | 38 Q22 entropy-concavity argument (DUP) | 39 Q22 (c) (pp-22b) | 40,41,42 Q23 | 43 Q24 | 44,45 Q25 (DUP) | 46,47 Q26 | 48,49 Q27 (DUP) | 50,51,52,53 Q28 | 54,55 Q29 | 56 Q30 (DUP)

## Counts
Written 21 questions (pp1.tex); DUP items: Q4, Q7, Q9, Q11, Q13, Q14, Q19, Q20, Q25, Q26a, Q26c, Q27, Q30 (+ Q22 entropy-concavity part); unreadable: none; empty: Q31-Q40.
Figures (scripts/fig_pp1_all.py): ch01_pp_coin, ch04_pp_miconv, ch06_pp_unifnoise, ch06_pp_impulse, ch06_pp_gamma (each viewed at 70 dpi).
