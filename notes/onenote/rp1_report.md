# rp1 report (pages 1, 2, 4, 5 of "Random processes")
page | item | status
1 | img p1_01, p1_02 (definition of convergence in probability; Exp(n) example) | WRITTEN ch20:rp-conv-1 (the slide's Exp(n) with mean n gives tail e^{-eps/n} -> 1, not 0; the answer uses rate n and says so)
1 | img p1_03 (bounded X, multiplicative noise) | WRITTEN ch20:rp-conv-2
1 | img p1_04 (continuous function of a sequence converging to a constant) | WRITTEN ch20:rp-conv-3
1 | img p1_05 (sample variance consistency) | WRITTEN ch22:rp-conv-4
1 | img p1_06 (additive vanishing noise) | WRITTEN ch20:rp-conv-5
1 | img p1_07 (sum of convergent sequences) | WRITTEN ch20:rp-conv-6 (slide's union bound with eps corrected to eps/2)
1 | img p1_08 (fixed-design regression, cut off after Var(a-hat)) | WRITTEN ch22:rp-conv-7 (completed with Var(b-hat), consistency condition)
1 | img p1_09, p1_10, p1_11 (continuous mapping theorem: statement and proofs for d, p, a.s.) | WRITTEN ch20:rp-conv-8
2 | 1 L1 does not imply a.s. (typewriter counterexample) | DUP ch20:note-20241011-11
2 | 2 a.s. does not imply L1 (spike n 1_[0,1/n]) | DUP ch20:note-20241027-20 (also ch20:note-20241011-11)
2 | 3 condition under which convergence in distribution implies in probability | WRITTEN ch20:rp-20241010-3
2 | 4 condition under which convergence in probability implies L1 | WRITTEN ch20:rp-20241010-4 (more specific than ch20:note-20241011-11: full Vitali proof, practical conditions)
2 | 5 uniformly integrable condition | DUP ch20:note-20241011-4 (also ch20:note-20241027-20)
2 | 6 mean ergodic theorem for WSS processes | WRITTEN ch20:rp-20241010-6
4 | img p4_01 (random variable, simple variable, expectation of simple/non-negative variables, E X = infinity example) | WRITTEN ch20:rp-untitled-1
4 | img p4_02 (X+ and X-, E X = E X+ - E X-, integrable) | WRITTEN ch20:rp-untitled-2
5 | img p5_01, p5_02 (Cauchy-Schwarz proof by minimising E(aX-Y)^2) | WRITTEN ch20:rp-cs-1
5 | img p5_03 first half (mean-removed version, Cov^2 <= Var Var, |rho| <= 1, rho = 0 remarks) | WRITTEN ch20:rp-cs-2
5 | img p5_03 second half and p5_04 (equality case, rho = +-1 means linear) | WRITTEN ch20:rp-cs-3

All 17 images (p1: 11, p4: 2, p5: 4) read and accounted for; page 2 has text only. No unreadable items.
Existing partial overlap not duplicated: ch20:20241004#2 (covariance, mentions |rho|<=1 by CS), ch20:2.. Markov/Chebyshev (ch20 first section), ch22 Bessel questions (divisor n-1; mine is about consistency).
Figures (scripts/fig_rp1_conv.py makes all five; viewed at 70 dpi): figures/ch20_rp_expconv.pdf, ch22_rp_samplevar.pdf, ch22_rp_regression.pdf, ch20_rp_ergodic.pdf, ch20_rp_cs.pdf.
