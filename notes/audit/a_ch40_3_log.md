# a_ch40_3 log: ch40, qa blocks 91-134 (Q303 ... interview AQ2D#14)
Substantive errors found:
- #110 (Q323): Gibbs overshoot misquoted ("9% of the jump", at small t). Fixed: odd extension jumps by 2, partial sums peak at 1.179 at t=0; for t>0 the series is uniform and u<=1.
- #126 (Q339): "in R^2 even one-sided boundedness suffices" implied dimension dependence; the proof gives it in every dimension. Fixed.
- #128 (Q341): leftover meta remark ("The source answer has...") replaced by a proper sign check (verified on u''=1).
- #134 (interview): numerical-check numbers depended on unstated setup; reproduced (domain 2*pi, 64 points): 1.2e-8 confirmed, noisy error O(1) (1.4 in my run, not 2.3), 4e35 at t=0.1; text corrected and domain stated.
Per question (number by qa order):
91 OK; 92 GLOSS+1 (Riemann invariant); 93 GLOSS+1 (Dirac delta); 94 OK; 95 OK; 96 OK; 97 OK; 98 OK; 99 OK; 100 OK; 101 OK;
102 GLOSS+1 (L^2_w), delta_mn defined; 103 OK; 104 OK; 105 OK; 106 OK; 107 OK; 108 OK;
109 GLOSS+1 (von Neumann analysis); 110 FIXED (Gibbs); 111 OK; 112 OK; 113 OK; 114 OK; 115 OK; 116 OK; 117 OK;
118 GLOSS+1 (dispersion relation); 119 OK; 120 OK; 121 OK; 122 OK; 123 OK; 124 OK; 125 OK; 126 FIXED; 127 GLOSS+1 (Arzela-Ascoli);
128 FIXED (sign remark); 129 CLARIFIED (alpha=theta-phi defined in Poisson kernel);
130 GLOSS+1 (real analytic); 131 CLARIFIED (D = unit disk); 132 GLOSS+1 (barrier), CLARIFIED (compactness step cites gradient estimate, not Harnack);
133 OK; 134 FIXED (numbers).
Verified numerically: B_n=4/(n pi) partial sum 0.9998; Gibbs 1.179; Q345 values 0.23175 and 0.6437; backward-heat amplification factors; resonance, energy, Green's function algebra checked by hand.
Figures: none.
