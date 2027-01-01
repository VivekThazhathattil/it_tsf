# cp_p006 report (items P122..P146)
WROTE P122 -> ch13:cp-p122
WROTE P123 -> ch13:cp-p123
WROTE P124 -> ch25:cp-p124
WROTE P125 -> ch25:cp-p125
WROTE P126 -> ch29:cp-p126
WROTE P127 -> ch13:cp-p127
WROTE P128 -> ch13:cp-p128
WROTE P129 -> ch13:cp-p129
WROTE P130 -> ch13:cp-p130
WROTE P131 -> ch13:cp-p131
WROTE P132 -> ch13:cp-p132 (overlaps ch13:c2-p21 only for epsilon=2nu int k^2E; the tensor/gradient-covariance result is new)
WROTE P133 -> ch13:cp-p133
WROTE P134 -> ch13:cp-p134
WROTE P135 -> ch13:cp-p135
WROTE P136 -> ch29:cp-p136
WROTE P137 -> ch29:cp-p137
WROTE P138 -> ch29:cp-p138
DUP P139 -> ch29:note-20241120-2
WROTE P140 -> ch29:cp-p140
WROTE P141 -> ch29:cp-p141
WROTE P142 -> ch29:cp-p142
WROTE P143 -> ch13:cp-p143
WROTE P144 -> ch10:cp-p144
DUP P145 -> ch13:more2-lin (Pao closed form, exp(-3/2 C (k eta)^(4/3)), dissipation check)
DUP P146 -> ch29:k62 (log-normal moments, sigma^2=A+mu ln(L/r), exponents) -- borderline: k62 states the moment formulas without proving the Gaussian moment generating function
Counts: WROTE 22, DUP 3, SKIP 0. Per chapter: ch13 11, ch25 2, ch29 7, ch10 1... (ch13: P122,123,127-135,143 = 12; ch25: 2; ch29: P126,136,137,138,140,141,142 = 7; ch10: 1; total 22)
## Corrections / caveats on the garbled source
- P126: source says 24 modes with non-zero rate; I get 12 (6 original + 6 difference modes +-(ka-kb) etc.; the doubles +-2ka are zero because ka.a=0). Verified numerically. Also conjugates: da/dt uses b*_k c*_l (stars lost in source).
- P127: substitution is x = x' + r (garbled). Result uses R_ij(r)=<u_i(x')u_j(x'+r)>.
- P135: source shows prefactor 4/3 pi; from E=oint 1/2 Phi_ii dS the prefactor is 2 pi/3 (checked numerically). Flagged in the answer.
- P138: bracket is 1/2 E11 + E22 (source garbled as 1/2(E11+E22)).
- P140: second term needs factor kappa: E=-k E22' - k int_k^inf E22'/k1 dk1 (verified symbolically); source prints it without.
- P141: closed form uses Gamma(3/2) not Gamma(2/3) (value 1.262 checked by quadrature); c_L = 6.783.
- P142: beta0 = [2 C Gamma(4/3)]^(3/4) = 2.094 (bracket exponent).
- P143: Table 6.2 values are not in the source; compared with the model spectrum numbers I computed (estimate within 1% for kL11>=10).
- P124: orthogonality holds for the bilinear dot product; Hermitian product gives helicity term (noted).
