# cp_q011 report (Q166-Q180)
WROTE Q166 -> ch39:cp-q166
WROTE Q167 -> ch39:cp-q167
WROTE Q168 -> ch39:cp-q168
WROTE Q169 -> ch39:cp-q169
WROTE Q170 -> ch39:cp-q170
WROTE Q171 -> ch39:cp-q171
WROTE Q172 -> ch39:cp-q172
WROTE Q173 -> ch39:cp-q173
WROTE Q174 -> ch39:cp-q174
WROTE Q175 -> ch39:cp-q175
WROTE Q176 -> ch39:cp-q176
WROTE Q177 -> ch39:cp-q177
WROTE Q178 -> ch39:cp-q178
WROTE Q179 -> ch39:cp-q179
WROTE Q180 -> ch40:cp-q180
Notes: no nearest existing site questions; no staged cp_q001-q006 Laplace/Sturm-Liouville items. Q172-Q177 overlap in the Lagrange-identity argument but each asks a different result, so all kept.
Corrections to source: Q178 uniform convergence stated with the standard sufficient condition (continuous, piecewise C^1, satisfies the BCs), source's C^1 condition kept as a stronger remark; Q179 Hermite written with eigenvalue 2n (source had lambda_n=n with a stray factor 2); Q174 compactness step and Q177 periodic p(a)=p(b) made explicit.
Numerics verified (numpy/scipy): inverse transform of g(t) in Q166, periodic pulse-train transform (Q170), sine coefficients 4(1-(-1)^n)/(n pi)^3 (Q178, Q180), finite-difference Dirichlet eigenvalues (Q174). Legendre/Hermite/Laguerre polynomial ODEs (Q179) checked for n=0..3 with numpy.polynomial.
