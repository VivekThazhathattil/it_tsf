# cp_p008 report (items P178..P212)
WROTE P178 -> ch14:cp-p178
WROTE P179 -> ch14:cp-p179
WROTE P180 -> ch14:cp-p180
WROTE P181 -> ch14:cp-p181
WROTE P182 -> ch14:cp-p182
WROTE P183 -> ch14:cp-p183
WROTE P184 -> ch14:cp-p184
WROTE P185 -> ch14:cp-p185
WROTE P186 -> ch14:cp-p186
WROTE P187 -> ch14:cp-p187
WROTE P188 -> ch15:cp-p188
WROTE P189 -> ch15:cp-p189
WROTE P190 -> ch14:cp-p190
WROTE P191 -> ch14:cp-p191
WROTE P192 -> ch14:cp-p192
WROTE P193 -> ch14:cp-p193
WROTE P194 -> ch14:cp-p194
DUP P195 -> ch14:more5-leonard (tau=L+C+R derivation); the second part "tau^R - tau^kappa = L" uses a symbol tau^kappa that is garbled/undefined in the source and could not be reconstructed
DUP P196 -> ch14:more-galilean
WROTE P197 -> ch14:cp-p197
WROTE P198 -> ch14:cp-p198
WROTE P199 -> ch14:cp-p199
WROTE P200 -> ch14:cp-p200
WROTE P201 -> ch14:cp-p201
WROTE P202 -> ch14:cp-p202
WROTE P203 -> ch14:cp-p203
WROTE P204 -> ch14:cp-p204
WROTE P205 -> ch14:cp-p205
WROTE P206 -> ch14:cp-p206
WROTE P207 -> ch14:cp-p207
WROTE P208 -> ch15:cp-p208
WROTE P209 -> ch14:cp-p209
WROTE P210 -> ch14:cp-p210
WROTE P211 -> ch15:cp-p211
WROTE P212 -> ch14:cp-p212

Counts: WROTE 33, DUP 2, SKIP 0. ch14: 29, ch15: 4.
Corrections / caveats:
- P208: the source says the Smagorinsky tau_12 is O(y) at the wall; with nu_r nonzero and S_12 nonzero it is O(1). Written as O(1) (true behaviour O(y^3)).
- P210: source sigma^2 refers to var[ln S^2]; exp(-sigma^2/8)=0.88 is consistent with that (stated in the answer).
- P192/P193: Cauchy filter taken as exp(-pi kappa Delta/24) and beta0=2.1 (2pi/3), Pao coefficient (Delta/6.7)^{4/3} ~ (Delta/7)^{4/3}; reverse-engineered from the quoted results and verified numerically.
- P212: for same-component or mirror-symmetric isotropic turbulence the Gaussian-filter correlation also vanishes by symmetry; the answer says so and shows a counterexample (Hilbert-pair fields).
- P211: box size not given in the source; mode count given as function of L0/L with two examples.
- P178 partly overlaps ch14:comp-p2-63 (commutation with d/dx) but adds time/mean commutation and the explicit commutation error, so written.
- Numerical verification: notes/onenote/cp_p008_verify.py (numpy/scipy; plain python, not -I).
