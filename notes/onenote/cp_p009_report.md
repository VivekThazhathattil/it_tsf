# cp_p009 report (items P213..P229)
WROTE P213 -> ch14:cp-p213
WROTE P214 -> ch14:cp-p214
WROTE P215 -> ch14:cp-p215
WROTE P216 -> ch14:cp-p216
SKIP P217 cannot be reconstructed: the dynamic-model coefficient in the log layer needs the Leonard stress L_ij and the meaning of "h" (Delta must scale with y for nu_r ~ y), which the source fragment does not give; any value of c_S would be invented
WROTE P218 -> ch15:cp-p218
WROTE P219 -> ch14:cp-p219
WROTE P220 -> ch14:cp-p220
WROTE P221 -> ch14:cp-p221
WROTE P222 -> ch15:cp-p222
DUP P223 -> ch01:pp-3
WROTE P224 -> ch01:cp-p224 (related to ch08 Assignment-2.5 "H(X)=H(g(X)) iff one-to-one" but asks the two specific functions; ch08 is a problem set)
WROTE P225 -> ch01:cp-p225
DUP P226 -> ch08 Assignment-2.7#315 (no label on that block; identical exercise)
DUP P227 -> ch08 Assignment-2.8#316 (no label on that block; identical exercise)
DUP P228 -> ch20:more4-condindep (common cause / collider examples with I(X;Y) and I(X;Y|Z))
WROTE P229 -> ch01:cp-p229 (related to ch01:iq-3 and ch20:more6-iv-coins, which treat exactly one counterfeit and only the information bound; this one has "possibly none", general k bound (3^k-3)/2 and an explicit verified strategy)
## Corrections / caveats
- P215: the source formula (only both-outside triads) is not exact; the correct sum is over all triads with at least one leg above kappa_c (verified by FFT, cp_p009_verify.py). Answer states the correct form.
- P214, P216, P219, P220, P221: the textbook equations (13.252, 13.255, 13.266, 13.281, 13.285/286) are not in the batch; definitions were reconstructed and stated in each title (L = T - hat tau; Smagorinsky S=(2SijSij)^1/2; P219 model tau = bar(bar Ui bar Uj) - bar Ui bar Uj, which is the form for which the "iff idempotent" statement holds; P220 nu_r = c_q Delta F2^1/2; P221 eps_r=C_E k_r^1.5/Delta, nu_r=C_nu Delta k_r^0.5).
- P218: Exercise 13.31 ("compliant wall") not available; used the standard near-wall expansion (u1,u3 ~ y, u2 ~ y^2).
- P224: Cover-Thomas has Y=2^X; the notebook prints "2X" (garbled); answer notes both give equality.
- Numerical checks in notes/onenote/cp_p009_verify.py (C_E=0.931, C_nu=0.0943, sphere average, FFT Leonard check, Galilean check, modified-equation check, 12-coin strategy over all 25 hypotheses).
