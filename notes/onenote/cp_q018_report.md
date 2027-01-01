WROTE Q283 -> ch40:cp-q283
WROTE Q284 -> ch40:cp-q284
DUP Q285 -> ch40:cp-q283 (same half-line heat problem, same Laplace/convolution solution)
DUP Q286 -> ch40:cp-q283 (identical problem and steps; only wording differs)
WROTE Q287 -> ch40:cp-q287
WROTE Q288 -> ch40:cp-q288
WROTE Q289 -> ch40:cp-q289
WROTE Q290 -> ch40:cp-q290
WROTE Q291 -> ch40:cp-q291
WROTE Q292 -> ch40:cp-q292
WROTE Q293 -> ch40:cp-q293
WROTE Q294 -> ch40:cp-q294
WROTE Q295 -> ch40:cp-q295
WROTE Q296 -> ch40:cp-q296
DUP Q297 -> ch25:c2-p27-b (d'Alembert's formula by characteristics, left/right-running waves; also covered in ch40:cp-q205)
WROTE Q298 -> ch40:cp-q298
WROTE Q299 -> ch40:cp-q299
WROTE Q300 -> ch40:cp-q300
WROTE Q301 -> ch40:cp-q301
DUP Q302 -> ch40:cp-q210 (discriminant criterion and number of real characteristics; also cp-q197/cp-q199)
WROTE Q303 -> ch40:cp-q303
WROTE Q304 -> ch40:cp-q304
Counts: WROTE 18, DUP 4, SKIP 0 (all ch40).
Corrections: Q287 source gives the Laplace transform of a product as a real convolution from 0 to s; it is a complex (Bromwich) convolution, fixed. Q291: the maximum-principle step "barrier arguments" made explicit (barrier x^2+2 alpha t, Tychonoff caveat added). Q303: source misses that u(1,1)=0 for any c (sin(pi)=0), so the test point cannot reveal the error; added a better check point (1/2,1/8). Q292: source's dispersion matrix expanded to the biquadratic in lambda. Q304: Riemann invariant existence via integrating factor noted.
Numerics/symbolics checked in notes/onenote/cp_q018_verify.py (kernel solves heat eq and its Laplace transform, Talbot inversions, d'Alembert values for c=1,2,4, Burgers breaking time 1.1658, fan solution, shallow-water invariants, thermoelastic determinant, barrier, wave-kernel transform). No figures.
Caveat: Q294 overlaps with Q295/Q296/Q299 in places (general overview vs specific derivations) and with cp-q205; kept because tasks differ. Q293 vs Q288 similar topic (Bromwich role vs inversion techniques).
