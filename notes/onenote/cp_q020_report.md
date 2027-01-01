WROTE Q324 -> ch40:cp-q324
WROTE Q325 -> ch40:cp-q325
WROTE Q326 -> ch40:cp-q326
WROTE Q327 -> ch40:cp-q327
WROTE Q328 -> ch40:cp-q328
WROTE Q329 -> ch40:cp-q329
WROTE Q330 -> ch40:cp-q330
WROTE Q331 -> ch40:cp-q331
WROTE Q332 -> ch40:cp-q332
WROTE Q333 -> ch40:cp-q333
WROTE Q334 -> ch40:cp-q334
WROTE Q335 -> ch40:cp-q335
WROTE Q336 -> ch40:cp-q336
WROTE Q337 -> ch40:cp-q337
WROTE Q338 -> ch40:cp-q338
WROTE Q339 -> ch40:cp-q339
WROTE Q340 -> ch40:cp-q340
WROTE Q341 -> ch40:cp-q341
DUP Q342 -> ch40:cp-q245 (Dirichlet uniqueness via maximum principle, Neumann up to a constant, compatibility condition)
WROTE Q343 -> ch40:cp-q343
WROTE Q344 -> ch40:cp-q344

Corrections/caveats:
- Q341: source Green-function representation had the wrong sign for Delta u = f with -Delta G = delta (correct: u = -int G f - oint g dG/dn); checked on u''=1.
- Q340: source Harnack bound ((R+r)/(R-r))^n is valid but not sharp; used the sharp R^{n-2}(R-r)/(R+r)^{n-1} <= u(x)/u(0) <= R^{n-2}(R+r)/(R-r)^{n-1}, checked numerically (n=3).
- Q339: replaced the source's hand-waved Harnack argument for the bounded-above case by a direct ball-inclusion proof.
- Q343: source's exterior spherical expansion exponents were garbled; rewritten as r^l, r^{-l-1} (3D).
- Q331: partially standing wave amplitudes stated correctly (standing 2 min(A1,A2) plus travelling |A1-A2|).
- Q329 vs existing ch40:cp-q241 (wave IBVP well-posedness by energy) judged related, not duplicate; Q334/Q338 overlap partly with Q330/Q336 but ask different tasks (error diagnosis with counterexample; converse MP => MVP via Poisson integral).
- Numerical checks (numpy/scipy only; sympy unavailable): Q326, Q329 energy = pi^2, Q332 forced-oscillator formulas vs ODE solver, Q335 ball second moment r^2/(n+2), Q340 Harnack bounds, Q341 sign, Q343 Poisson integral.
