# cp_q019 report (batch q019, Q305..Q323)
WROTE Q305 -> ch40:cp-q305
WROTE Q306 -> ch40:cp-q306
WROTE Q307 -> ch40:cp-q307
WROTE Q308 -> ch40:cp-q308
WROTE Q309 -> ch40:cp-q309
WROTE Q310 -> ch40:cp-q310
WROTE Q311 -> ch40:cp-q311
WROTE Q312 -> ch40:cp-q312
WROTE Q313 -> ch40:cp-q313
WROTE Q314 -> ch40:cp-q314
WROTE Q315 -> ch40:cp-q315
WROTE Q316 -> ch40:cp-q316
DUP Q317 -> ch40:cp-q258 (steady state plus transient for u(0)=A,u(L)=B; same task with A,B = T1,T2)
WROTE Q318 -> ch40:cp-q318
WROTE Q319 -> ch40:cp-q319
WROTE Q320 -> ch40:cp-q320 (overlaps partly with ch40:cp-q254, but adds Duhamel's principle and the Dirichlet heat-kernel form)
WROTE Q321 -> ch40:cp-q321 (same mathematics as site Stokes first problem ch26:stokes1, but a heat-conduction question)
WROTE Q322 -> ch40:cp-q322
WROTE Q323 -> ch40:cp-q323
Corrections: Q323 source answer fine; the Q314 source's L2 condition kept, with the dimension-dependent eigenvalue growth added; Q319 source proof of the strict case tightened (t0=T handled by one-sided derivative). Q313 additionally gives the Green's-identity boundary-term form.
Verified numerically (cp_q019_verify.py): Q306 integral, Q311 screened Green's function ODE, Q312 image zero on boundary, Q323 coefficients 4/(n pi), Q321 erfc satisfies heat equation, Q322 FTCS bound r<=1/2.
Caveat: Q320 kept despite partial overlap with cp-q254 (judged different: Duhamel principle). Q322 placed in ch40 (could be ch41).
