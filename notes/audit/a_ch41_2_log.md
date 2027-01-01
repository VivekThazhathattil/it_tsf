# a_ch41_2 log: ch41 qa blocks 47-92 (Q401 ... Q502)
Substantive errors fixed (first):
- Q411: sign of Pade error: R(z)-e^z=+z^3/12 (one-step error e^z-R=-z^3/12); also "even powers" refers to the global error expansion.
- Q410(a): extrapolated advecting velocity must be 2u^n-u^{n-1} (3/2,-1/2 only first order); rerun test (u0=sin x, nu=0.1, N=64): Newton 9.7e-4/2.4e-4/6.0e-5, lag ratio 2, extrapolation ratio ~4; old numbers unreproducible and replaced.
- Q446: "factor 2.00 per halving" was the order; corrected to factor 4 (order 2) vs factor 2 (order 1).
- Q471: rho(Q)<=1 iff r<=1/(2cos^2(pi/(2N+2))) -> 1/2 as N->inf (was stated as exactly 1/2).
- Q450: CN modulus needs absolute value in numerator.
- Q447: sum of |weights| 10.67 (was 10.8). Q445: 1.8e-4 -> 1.7e-4.
Per question: 401 GLOSS+1 (Thomas solve); 402 OK (residual numbers verified); 403 CLARIFIED (inequality) + GLOSS+1; 404 OK; 407 GLOSS+1; 408 OK (kappa 98.4/4.94 verified); 409 GLOSS+1; 410 FIXED; 411 FIXED + GLOSS+1; 414 GLOSS+1 (modified equation; coefficients verified); 415 OK; 417 GLOSS+1 (ghost-point); 418 OK; 419 GLOSS+1; 420 GLOSS+1; 421 GLOSS+1; 445 FIXED (number); 446 FIXED; 447 FIXED (number); 448 OK; 449 OK; 450 FIXED; 451 OK; 452 GLOSS+1; 453 CLARIFIED + GLOSS+1; 454 GLOSS+1; 455-458 OK; 459 CLARIFIED; 460-463 OK; 464 GLOSS+1; 465-470 OK; 471 FIXED; 472 OK; 501 GLOSS+1; 502 OK.
Numerics rechecked: Q402, Q408, Q419-421, Q445-446, Q457 (kappa tables), Q410, Q403, Q469. No figures added.
Added \providecommand{\glossa}[2]{#1} after the \qref line (was missing; harmless if duplicated).
