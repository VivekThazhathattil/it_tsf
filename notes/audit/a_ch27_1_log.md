# a_ch27_1 log (ch27, questions 1-43; Q43 = ch27:more3-mixing)
Added `\providecommand{\glossa}[2]{#1}` after the first `\end{keybox}`/`\qref` line (no `\gloss` providecommand existed). No figures added, no existing figure changed. Numbers rechecked in numpy/scipy (OS Chebyshev, transient growth, Falkner-Skan, BF matrix, 2-variable model): all agreed except those listed.

## Substantive errors (fixed)
- Q8 (fjortoft): derivation said "multiply by (c_r-U_s) and add": wrong sign; now (U_s-c_r).
- Q24 (rb): minimisation step "2a^2=pi^2+a^2" gives a^2=pi^2, not pi^2/2; correct is 3a^2=pi^2+a^2.
- Q24: room convection Ra "~1e10 per K" wrong; 104 x 300^3 = 3e9 per K.
- Q25 (tc): narrow-gap Ta_c=1708 and "same as Rayleigh-Benard" is not right (Taylor 1695, close but different driving); rewritten, flagged from memory.
- Q15 (squire): "growth rate larger by 1/cos(theta) than any oblique wave of same total wavenumber" misstated; rewritten correctly (2D wave at reduced Re has omega_i/cos(theta); at true Re larger when c_i increases with Re).
- Q5 (energy): Re_E attribution (Orr 1907 vs Joseph 1966) corrected/flagged from memory.
- Q36 (recdefs): "33% error" and "1.3-2.6" corrected to factor 3/2 and 1.4-2.6.
- Q12 (tanh): lambda 14.2 -> 14.1 delta (2 pi/0.444), example numbers e^1.34=3.8, ~210.

## Per question
1 CLARIFIED+GLOSS+2 (Lyapunov, amplify a disturbance); pipe "proven" -> "found numerically"; Couette 325 flagged from memory.
2 OK (c=0.23753+0.00374i verified).
3 OK (saddle, edges, numbers verified).
4 OK (exact k=0.556-0.1005i verified, 5%).
5 FIXED (Re_E attribution, flagged) + GLOSS+1 (Poincare inequality); crude bound verified (pi^2/2).
6 OK (derivation, signs checked).
7 OK. 8 FIXED (sign of multiplier) + added explicit stable example U=y^3 (promised in the title, missing in text).
9 OK (dispersion, numbers 15.7, 0.064 s, 21.7 verified).
10 CLARIFIED (wind ripple threshold flagged from memory); numbers 369, 53.1, 6.66 verified.
11 OK (Miles-Howard transformation, numbers checked).
12 FIXED (14.1) + Ho & Huerre Strouhal flagged from memory.
13 GLOSS+1 (parallel-flow approximation); equations verified.
14 OK (Poiseuille critical point, Couette c=0.605-0.119i verified).
15 FIXED (Squire statement); example checked.
16 OK (Poiseuille numbers; example 215x verified). 17 OK. (Re_E pipe 81.5, Pfenninger, Gaster 1975 reference are from the author/memory; not independently verified.)
18 GLOSS+1 (non-normal); 2-variable model 625.3 at t=0.693 verified; Gmax 1166 (t=140), 196 (t=75) reproduced.
19 OK (table scaling 4.00 verified). 20 OK (resolvent figures not recomputed).
21 CLARIFIED (heading, wording); Abu-Ghannam-Shaw table verified.
22 GLOSS+1 (edge state); Nagata 125 etc. quoted values not rechecked.
23 CLARIFIED (duplicated phrase); numbers verified.
24 FIXED x2 + GLOSS+2 (exchange of stabilities, Boussinesq); water/air numbers verified.
25 FIXED (Ta_c); example eta=0.5 arithmetic verified.
26 GLOSS+1 (Hopf bifurcation); t_1/2 numbers verified.
27 OK (Williamson formula values verified).
28 OK (Gortler derivation and numbers verified). 29 OK (Mack fit, N values, conversions verified).
30 OK (Lorenz r_H, logistic superstable values verified).
31 GLOSS+1 (cat's eyes); jump formula, separatrix 0.622 vs 0.632 verified.
32 OK (closure numbers consistent). 33 OK (normal forms, numbers verified).
34 OK (Falkner-Skan f''(0), H recomputed: 0.1286/3.30, 0.4696/2.59, 0.7748/2.36, 1.2326/2.22).
35 CLARIFIED (wording); dispersion relation re-derived, 0.6392 and 0.2012 verified.
36 FIXED (see above). 37 OK.
38 OK (budget numbers consistent; upper branch near 3e4 at alpha=1 verified roughly: c_i changes sign between 3e4 and 4e4).
39 OK (mu, g, eigenvalues verified).
40 OK (lambda(K) values 0.00248, 0.00961, 0.03406, max 0.0811 at K=0.429, lambda(0.4)=0.0800 verified).
41 FIXED/CLARIFIED: sinuous neutral point is exactly alpha b=2 (phi=sech^2, c=2U0/3, verified analytically), replaced "numerical 1.95".
42 OK (derivation, numbers verified).
43 CLARIFIED (sanity check (ii) was meaningless, replaced by Howard bound; Re=4 growth 0.0569 -> ~0.057, recomputed 0.1056 at Re=10, 0.0576 at Re=4); 133/0.1785 verified.

Totals: errors fixed 8 (plus 4 smaller wording/number corrections), glosses 10, figures 0.
Doubtful, left for user: Gaster 1975 reference details, Re_E=81.5 pipe, Couette Re_exp quoted values, Nagata/Faisst thresholds, figure-derived numbers in Q20, Q29 (not recomputed).
