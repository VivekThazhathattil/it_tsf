# Audit log a_ch20_9: ch20 qa blocks 401-450 (P64 ... notebook P34)
All numerical claims re-checked by numpy/scipy simulation or exact formula unless noted.
## Substantive errors found (fixed)
- 415 (IQ20#11): "5 sigma once per minute = about 100 times heavier than Gaussian" is wrong: 1.67e-5 / 5.73e-7 = 29. FIXED to about 30.
- 424 (JQ20#3): median payoff said to be 4; it is 2 (P(payoff<=2)=1/2); 4 is the 75% quantile / log-utility certainty equivalent. FIXED in two places.
- 404 (P67): step "monotone in N" applied to sup|S_k-S_N|, which is not monotone. FIXED using the oscillation sup_{j,k>=N}|S_j-S_k|.
- 427 (JQ20#6): moment list of 6 numbers labelled k=1..5; FIXED to k=0..5.
## Per question
401 P64 GLOSS+1 (rescaled range); numbers OK
402 P65 OK (median |r|=0.43, 65.9% above 0.3 confirmed)
403 P66 GLOSS+1 (Wiener-Khinchin); partial sums 12.2/200/3184, sum 9.5 confirmed
404 P67 FIXED (monotone step), GLOSS+1 (almost surely)
405 IQ1 FIXED/CLARIFIED (Jacobian is that of the inverse map), GLOSS+1 (inverse-transform sampling)
406 IQ2 OK (typo "an K-bin" fixed)
407 IQ3 OK
408 IQ4 OK (refined Gaussian formula 3.27/4.40 recomputed)
409 IQ5 OK
410 IQ6 OK (Le Cam distances 0.00075, 0.040 confirmed)
411 IQ7 OK
412 IQ8 GLOSS+1 (hazard)
413 IQ9 OK (H(two dice)=3.274 bits)
414 IQ10 OK (entropies 0.884, 0.952, 0.601 recomputed)
415 IQ11 FIXED (factor 100 -> 30)
416 IQ12 OK
417 IQ13 OK (G=1.5164, rho=0.3405)
418 IQ14 CLARIFIED (effective sample size formula defined); variance-reduction SEs confirmed (0.0028, 0.0015, 8e-8)
419 IQ15 CLARIFIED (vague "waiting time doubles" replaced by exact n/m statement)
420 IQ16 OK
421 IQ17 OK (h(mixture)=0.6676 confirmed)
422 JQ1 OK
423 JQ2 GLOSS+1 (equidistributed); lognormal digit fractions confirmed
424 JQ3 FIXED (median, see above)
425 JQ4 OK
426 JQ5 FIXED (simulated sd 3.14 -> 3.08)
427 JQ6 FIXED (k range)
428 JQ7 OK
429 JQ8 OK
430 JQ9 OK
431 JQ10 OK
432 JQ11 OK
433 JQ12 FIXED/CLARIFIED (question said "almost all volume" within 1% for d=100, but the fraction is 63%; reworded)
434 JQ13 OK (lower-bound derivative identity verified symbolically by hand)
435 JQ14 OK (Peres simulation figure 0.869 quoted not rerun)
436 JQ15 FIXED (wording "forty times smaller" made unambiguous; NB tail 0.0385 vs 0.00092, chi2 p confirmed)
437-449 notebook P18-P32: OK
450 notebook P34 OK
Figures: none. Not rerun: Hurst R/S numbers (401), Peres yield (435).
