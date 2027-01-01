# Audit log a_ch33_8 (ch33, qa 351-395: JQ33#7 .. AQ2C#11)
Numbers rechecked in numpy/scipy/sympy: Chow table, AUC 0.9375, Wilson/shrinkage values, selection rates, loss bounds, corridor values, MAPE/ETA constants, Weibull age replacement, power, Hilbert QR, delivery-time table, empowerment.
## Substantive errors
- AQ2C#3 (351+... parsing): ratio of the two parses explained wrongly ("0.4 vs 0.6*0.2"); correct is 0.4 vs 0.2 after cancelling the common 0.6. FIXED.
- AIQF#45: Lerner rule stated as mark-up over cost = 1/eps; it is margin over price (p-c)/p = 1/eps. FIXED. Profit sentence also fixed.
- AIQF#46: ratio 0.59 -> 0.58 (computed 0.0701/0.1200). FIXED.
- AIQJ#12: optimal age T* 185 -> 183 days (numerical minimum). FIXED.
- AIQH#1: "loss >= ln K - something" for wrong example replaced by correct p_y<1/2 so loss>ln 2. FIXED.
- AIQI#7: cheater detection 63% -> 61% with the assumed log-sd 0.49 stated. FIXED.
- JQ#13: guarantee is for squared distances; stated. FIXED. JQ#15: identity only tied-least-likely. FIXED. JQ#12: Pearson-zero statement made population/sample precise. FIXED.
## Per question (order 351..395)
351 JQ7 GLOSS+1 (marginal class frequencies); 352 JQ8 OK; 353 JQ9 GLOSS+1 (calibrated); 354 JQ10 GLOSS+1 (AUC); 355 JQ11 OK; 356 JQ12 FIXED; 357 JQ13 FIXED, GLOSS+1 (union bound); 358 JQ14 GLOSS+1 (Beta prior); 359 JQ15 FIXED; 360 JQ16 OK;
361 AIQF44 CLARIFIED (MAD definition); 362 AIQF45 FIXED; 363 AIQF46 FIXED; 364 AIQF47 OK; 365 AIQH1 FIXED; 366 AIQH2 FIXED (closed form p*=2-sqrt2 now derived, removed "did not derive"), GLOSS+1 (state aliasing); 367 AIQH3 CLARIFIED (q formula symbols), GLOSS+1 (second-price auction); 368 AIQH4 GLOSS+1 (propensity); 369 AIQH5 OK; 370 AIQH6 OK;
371 AIQH7 FIXED (3.3% -> about 3%); 372 AIQH8 OK; 373 AIQH9 GLOSS+1 (two-tower); 374 AIQI1 OK; 375 AIQI2 OK; 376 AIQI3 OK; 377 AIQI4 GLOSS+1 (product quantisation); 378 AIQI5 OK; 379 AIQI6 OK; 380 AIQI7 FIXED;
381 AIQJ12 FIXED, GLOSS+1 (Weibull); 382 Q635 OK; 383 Q650 CLARIFIED (slip channel); 384 Q674 CLARIFIED (causal factorisation); 385 AQ2C1 OK; 386 AQ2C2 OK; 387 AQ2C3 FIXED; 388 AQ2C4 OK; 389 AQ2C5 OK; 390 AQ2C6 OK;
391 AQ2C7 OK; 392 AQ2C8 OK; 393 AQ2C9 OK; 394 AQ2C10 OK; 395 AQ2C11 OK.
Not rerun (quoted simulation results left as in text): JQ10 forest AUC, AIQH3/H4/H5 tables, AIQI1/I5/I6 experiments, AQ2C5/C6/C11.
Figures: none.
