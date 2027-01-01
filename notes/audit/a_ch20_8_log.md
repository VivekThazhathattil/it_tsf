# Audit log a_ch20_8 (ch20, qa blocks 351-400: C2-Tp032-4 ... PS#P60)

All numbers recomputed (scipy/numpy or by hand): joint-density example, conditional mean/MMSE, sample-variance formulas, arcsine law, entropy numbers, Lebesgue construction table, master-equation example, increment covariance, fGn table, She-Leveque exponents, heavy-tail table: all correct.

## Substantive errors / ambiguities fixed
- 400 (PS#P60): "exponent 1.5 instead of 2" was ambiguous (density vs tail exponent); now stated as tail exponents, variance of the example noted infinite, mean-infinite case added.
- 366 (PS#P3): equality in Fatou claimed for "uniformly integrable" alone; needs a.s. convergence too. Fixed.
- 378 (PS#P16): heading "Every sigma-algebra is natural of some variable" overclaimed; rewritten with the countably-generated condition.
- 397 (PS#P38): "single big jump" asserted for all heavy-tailed variables; restricted to power-law/subexponential tails.
- 393 (PS#P32): symbol clash, rho used for density and for correlation; density now rho_fl.

## Per question
351 OK
352 FIXED/CLARIFIED (rho_fl vs rho; "second-order structure" and effective-N sentence clarified), GLOSS+1 (discriminant)
353 OK
354 OK
355 OK
356 OK
357 GLOSS+2 (ergodic, integral time scale)
358 GLOSS+1 (push-forward measure)
359 OK
360 OK
361 OK
362 OK
363 OK
364 OK
365 CLARIFIED (awkward sentence about MCT proof)
366 FIXED (Fatou equality), GLOSS+1 (uniformly integrable)
367 OK
368 OK
369 OK
370 OK
371 OK
372 OK
373 OK
374 OK
375 OK
376 CLARIFIED (row vs column convention in example)
377 OK
378 FIXED (see above)
379 OK
380 OK
381 OK
382 GLOSS+1 (hazard rate)
383 OK
384 OK
385 GLOSS+1 (Holder continuous)
386 OK
387 OK
388 OK
389 OK
390 OK
391 GLOSS+1 (quadratic variation)
392 GLOSS+1 (local martingale)
393 FIXED (symbol clash), CLARIFIED
394 OK
395 OK
396 OK
397 FIXED (subexponential qualifier)
398 OK
399 OK
400 FIXED (tail exponent)

Totals: 5 errors/ambiguities fixed, ~4 clarified, 9 glosses, 0 figures (none needed; existing figures kept).
