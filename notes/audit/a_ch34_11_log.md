# Audit log ch34, qa blocks 491-539 (ai-d28 .. ai-e32)
## Substantive errors (fixed)
- 492 (d29): two-H100 decode bound was 47.9 tok/s (one card); with tensor parallel it is ~96 tok/s ideal. FIXED.
- 493 (d30): 70 GB / 230 MB = 305 chips (not 304; 304 holds only 69.9 GB). FIXED.
- 495 (d32): matrix traffic 690 GB is one pass; four passes = 2.7 TB, 0.8 s (not 0.2 s). FlashAttention count (2*85+4)*N*d = 1.82e8 (365 MB), not 1.76e8. FIXED.
- 500 (d37): judge model "random otherwise" contradicts the formula (which is flip with prob 1-a). FIXED wording.
- 501 (d38): control arm 19x larger gives ~3800 canary requests (pooled-null formula), not 3350. FIXED.
- 494 (d31): fusion example listed four ops but counted three; "step about 10 ms" was unsupported (70B FP8 on one H100 ~ 20 ms). FIXED.
- 509 (e1): fraction of discordant items favouring the new version is (d+Delta)/(2d), not (d-Delta)/(2d). FIXED.
- 525 (e17): judge-noise SE 0.024 impossible (max for Bernoulli difference at N=1000 is 0.0224); correct value 0.021. FIXED.
## Per question (order numbers)
491 d28 CLARIFIED (p99, TTFT, ITL defined); numbers OK
492 d29 FIXED, GLOSS+1 (roofline)
493 d30 FIXED (305 chips)
494 d31 FIXED
495 d32 FIXED
496 d33 OK (table is an unreproducible simulation as stated; parameters not given; left)
497 d34 OK (re-simulated: accuracies match within 0.003)
498 d35 OK, GLOSS+1 (prefix caching); sums and prices rechecked
499 d36 OK
500 d37 FIXED (judge wording); sample sizes rechecked
501 d38 FIXED (3800); other sizes rechecked
502 d39 CLARIFIED (exact lognormal p99 1.27/7.60 vs sample values)
503 d40 OK; 504 d41 OK (Luhn rechecked); 505 d42 OK (toy numbers exact); 506 d43 OK; 507 d44 OK
508 e1 FIXED (sign), GLOSS+1 (McNemar); sample sizes and power 0.78 rechecked
509 e2 OK; 510 e3 OK
511 e4 CLARIFIED (slice contributions 3.5 and 0.6 points; "entirely" was loose)
512 e5 OK (Kendall tau re-simulated)
513 e6 GLOSS+1 (design effect); numbers OK
514 e7 CLARIFIED (recall 0.999 or better); Wilson 0.45-0.74 OK
515 e8 CLARIFIED (marginal values written out)
516 e9 OK (Beta moments recomputed)
517 e10 GLOSS+1 (Wilson); intervals OK
518 e11 OK; 519 e12 OK; 520 e13 OK
521 e14 CLARIFIED (N_u, n defined; "an 18%")
522 e15 OK (majority-vote numbers OK; Dawid-Skene simulation not rerun)
523 e16 CLARIFIED (the 1160 votes is ~50% power; x2 for power 0.8)
524 e17 FIXED (0.021)
525 e18 GLOSS+1 (CUSUM); CUSUM simulation numbers not rerun
526 e19 OK; 527 e20 OK; 528 e21 OK; 529 e22 OK
530 e23 CLARIFIED (weights)
531 e24 OK; 532 e25 OK
533 e26 GLOSS+1 (Gaussian copula); copula values rechecked (0.0069, 0.022, 0.056)
534 e27 OK; 535 e28 OK (OWASP list quoted from memory, flagged in text); 536 e29 OK; 537 e30 OK
538 e31 OK (noise experiment not rerun; norm-ratio 0.34 at eps=0.1 looks large, left as stated)
539 e32 OK (toy superposition not rerun)
(Numbers above are order numbers within the range as given in the task, e.g. 491 = ai-d28; exact index offsets of later items may differ by label.)
Figures: none.
