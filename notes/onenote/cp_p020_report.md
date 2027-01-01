# cp_p020 report (items P456..P484)
WROTE P456 -> ch03:cp-p456
WROTE P457 -> ch03:cp-p457
DUP P458 -> ch08:fig-univ
WROTE P459 -> ch03:cp-p459
WROTE P460 -> ch03:cp-p460
DUP P461 -> ch22:iq-15 (bias of divisor n/n-1 and MSE comparison; general divisor d)
DUP P462 -> ch22:fisherkl (D(p_theta||p_theta') ~ J delta^2/2 expansion)
WROTE P463 -> ch22:cp-p463
WROTE P464 -> ch22:cp-p464
WROTE P465 -> ch03:cp-p465
WROTE P466 -> ch22:cp-p466
WROTE P467 -> ch03:cp-p467
WROTE P468 -> ch03:cp-p468
WROTE P469 -> ch03:cp-p469
WROTE P470 -> ch03:cp-p470
WROTE P471 -> ch03:cp-p471
WROTE P472 -> ch22:cp-p472
WROTE P473 -> ch03:cp-p473
WROTE P474 -> ch22:cp-p474
WROTE P475 -> ch20:cp-p475
DUP P476 -> ch08:fig-stirling (type-class size via Stirling, (1/n) log multinomial -> H)
WROTE P477 -> ch03:cp-p477
WROTE P478 -> ch03:cp-p478
WROTE P479 -> ch22:cp-p479
WROTE P480 -> ch03:cp-p480
WROTE P481 -> ch03:cp-p481
DUP P482 -> ch09:fig-gibbs
WROTE P483 -> ch03:cp-p483
WROTE P484 -> ch20:cp-p484

Counts: WROTE 24 (ch03: 16, ch20: 2, ch22: 6), DUP 5, SKIP 0.
Corrections/caveats:
- P459: the claim with ">=" constraints is false in general (grid-search counterexamples, e.g. a P1 constraint active at P* inactive at R*); proved for equality (linear) families and stated the condition. Verified numerically.
- P475: the textbook upper bound n! <= n (n/e)^n fails for n<=6 (n=2: 2 > 1.08); proved n! <= e n (n/e)^n for all n instead, noted n(n/e)^n holds for n>=7.
- P463: no unbiased estimator of the exponential rate exists from one sample; noted.
- P467: both D(p1||p2) and D(p2||p1) equal 1/4 bit here.
- All numbers verified with notes/onenote/cp_p020_verify.py (run from another cwd, /tmp, since numpy not importable with -I).
- P461/P462/P476/P482 judged duplicates (same result); P461 is the closest call.
