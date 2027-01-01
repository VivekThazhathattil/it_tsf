# cp_p021 report (items P485..P506)
WROTE P485 -> ch06:cp-p485
WROTE P486 -> ch20:cp-p486
WROTE P487 -> ch02:cp-p487
WROTE P488 -> ch20:cp-p488
WROTE P489 -> ch06:cp-p489
WROTE P490 -> ch06:cp-p490
WROTE P491 -> ch06:cp-p491
WROTE P492 -> ch06:cp-p492
WROTE P493 -> ch02:cp-p493
WROTE P494 -> ch06:cp-p494
WROTE P495 -> ch02:cp-p495
WROTE P496 -> ch06:cp-p496
WROTE P497 -> ch02:cp-p497
WROTE P498 -> ch06:cp-p498
WROTE P499 -> ch06:cp-p499
DUP P500 -> ch02:cp-p487 (same batch; P487(b) is exactly R0=1, R1=1/2 max entropy rate, 1.840 bits)
WROTE P501 -> ch02:cp-p501
WROTE P502 -> ch23:cp-p502
DUP P503 -> ch02:cp-p493 (same batch; identical text)
DUP P504 -> ch06:cp-p494 (same batch; P494 covers (a),(b))
WROTE P505 -> ch02:cp-p505
WROTE P506 -> ch06:cp-p506

Counts: WROTE 19, DUP 3, SKIP 0. No existing site question duplicates any item (site only has generic max-entropy questions: dice/mean, kurtosis constraint, Boltzmann).
Chapters: ch02 x6, ch06 x10, ch20 x2, ch23 x1.
Caveats / corrections (source answers were all empty, so no corrections to the user's text):
- P487/P500: source "EXiXi+1 = 12" read as 1/2 (consistent with P500/P501).
- P495(b): no closed form found; upper bound log3-alpha (data processing) is attained only at alpha=0 and alpha=log3; intermediate maxima are from numerical optimisation (table in the answer), stated as such.
- P499: the max-entropy form exp(l0+l1 e^{-x}) is not normalisable on [0,inf) or R; answer says no maximiser there (sup infinite) and gives bounded-support example. Domain was not specified in the source.
- P502: garbled "3/5, 2/5" restored from the derivation (kinetic 3/5, potential 2/5); Z>=0 assumed.
- P486: source's infinite index set i=1,2,... replaced by i=1..m constraints.
- Numerics verified in notes/onenote/cp_p021_verify.py and cp_p021_verify2.py. No figures.
