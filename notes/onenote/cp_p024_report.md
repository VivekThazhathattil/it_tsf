# cp_p024 report (items P559..P582)
DUP P559 -> ch16:q-degbc (degraded BSC broadcast channel region, same result with p1,p2)
WROTE P560 -> ch04:cp-p560
WROTE P561 -> ch18:cp-p561
WROTE P562 -> ch16:cp-p562
WROTE P563 -> ch17:cp-p563
WROTE P564 -> ch16:cp-p564
WROTE P565 -> ch17:cp-p565
WROTE P566 -> ch16:cp-p566
WROTE P567 -> ch16:cp-p567
WROTE P568 -> ch17:cp-p568
WROTE P569 -> ch16:cp-p569
WROTE P570 -> ch17:cp-p570
WROTE P571 -> ch16:cp-p571
WROTE P572 -> ch16:cp-p572
WROTE P573 -> ch16:cp-p573
DUP P574 -> ch16:q-orth (derives FDMA sum rate, optimum lambda=P1/(P1+P2), equals MAC sum capacity)
WROTE P575 -> ch16:cp-p575
WROTE P576 -> ch16:cp-p576
WROTE P577 -> ch16:cp-p577
WROTE P578 -> ch16:cp-p578
WROTE P579 -> ch16:cp-p579
WROTE P580 -> ch17:cp-p580
WROTE P581 -> ch16:cp-p581
WROTE P582 -> ch17:cp-p582
Counts: WROTE 22, DUP 2, SKIP 0. Chapters: ch04 1, ch16 14, ch17 6, ch18 1 (ch16 count: P562,564,566,567,569,571,572,573,575,576,577,578,579,581 = 14).
Caveats: source answers all empty; every solution is mine, numbers checked in notes/onenote/cp_p024_verify.py (numpy/scipy).
- P560: used ones-vs-zeros header (needs p1+p2 != 1) instead of the hint's ones of different lengths (receiver cannot find the header end otherwise).
- P562: noiseless real channel, R1 unbounded; region R2<=1 bit, R1 any (my reading; exercise gives no answer).
- P567: assumed cascade structure X->Y1 (BSC a1), Y1->Y2 (BSC a2); figure missing in source. P559 treated as DUP of q-degbc on the same grounds.
- P575(b),(c): answer log M/(M+2) each for S and F (derived, with D at max rate log(M+2)).
- P577(a): interpreted "without disturbing" as decoding the new user first (rate C(P'/(mP+N))).
- P580(b): "(X^n,Y^n)" read as the original (Z1^n,Z2^n); residual 2q(1-q) bit/symbol, 0 for (U,V).
