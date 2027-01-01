# Audit log: ch34, qa blocks 540-588 (AQE#33 .. AIQF#38)
## Substantive errors (fixed)
- 568 (AIQF#11): mu-law/linear SNR numbers did not reproduce; recomputed (Laplacian, clipped, 256 levels): linear 42.6/22.9/12.8 dB, mu-law 37.0/37.3/35.7 dB at -10/-30/-40 dB; text and conclusion rewritten (linear is better for loud talkers).
- 579 (AIQF#31): arithmetic intensity at fp16 is about 1 FLOP/byte, not 2; fixed.
- 588 (AIQF#38): independent-sample size 6,340 -> about 6,500 (recomputed 6,509); defined p-bar, z values, delta.
- 546 (AQE#39): paraphrase z values were unexplained; they follow ~(1-q)^2 z (replaced token also breaks next token's hash seed); added.
- 584 (AIQF#36): Merkle demo said 100 files "rehashed"; actually ~200 stored hashes compared; fixed.
- 557 (AIQF#6): late fractions rounded (1.7% not 1.8% at 40 ms; 0.30%, 0.001%).
## Per question
540 (AQE33) CLARIFIED (quasi-identifier defined); numbers verified.
541 OK (SISA numbers verified).
542 (AQE35) GLOSS+1 (breakdown point), CLARIFIED (xbar, sigma); error numbers verified by simulation.
543 OK. 544 OK.
545 (AQE38) GLOSS+1 (Polya urn).
546 (AQE39) FIXED/CLARIFIED (see above); z tail 3.2e-5 verified.
547 OK. 548 (AQE41) CLARIFIED (7.9 t case); arithmetic verified.
549 OK (binomial numbers verified). 550 OK (7.9 note: simulation 0 / 4 / 13 plausible).
551 (AIQF1) OK (sum 1407 verified). 552 OK (lognormal survival verified). 553-555 OK.
556 (AIQF5) OK. 557 (AIQF6) GLOSS+2 (jitter buffer, head-of-line blocking), FIXED rounding.
558 OK. 559 (AIQF8) OK (WER examples verified). 560 OK (toy verified). 561 OK (mask fractions verified: 31.5%, 6.8%).
562 (AIQF11) FIXED, 563-565 OK. 566 (AIQF14) OK. 567 OK. 568 OK. 569 (AIQF17) GLOSS+1 (Erlang), numbers verified.
570-572 OK (token counts, KV memory verified). 573 OK. 574 (AIQF22) OK (contrastive numbers verified).
575 (AIQF23) OK (Gaussian DDIM re-run: 0.83/1.36/1.72/1.94, schedule-dependent, matches to rounding).
576 (AIQF24) CLARIFIED (mixture weights; share/entropy reproduced with equal weights).
577 (AIQF25) OK (cascade numbers reproduced exactly). 578 OK. 579-580 OK (compute chain verified).
581 (AIQF28) OK. 582 (AIQF29) OK (router numbers reproduced). 583 OK. 584 (AIQF31) FIXED + GLOSS+1.
585 OK. 586 OK. 587 OK. (post-filter binomials verified) 
No figures added.
