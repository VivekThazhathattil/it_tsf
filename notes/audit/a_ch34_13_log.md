# Audit log a_ch34_13: ch34, qa blocks 589-637 (ai-f39 ... ai-h14)

## Substantive errors fixed
- 610 (ai-g2): FLOP count dimensionally wrong (projection cost written 6tD instead of 6tD^2). Recomputed: no cache 2.45e14, cache 2.3e11, ratio ~1.0e3 (was 2.19e13 / 1.64e10 / 1.3e3).
- 635 (ai-h12): "34 s b d bytes per layer without recomputation" holds only with flash attention / selective recomputation (score matrices not stored); condition added.
- 601 (ai-f51): "bound" eps*T^2/2 was below the simulated mean at T=10; exact sum eps*T(T+1)/2 used, table recomputed (0.53/10.9/37.2/114.3 vs bounds 0.55/12.75/50.5/201).
- 625 (ai-h2): text said larger gamma equilibrates within ~50 steps; table shows only gamma=0.05 does (0.01 needs a few hundred). Fixed.
- 599 (ai-f49): exact binomial p for 200 vs 229 is 0.176, not 0.19. Fixed to 0.18.
- 604 (ai-f54): jitter numbers 0.155/0.038 not reproducible; recomputed 0.14/0.033 (m=0.05), decay parameter now stated.

## Per question
589 GLOSS+1 (disparity), symbols defined; numbers OK
590 GLOSS+1 (focal loss); numbers OK (11.6% is the two-sided 95% bound)
591 GLOSS+1 (confident learning); n=3011 OK
592 GLOSS+1 (AUC), KS defined; numbers plausible (KS D~0.119 theory)
593 OK (re-run with other seed gives same picture, noted)
594 OK (precision/upload numbers recomputed)
595 OK (code logic checked)
596 OK
597 OK (sizes recomputed)
598 GLOSS+1 (rule of three); 2.7e8 mi, 27 yr OK; 1.1e-8 flagged from memory already
599 FIXED p-value
600 CLARIFIED (camera sigma 1 m wording, camera weight at 100 m <0.2%); Doppler 5.13 kHz OK
601 FIXED + GLOSS+1 (DAgger)
602 GLOSS+1 (domain randomisation)
603 CLARIFIED cloud latency (380 ms = cloud path replaces onboard model; previously read as additive 480 ms)
604 FIXED numbers
605 GLOSS+1 (Clopper-Pearson); intervals and n=293 recomputed OK
606 OK
607 OK (success numbers recomputed)
608 OK (stopping distances, v_max=1.46 OK)
609 OK (code and shape logic checked; 0.95 relative change not re-run)
610 FIXED, CLARIFIED (q_i,k_i defined)
611 OK (merge order traced by hand; timing numbers not re-run)
612 GLOSS+1 (nucleus); probabilities and T=0.5 case recomputed OK
613 OK (simulation counts not re-run)
614 OK (memory numbers recomputed)
615 OK (chunk count 10 checked by hand)
616 OK
617 OK
618 OK (Luhn checks recomputed: 4111... passes, 1234... fails)
619 OK (win rates 0.618/0.819/0.717 reproduced analytically)
620 OK
621 GLOSS+1 (reciprocal rank fusion), rank defined
622 OK
623 OK
624 OK (binomials recomputed)
625 FIXED
626 CLARIFIED + GLOSS+1 (speculative decoding); tokens/step and speed-ups recomputed OK
627 OK
628 OK (mask and positions checked)
629 OK (vocabulary arithmetic recomputed)
630 OK (0.34, carry probabilities checked)
631 OK (table recomputed exactly)
632 OK
633 OK
634 OK (table recomputed by hand)
635 FIXED + CLARIFIED (m defined) + GLOSS+2 (ZeRO-1, bubble); all other numbers checked
636 GLOSS+1 (temperature sampling); table recomputed OK
637 OK (simulation re-run, agrees within sampling noise)

Figures: none added.
