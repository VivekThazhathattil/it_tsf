# Audit log a_ch34_10 (ch34, qa blocks 442-490 = AIQC#20 .. AIQD#27)

Numerics re-run in scratchpad (a_ch34_10_chk.py): Q444 cost table, LoRA spectra, factor-averaging 71%, int4/NF4 MSE and block sizes, GRPO baseline simulation, DPO displacement toy, PRM/ORM simulation, BT slope (Delta variance 4), forward/reverse KL fit, static-batching utilisation, best gamma, softmax saturation, goodput optimum. All other arithmetic checked by hand.

## Substantive errors found
- 459 (AIQC#37): "p_o=0.7 corresponds to a~0.77" wrong; solving a^2+(1-a)^2=0.7 gives a=0.816. FIXED.
- 475 (AIQD#12): "up to B~60 the step time grows only by KV reads, later compute limit" wrong; t_comp=t_mem at B~240 (table already consistent with that). FIXED.
- 464 (AIQD#1): static batch said to last "close to the cap of 2000"; simulation gives mean max about 1000 tokens (4.5x mean). FIXED.
- 450 (AIQC#28): the 34 sbdL activation formula excludes the s x s attention scores; the caveat "attention without fused kernels" was backwards. FIXED.
- 446 (AIQC#24): erf argument ambiguous (40/sigma sqrt2); rewritten with explicit brackets and half-widths. FIXED.

## Per question
442 OK (0.21/0.026/0.003 verified)
443 OK
444 GLOSS+1 (calibrated); table verified
445 OK
446 FIXED (erf notation), GLOSS+1 (DOM)
447 OK
448 OK (sequences, limits verified)
449 OK (break-even 96k verified)
450 FIXED (activation formula caveat)
451 CLARIFIED (index range i=0..511, toy setup: d=512, unit learning rate); numbers verified
452 OK (71.8%)
453 OK (0.0116/0.0085, block sizes verified)
454 OK (GRPO simulation reproduced: 0.158, 0.343, 0.44)
455 OK (lr 0.5, 300 steps: margin 0.63, pi(w)=0.0035, pi(o)=0.9955)
456 CLARIFIED ("my first test" -> "this test"); numbers verified
457 OK
458 OK (slopes 0.64/0.42/0.26 for Delta variance 4)
459 FIXED (a~0.82), GLOSS+1 (Cohen's kappa)
460 OK (LSH numbers verified by hand)
461 OK
462 OK
463 OK (forward KL: sd 3.08, KL 0.79; reverse: mean -3.0, sd 0.70, KL 0.693)
464 FIXED (max length wording)
465 OK
466 OK (best gamma 6, speed-ups verified)
467 OK (n-gram measurement not re-run, from book text)
468 OK
469 OK
470 OK
471 GLOSS+1 (SNR); BF16/FP16 gap 18 dB verified
472 OK (toy not re-run)
473 OK
474 GLOSS+1 (arithmetic intensity); numbers OK
475 FIXED (B~240)
476 CLARIFIED (4.6 MB is per GPU for 160 all-reduces)
477 OK (expert-coverage formula and imbalance s=0, 0.5 reproduced; s=1 not re-run)
478 OK
479 OK
480 CLARIFIED ("one random draw per row"; re-run with averages differs in detail, e.g. entropy at g=3)
481 OK (accumulation numbers vary with seed; qualitative behaviour reproduced)
482 OK
483 OK (optimum T=851 s, g=0.654; other cases verified)
484 OK
485 OK
486 OK
487 GLOSS+1 (memory-mapped); SNR figures not re-run
488 OK
489 OK
490 OK

Totals: 5 errors fixed, 3 clarified, 6 glosses, 0 figures.
Doubtful, left for user: AIQD#8 SNR table values for FP4/INT4/E5M2 and AIQD#24 block-format SNR not re-run; AIQD#4 n-gram measurement on book text not reproduced.
