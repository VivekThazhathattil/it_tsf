# Audit log a_ch34_9 (ch34, qa blocks 393-441 = AIQB#9..#38, AIQC#1..#19)

## Substantive errors / inconsistencies (fixed)
- 405 (AIQB#13): nDCG@10 was 0.619, which uses IDCG over only the 3 retrieved relevant docs; with the 4 relevant docs stated, DCG=1.319, IDCG=2.562, nDCG=0.515. Fixed, convention noted.
- 421 (AIQB#23): segment bounds "~20" and "~30" corrected to 5x3=15 and 3x9=27 (fan-out 4 and 10).
- 424+ (AIQC#6): toy constrained-decoding numbers (4.2%, 25%) did not match the stated per-step probabilities (0.67^9=0.03; 0.82^9=0.17). Recomputed with N(0,1) background logits: 12% and 31%; text now states both and that the figure is setup dependent.

## Per question
- 393 (B#9) CLARIFIED (recall@k defined, recipe numbers flagged as typical values); arithmetic verified.
- 394 (B#10) OK.
- 395 (B#11) CLARIFIED (cascade stages 1000->100->10 made explicit; ANN, BM25 spelled out; MaxSim explained); all FLOP/byte numbers verified.
- 396 (B#12) OK (toy, not rerun).
- 397 (B#13) FIXED nDCG; CLARIFIED (IDCG, nDCG defined); GLOSS+1 (paired bootstrap); sample sizes 385/1068 verified.
- 398 (B#14) GLOSS+1 (Wilson interval); 149/299 and [2.3%,6.9%] verified.
- 399 (B#15) OK.
- 400 (B#16) GLOSS+1 (extreme-value effect); recall values 0.575/0.185/0.032/0.004 reproduced.
- 401 (B#17) OK (powers verified).
- 402 (B#18) OK (FLOPs, KV cache bytes verified).
- 403 (B#19) OK.
- 404 (B#20) OK.
- 405 (B#21) OK (over-fetch K=28/76/311/1568 reproduced).
- 406 (B#22) OK.
- 407 (B#23) FIXED segment counts.
- 408 (B#24) OK.
- 409 (B#25) OK (lognormal simulation reproduced within noise: sum p95 about 1293-1297, total p95 about 1155-1158, shard max medians/p99 match).
- 410 (B#26) CLARIFIED (HNSW named/linked); memory numbers verified.
- 411 (B#27) OK.
- 412 (B#28) OK (Beta shrinkage verified).
- 413 (B#29) OK (layer counts, bytes verified).
- 414 (B#30) OK.
- 415 (B#31) OK (compression and MAC counts verified).
- 416 (B#32) OK (JL numbers verified).
- 417 (B#33) GLOSS+1 (Hamming distance).
- 418 (B#34) GLOSS+1 (Hotelling T^2); FLOP count verified.
- 419 (B#35) OK.
- 420 (B#36) GLOSS+1 (Zipf's law); LRU hit rates reproduced (0.403/0.583/0.755).
- 421 (B#37) OK.
- 422 (B#38) OK (870 queries verified).
- 423 (C#1) OK (0.36 -> 0.67 verified).
- 424 (C#2) OK.
- 425 (C#3) GLOSS+1 (prompt caching); token totals and all dollar figures (0.20/0.64/3.39; 0.079/0.177/0.616) reproduced.
- 426 (C#4) OK.
- 427 (C#5) OK.
- 428 (C#6) FIXED toy numbers (see above).
- 429 (C#7) OK.
- 430 (C#8) OK (toy, not rerun).
- 431 (C#9) OK.
- 432 (C#10) OK.
- 433 (C#11) OK (Amdahl and 156000 token total verified).
- 434 (C#12) OK (scores verified).
- 435 (C#13) OK.
- 436 (C#14) OK (posterior 0.79 verified).
- 437 (C#15) OK.
- 438 (C#16) GLOSS+1 (taint tracking).
- 439 (C#17) OK (base-rate precisions verified).
- 440 (C#18) OK.
- 441 (C#19) OK (pass@k, interval half-widths verified).

No figures added. Unreproducible toy runs left as stated by the author: B#12, B#17 geometry, B#27, B#29, B#30, B#34 adapter/Hotelling p-values, B#37, C#8.
