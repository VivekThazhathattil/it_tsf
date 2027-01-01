# a_ch34_6 log (ch34, qa blocks 246-294: ML13#22 .. ML17#1)
Substantive errors fixed:
- ML16#22: majority vote 0.754/0.904 -> 0.753/0.903 (recomputed).
- ML16#15: GPT-2 block sum 84.9e6 -> 85.1e6 (formula includes 13d biases; total 124.4M unchanged).
- ML16#36: exact search cost 3e12 -> 1.5e12 FLOP (2Nd).
- ML16#7: BM25 example said doc 2 was "long"; its length equals the average (numbers 1.050/0.357/0.953/0.357 verified).
- ML16#27: reordered vs paraphrase are not the same bag of words -> "almost the same".
- ML16#16: KV cache equals weights at batch ~6 (13.5/2.15), not 7.
- ML16#10: n-gram counts 34/30/22 exclude the whole-word vector (stated).
- ML16#37: removed unsupported turbulence analogy, replaced by a neutral picture.
Per question (tags): ML13#22 GLOSS+1 (reparameterisation); ML13#23 OK; ML13#24 OK; ML13#25 GLOSS+1 (covariate shift); ML13#26-29 OK (numbers rechecked: chain T_m, DAgger cost, seed gap);
ML15#26, #27 OK (parameter counts, receptive field, patching arithmetic recomputed); ML16#1-4 OK; ML16#5 GLOSS+1 (continuation probability); ML16#6 OK (tf-idf recomputed);
ML16#7 FIXED; ML16#8-9 OK; ML16#10 CLARIFIED; ML16#11-14 OK; ML16#15 FIXED; ML16#16 FIXED, GLOSS+1 (roofline); ML16#17,#18 OK; ML16#19 GLOSS+1 (Bradley-Terry), closed form re-verified;
ML16#20,#21 OK; ML16#22 FIXED; ML16#23-26 OK (naive Bayes, NER, BLEU recomputed); ML16#27 FIXED; ML16#28-35 OK (EM/F1, perplexity, ECE, McNemar, LoRA, quantisation arithmetic checked); ML16#36 FIXED; ML16#37 CLARIFIED; ML16#38 OK; ML17#1 OK (sRGB, YCbCr, HSV checked).
Not verifiable here (corpus/simulation numbers, quoted literature) left as the author flagged them. No figures added.
