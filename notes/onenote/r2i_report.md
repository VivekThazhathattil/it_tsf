# r2i report (ch33, ch34)
Staged file: notes/onenote/r2i.tex (16 questions ch33, 12 questions ch34; labels `chNN:jq-k`, tags `JQNN\#k`). No figures, no edits to chapters, no builds. Computations: scratchpad scripts (numpy 2.2.1, scipy 1.15.1, sklearn 1.6.1), all seeds fixed.
Existing titles (chapter, ml*.tex, iq7) were scanned; both chapters are already very dense (~345 questions each), so many standard topics (A/B, SRM, reservoir and Efraimidis-Spirakis weighted sampling, coupon collector, hashing, recsys design, NDCG, calibration, LoRA, RoPE, KV cache, DPO, quantisation, ZeRO...) were skipped as duplicates. I stopped at 16/12 because remaining candidates were duplicates or trivia.

## ch33 (jq-1..16)
1 BH FDR vs Bonferroni (simulated: BH FDP 0.049, 50.4 TP vs Bonferroni 14.9 TP)
2 Median-of-means for heavy tails (simulated t(1.5), t(1.2), outliers)
3 RankNet / LambdaRank (gradient verified by finite differences)
4 Bloom filter and count-min sketch (FP rate simulated 0.89% vs 0.82% theory)
5 Expected waiting time HH vs HT, Conway rule (simulated 5.97 / 4.01)
6 Vectorised pairwise distances in numpy, cancellation trap, memory/timing
7 Cohen's kappa (examples computed)
8 Secretary problem (simulated n=10, 100)
9 Selective prediction / Chow's rule, risk-coverage table (simulated)
10 Adversarial validation (AUC 0.48 vs 0.62; theory 0.638 for single feature)
11 AUC by ranks with ties in numpy (checked vs sklearn and pair count)
12 Pearson vs Spearman vs Kendall (monotone, outlier, parabola; simulated)
13 Johnson-Lindenstrauss (distortion std checked vs 1/sqrt(2k))
14 Ranking items with few ratings: Beta shrinkage vs Wilson bound (computed)
15 Naive shuffle bias vs Fisher-Yates (enumerated n=3 and simulated)
16 Errors-in-variables attenuation (simulated slopes)

## ch34 (jq-1..12)
1 Multi-head causal attention in numpy + leak test (run)
2 conv2d via im2col (checked vs loops, timing)
3 pass@k unbiased estimator (simulated bias)
4 Gradient accumulation and token-weighted loss (numeric check)
5 Adam vs SGD on ill-conditioned diagonal quadratic (iteration counts run)
6 Why symmetric/zero initialisation fails (run)
7 Online softmax / FlashAttention accumulation (checked to 1e-16)
8 Padding waste, bucketing, packing (simulated lengths, synthetic not a real corpus)
9 Transposed convolution checkerboard overlap counts (run)
10 LLM-as-a-judge biases and position-bias toy model, sample size (toy model is an assumption, labelled as such)
11 Softmax Jacobian / attention backward (checked vs finite differences)
12 Best-of-n KL = ln n - (n-1)/n (checked by summation)

## Caveats
- Not run: statements quoted from literature (expected rank ~3.87 in secretary problem; reward overoptimisation findings; Dasgupta-Gupta JL constant; Landis-Koch bands), all marked as such in text. Rotated ill-conditioned quadratic for Adam is stated as not run.
- Timings (JQ33#6, JQ34#2) are single runs on one machine.
- Possible partial overlap in spirit with existing questions: JQ34#1 (attention, ch34 ml-12 area), JQ34#7 (FlashAttention mentioned briefly elsewhere), JQ34#10 (judge, ~16 mentions of "judge" in ch34), JQ33#9 (abstention / Chow, ~6 mentions), JQ33#10 (adversarial validation had one mention). The new versions are derivation/coding/numeric forms; the editor may merge if desired.
- Not LaTeX-compiled (brief forbids builds); brace balance, qa pairing and cross-reference labels were checked by script.
