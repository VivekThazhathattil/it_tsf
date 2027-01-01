# ml8 report (S15 time series, S16 NLP) - 65 questions written (`notes/onenote/ml8.tex` = ml8_a + ml8_b + ml8_c concatenated)
Labels `ch33:ml-15-1..25` (ch33, 25 q), `ch34:ml-15-26..27` (ch34, 2 q), `ch34:ml-16-1..38` (ch34, 38 q); tags `ML15\#k`, `ML16\#k` (k = label index). Interview-tagged: 29. Figures (5): `ch33_ml_acfpacf`, `ch33_ml_cwt`, `ch33_ml_changepoint`, `ch33_ml_walkfwd`, `ch34_ml_ann` (scripts `scripts/fig_ml8_{acfpacf,cwt,changepoint,walkfwd,ann}.py`, viewed at 70 dpi). Corpus for NLP experiments = the book's own chapters ch24-31 (stripped of LaTeX). Everything in numpy/scipy/scikit-learn; AR/ARMA/ARIMA CSS, ACF/PACF, ADF, Kalman, RTS, HMM EM, VAR, Granger, CUSUM, PELT, Morlet CWT, BLEU/ROUGE, BM25, GloVe, IVF/PQ written by me. NOT run (described from documented interfaces or memory, marked in text): PyTorch/TensorFlow models, transformers, TCN/LSTM training, HNSW, GPTQ/AWQ/LLM.int8, QLoRA, any real tokenizer, statsmodels, Johansen test, discrete wavelets.
## S15
- 15.1 fundamentals -> ml-15-1 (N_eff, leakage) | 15.2 stationarity weak/strict -> ml-15-2 (+ unit root ml-15-3); DUP-related: ch20:note-20241119-13 (WSS def.)
- 15.3 ACF/PACF -> ml-15-4 (fig); DUP-related ch22:more4-acf, ch23:ar1, ch32:note-20241019-45 | 15.4 cross-correlation, lagged dependence -> ml-15-5 (prewhitening) | 15.5 trend, seasonality, cycles, residual -> ml-15-6
- 15.6 Fourier, spectral density -> ml-15-7 (periodogram inconsistency, Welch, leakage; DUP-related ch22:more4-welch, ch32:welch) | 15.7 wavelets -> ml-15-8 (fig)
- 15.8 AR, MA, ARMA -> ml-15-9, ml-15-10 | ARIMA -> ml-15-11 | SARIMA -> ml-15-12 | 15.9 VAR -> ml-15-13
- 15.10 state space, Kalman -> ml-15-14, ml-15-15 (DUP-related scalar versions ch23:kalman, ch22:more6-kalman) | 15.11 HMM -> ml-15-16 (DUP-related ch33:ml-4-12 for forward/Viterbi/Baum-Welch)
- 15.12 ML forecasting -> ml-15-19 | 15.13 RNN, LSTM, GRU, temporal CNN -> ch34:ml-15-26 (DUP-related ch34:ml-12-8..12-11, ml-12-3) | 15.14 transformer forecasting -> ch34:ml-15-27
- 15.15 multivariate -> ml-15-13 (VAR), ml-15-22 (cointegration/VECM) | 15.16 change-point, regime -> ml-15-17 (CUSUM), ml-15-18 (partitioning/PELT), ml-15-16 (HMM regimes)
- 15.17 anomaly detection -> ml-15-23 (DUP-related ch33:ml-9-13, ml-9-14) | 15.18 MAE, RMSE, MAPE, sMAPE, skill -> ml-15-21 (+MASE)
- 15.19 walk-forward/temporal CV -> ml-15-20 (fig; DUP-related ch33:ml-6-16) | 15.20 causal discovery, Granger -> ml-15-24, ml-15-25 (DUP-related ch23:te-gauss, ch23:note-20241203-3, ch23:note-20241018-27)
## S16
- 16.1 evolution -> ml-16-1 | 16.2 preprocessing, tokenisation, stemming, lemmatisation -> ml-16-2, ml-16-3 (DUP-related ch34:ps-g14 BPE)
- 16.3 n-grams -> ml-16-4, ml-16-5 (Kneser-Ney) | 16.4 BoW, TF-IDF -> ml-16-6, ml-16-7 (BM25)
- 16.5 Word2Vec -> ml-16-9 (SGNS = shifted PMI; DUP-related ch34:ps-m26), GloVe -> ml-16-8, FastText -> ml-16-10
- 16.6 seq2seq -> ml-16-11 (beam, teacher forcing; DUP-related ch34:ml-12-12) | 16.7 attention NLP -> ml-16-12 | 16.8 transformer LMs -> ml-16-13 (families, GQA), ml-16-15 (parameter count; DUP-related ch34:attn, ch34:llm)
- 16.9 BERT -> ml-16-14 (DUP-related ch34:ps-g16, ps-m16) | 16.10 GPT -> ml-16-15 (DUP-related ch34:ps-g1..g4, ps-m17, ps-m18)
- 16.11 LLM pretraining, fine-tuning, inference -> ml-16-17 (stages, memory), ml-16-16 (inference), ml-16-15; 6ND DUP ch34:llm
- 16.12 instruction tuning, alignment -> ml-16-18 (SFT), ml-16-19 (RLHF), ml-16-20 (DPO) | 16.13 RAG -> ml-16-21
- 16.14 prompting, in-context learning -> ml-16-22, ml-16-23 | 16.15 classification, sentiment, NER -> ml-16-24 (naive Bayes), ml-16-25 (NER)
- 16.16 MT -> ml-16-26 (BLEU), summarisation -> ml-16-27 (ROUGE), QA -> ml-16-28
- 16.17 hallucination, factuality, evaluation -> ml-16-29 (perplexity), ml-16-30 (hallucination detection), ml-16-31 (benchmarks); DUP-related ch34:ml-19-21
- 16.18 LoRA -> ml-16-32, adapters -> ml-16-33, quantisation -> ml-16-34
- 16.19 embedding models, vector databases, semantic search -> ml-16-35 (InfoNCE, bi-/cross-encoder), ml-16-36 (IVF/PQ/HNSW, fig), ml-16-37 (concentration, cosine vs inner product)
- 16.20 multimodal LMs -> ml-16-38 (DUP-related ch34:ml-19-14 CLIP, ch34:ml-12-18 ViT)
## Caveats
Quoted from memory (marked in text): paper details (BERT 80/10/10, GloVe x_max=100 alpha=0.75, PatchTST/DLinear findings, LIMA, semantic entropy, QLoRA/NF4, HNSW, GPT-3 N and D, MacKinnon EG critical values, Dickey-Fuller 5% -2.86). Toy experiments (retrieval recall, GloVe 1500 words, tokenizer) are on the book's own corpus and are illustrations, not benchmarks.
