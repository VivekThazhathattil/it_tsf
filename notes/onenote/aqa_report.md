# Batch aqa (letter A): source A "LLM Fundamentals" (A1-A89) + source B common "LLM internals and architecture" (B1-B16)
Output: notes/onenote/aqa.tex (30 new questions, all %%CH 34, labels ch34:ai-1..ai-30, tags AIQA#1..30), verification script notes/onenote/aqa_verify.py (run with numpy 2.2.1 / scipy 1.15.1; its first Q27 block uses recalled constants and is superseded by the final block at the end of the file, which is what the text uses). No figures. Not run: GPUs, vLLM, FlashAttention kernels, any model or vendor product; those statements are marked "from memory"/"not run" in the text.

## New questions
ai-1 KV cache: MHA/GQA/MQA/MLA bytes and batch (A35, A39 part, A44, A45, A63, B3, B4) | ai-2 FlashAttention HBM traffic (A40, B5) | ai-3 BPE vs WordPiece vs unigram/SentencePiece, domain-term repair (A9, A62, B6 part) | ai-4 RoPE context extension PI/NTK/YaRN, ALiBi (A51, B7, B8) | ai-5 lost in the middle (B13) | ai-6 RMSNorm (A52, A53, B14) | ai-7 SwiGLU (A19, B15) | ai-8 sliding window and attention sinks (A46, A47) | ai-9 linear attention, RNN vs Transformer (A48, A88) | ai-10 selective SSM / Mamba (A49) | ai-11 context window limits, long documents (A21, A22, A57, A64) | ai-12 conversation history cost, topic switches (A68, A69) | ai-13 constrained decoding / structured output (A56) | ai-14 repetition and penalties (A72) | ai-15 EOS vs stop sequences, streaming (A28, A29) | ai-16 end-to-end pipeline after Enter, detokenisation (A3) | ai-17 length control (A59) | ai-18 abstention, risk-coverage (A58, A70) | ai-19 summary faithfulness (A71) | ai-20 memorisation: dedup, MinHash, DP (A60) | ai-21 deprecated code (A61) | ai-22 alignment tax (A66) | ai-23 distillation, forward vs reverse KL (A65) | ai-24 test-time compute, best-of-n with verifier (A75, A76) | ai-25 GRPO (A82) | ai-26 diffusion LMs (A86) | ai-27 watermarking (A87) | ai-28 small models, lifetime cost (A74) | ai-29 open vs hosted break-even (A31) | ai-30 recursive language models (A83).

## Verified by computation (aqa_verify.py)
KV bytes/token and batch sizes; MLA absorption identity (9e-15); FlashAttention traffic count (ratio 3.02 vs M/2d^2=3.05); toy BPE merges, unigram Viterbi, WordPiece greedy; byte lengths; RoPE wavelengths (46/18 split), NTK ratio s^(2i/(d-2)); causal-influence matrix powers; RMSNorm vs LN examples; SwiGLU parameter counts and random-feature product fit; sink renormalisation factors; linear-attention recurrence (3e-16) and capacity sqrt((n-1)/d); ZOH values, associative scan and convolution equality; context costs; conversation token sums; constrained-decoding toy; repetition-penalty softmax values; stop-sequence hold-back buffer and UTF-8 split; EOS-bias lengths; risk-coverage simulation; MinHash estimate, DP noise norm; ast deprecation checker; quadratic alignment-tax toy; forward/reverse KL fit; best-of-n with noisy verifier; GRPO bandit (30 seeds); masked-diffusion product-of-marginals error; watermark z-test simulation; lifetime-cost optimum; break-even arithmetic; recursive error composition.

## Caveats
Product/paper facts (MLA dims 512+64, 11008 width, YaRN thresholds alpha=1,beta=32 and temperature, StreamingLLM, KGW watermark, GRPO details, RLM idea, LiM effect) are quoted from memory and flagged in the text. Hardware figures in ai-2, ai-16, ai-29 are assumed, not measured. ai-28 uses illustrative constants, not fitted ones. GRPO toy does not tune learning rates per variant. ai-22 toy shows weight averaging is off the Pareto front for quadratics.

## Mapping: source A (LLM Fundamentals)
1 foundation models -> DUP ch34:ml-27-10
2 what is an LLM -> DUP ch34:ps-g1 / ch34:ml-16-17
3 inside ChatGPT after Enter -> ch34:ai-16
4 Transformer architecture -> DUP ch34:ps-m1
5 key components -> DUP ch34:ps-m1 / ch34:ps-m13
6 forward pass step by step -> DUP ch34:ps-g6 / ch34:ml-16-15
7 tokenization -> DUP ch34:ml-16-3 (+ ai-3)
8 BPE -> DUP ch34:ml-16-3 (+ ai-3)
9 WordPiece, SentencePiece -> ch34:ai-3
10 positional encoding -> DUP ch34:posenc / ch34:ml-12-16 (+ ai-4)
11 embeddings -> DUP ch34:ps-g12
12 Q, K, V -> DUP ch34:ps-g20 / ch34:ps-g22
13 self-attention -> DUP ch34:attn / ch34:ps-m10
14 cross attention -> DUP ch34:ml-12-13 / ch34:ml-27-9 (cross-attention fusion); no separate question (seq2seq context vector attention covered)
15 sqrt(d_k) scaling -> DUP ch34:attn
16 causal masking -> DUP ch34:ps-m18 / ch34:ps-m19
17 multi-head -> DUP ch34:ps-m23
18 feed-forward networks -> DUP ch34:ps-g11
19 SwiGLU -> ch34:ai-7
20 generative AI -> DUP ch34:ml-27-10 / ch34:ml-19-2 (definition-level, trivial)
21 context window -> ch34:ai-11
22 why context limited -> ch34:ai-11
23 temperature -> DUP ch34:ml-19-4
24 first token slower -> DUP ch34:ml-16-16 (prefill vs decode) (+ ai-16)
25 top-p / top-k -> DUP ch34:ml-19-4
26 greedy/beam/top-k/top-p compare -> DUP ch34:ml-16-11 + ch34:ml-19-4
27 logits -> DUP ch34:ml-11-5 / ch34:ml-11-7
28 stop tokens -> ch34:ai-15
29 stop token vs stop sequence -> ch34:ai-15
30 skip connections -> DUP ch34:ml-12-15 (residual stream) and the skip-connection gradient question in ch34
31 open vs closed source -> ch34:ai-29
32 encoder/decoder/enc-dec -> DUP ch34:ml-16-13 / ch34:ps-g4
33 KV cache -> DUP ch34:ml-12-17 (+ ai-1)
34 KV cache memory estimate -> DUP ch34:ml-12-17 / ch34:iq-10 (+ ai-1)
35 KV cache compression -> ch34:ai-1 (+ ai-8)
36 distillation -> DUP ch34:ml-26-17 (+ ai-23)
37 MoE -> DUP ch34:iq-2
38 dense vs sparse -> DUP ch34:iq-2
39 DeepSeek-V4 -> SKIPPED as a product question (unverifiable specifics); MLA and MoE parts in ch34:ai-1 and ch34:iq-2
40 Flash Attention -> ch34:ai-2 (online softmax already ch34:jq-7)
41 cross-entropy -> DUP ch34:ce
42 KL divergence -> DUP ch34:ce / ch34:rdvae (KL in several ch20/ch34 entries) (+ ai-23)
43 perplexity -> DUP ch34:ml-16-29
44 GQA vs MHA -> ch34:ai-1 (briefly in ch34:ml-12-17)
45 MLA -> ch34:ai-1
46 sliding window attention -> ch34:ai-8 (+ ch34:ps-m21)
47 attention sinks -> ch34:ai-8
48 linear attention -> ch34:ai-9
49 Mamba vs Transformers -> ch34:ai-10
50 RoPE -> DUP ch34:ml-12-16
51 context extension PI/YaRN -> ch34:ai-4
52 layer normalization -> DUP ch34:ps-m12
53 RMSNorm -> ch34:ai-6
54 pre-norm vs post-norm -> DUP ch34:ml-12-15
55 scaling laws / Chinchilla -> DUP ch34:iq-3 / ch34:ml-27-11 / ch34:ml-19-12 (+ ai-28)
56 structured output -> ch34:ai-13
57 context window limit on long documents -> ch34:ai-11
58 "I don't know" -> ch34:ai-18
59 verbose responses -> ch34:ai-17
60 memorised training data leak -> ch34:ai-20
61 outdated code -> ch34:ai-21
62 tokenizer splits domain terms -> ch34:ai-3
63 KV cache growth -> ch34:ai-1 / ch34:ai-8
64 quadratic attention on long documents -> ch34:ai-2 / ch34:ai-11 (+ ch34:ps-m21)
65 distilled student fails reasoning -> ch34:ai-23
66 alignment tax -> ch34:ai-22
67 reward hacking in RLHF -> DUP ch33:ml-24-14 / ch34:jq-12
68 chatbot loses context -> ch34:ai-12
69 topic switches -> ch34:ai-12
70 unanswerable questions -> ch34:ai-18
71 summarisation hallucination -> ch34:ai-19 (ch34:ml-19-21, ch34:ml-16-30 for general hallucination)
72 repetition -> ch34:ai-14
73 transformers for images -> DUP ch34:ml-12-18 / ch34:ml-16-38
74 small language models -> ch34:ai-28
75 large reasoning models -> ch34:ai-24
76 test-time compute -> ch34:ai-24
77 "Jev and System One Models" -> SKIPPED (cannot identify the topic reliably; not invented)
78 autoregressive models -> DUP ch34:ml-19-3
79 autoregressive vs masked LM -> DUP ch34:ml-16-13 / ch34:ml-16-14
80 PPO -> DUP ch34:ml-13-20
81 DPO -> DUP ch34:ml-16-20
82 GRPO -> ch34:ai-25
83 recursive language models -> ch34:ai-30
84 continual learning in LLMs -> DUP ch34:ml-27-6 (catastrophic forgetting and continual learning)
85 recursive self-improvement -> SKIPPED (speculative / opinion; no checkable technical content)
86 diffusion language models -> ch34:ai-26
87 LLM watermarking -> ch34:ai-27
88 RNN vs Transformer -> ch34:ai-9 (+ ch34:ml-15-26)
89 model collapse -> DUP ch34:ml-19-20

## Mapping: source B common "LLM internals and architecture"
1 scaled dot-product attention, 1/sqrt(d_k) -> DUP ch34:attn
2 KV cache memory, derive formula -> DUP ch34:ml-12-17 (+ ai-1)
3 MQA / GQA -> ch34:ai-1
4 MLA -> ch34:ai-1
5 FlashAttention -> ch34:ai-2
6 BPE and failure modes -> DUP ch34:ml-16-3 (+ ai-3)
7 positional encoding evolution -> DUP ch34:posenc + ch34:ml-12-16; ALiBi and extension in ch34:ai-4
8 RoPE and PI/YaRN -> ch34:ai-4
9 Chinchilla -> DUP ch34:iq-3 / ch34:ml-19-12
10 MoE -> DUP ch34:iq-2
11 pre-training vs SFT vs preference -> DUP ch34:ml-16-17 / ch34:ml-16-18
12 greedy/beam/top-k/top-p/temperature -> DUP ch34:ml-16-11 + ch34:ml-19-4
13 lost in the middle -> ch34:ai-5
14 pre-LN and RMSNorm -> DUP ch34:ml-12-15 (pre-LN); RMSNorm ch34:ai-6
15 SwiGLU -> ch34:ai-7
16 tensor-by-tensor forward pass -> DUP ch34:ps-g6 / ch34:ml-16-15 / ch34:jq-1
