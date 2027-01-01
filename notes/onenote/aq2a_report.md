# aq2a report (source: TensorTonic/llm-interview-questions README; topic list only, README links to guides/practice problems)
Stage 1
- Tokenization/BPE: DUP ch34:ai-a3 (AIQA#3), AIQG#3
- RoPE / sinusoidal positional: DUP existing ch34 questions (sinusoidal PE, RoPE in ch34/ml6/aqa#4)
- Self-attention scaling, stable softmax, causal mask: DUP ch34 / ps5-ps6 / aqg#1 / jq34#1
- MHA, MQA, GQA: DUP AIQA#1, AIQD#15
- Decoder block, residuals, norms; LayerNorm vs BatchNorm vs RMSNorm: DUP PS#M12, ML11#18/19, AIQA#6
- FFN/SwiGLU: DUP AIQA#7
- Encoder/decoder-only: DUP ML16#13
- MoE routing/training issues: DUP IQ34#2, AIQH#1/2/4
Stage 2
- Pretraining objective, perplexity: DUP ML16#29, ML19#12
- Adam vs AdamW: DUP ML11#15
- Warmup and schedules: warmup DUP ML11#22; WSD schedule WROTE ch34:ai2a-1
- Loss spikes/NaN, gradient clipping: DUP ml5*, ML20#18, AIQD#17
- Mixed precision bf16/fp16 + memory accountant: DUP ml5, AIQD#8/18, AIQC#28
- Scaling laws: DUP ML27#11, AIQA#28; IsoFLOP frontier fitting WROTE ch34:ai2a-2
- Data parallel/ZeRO: DUP AIQD#21, ml12
- LoRA/QLoRA, RLHF/DPO, GRPO: DUP ML16#32, AIQC#29-32, ML24#13, ML16#19, AIQC#32/AIQA#25
Stage 3
- Sampling, KV cache + size, prefill/decode roofline, FlashAttention, quantization, PagedAttention, continuous batching, speculative decoding, serving metrics: all DUP (ML19#4, ML12#17, AIQA#1, AIQD#1-12, AIQD#32, JQ34#7)
Stage 4
- Elo/Bradley-Terry, Cohen's kappa, benchmark contamination/MinHash, RAG pipeline/chunking, BM25/dense, RAG eval/recall@k, MHA coding: DUP (aqc/aqe/r2i, AQE#3, aqb/aqg, ML16#7, IQ34#4, AIQB#27, JQ34#1)
- Support chatbot system design: WROTE ch34:ai2a-3
- Serving a large open model under latency SLO / cost: DUP AIQD#10-12, 26-29
- "What's next" resource links: SKIP (not questions)
Computed: WSD toy (numpy, 40 seeds), IsoFLOP fit and grid optimum, chatbot cost arithmetic. Not run: real LLM training or any product.
