# aqf report (batch F): 67 questions written
Label map: tags AIQF#1-38 -> ch34:ai-f1..f38; #39-43 -> ch37:ai-f1..f5; #44-47 -> ch33:ai-f1..f4; #48-67 -> ch34:ai-f39..f58.
(Labels use `ai-f<k>` to avoid collisions with other aq batches.) Verification scripts: notes/onenote/aqf_scripts/*.py (v1,v2,tn,m1,m2,s1-s4,r1,r2); final tex = aqf.tex (parts p1-p4 there).
Counts: ch34 = 58, ch37 = 5, ch33 = 4. Interview-tagged: 61. No figures.

## List A "Multimodal AI" (item -> label)
- What are multimodal models / how process types of data; key architectures; VLM processing images -> ch34:ai-f19 (token budgets, projector vs cross-attention vs native); existing ML16#38 (VLM overview) is the overlap, new one is the quantitative angle
- VLA model -> ai-f53 (VLA vs LLM+tools)
- LLMs process audio; image embeddings; CLIP -> DUP existing ML19#14 (CLIP), ML16#38; audio encoder items -> ai-f10 (chunked/streaming encoder)
- Diffusion image generation -> DUP ML19#9, ML17#14; new angles ai-f23 (few steps), ai-f24 (guidance diversity)
- TTS models / streaming TTS -> ai-f7; Whisper / ASR -> ai-f8, f9, f10 (no separate Whisper architecture question: the Whisper-specific facts were not verified; skipped as vendor/model recall)
- Streaming Transformer ASR -> ai-f10
- Latency budget for voice agent -> ai-f1; turn-taking/endpointing -> ai-f2; sentence chunking -> ai-f7; speculative generation, filler phrases, slow tool calls -> folded into ai-f1 (levers) and ai-f18; system prompt for voice, function calling in voice, structured inputs (dates, phones), SSML, pronunciation dictionaries, emotion/style control -> ai-f14 (normalisation, overrides) / otherwise SKIPPED as prompt/API-feature questions with no derivable technical content
- Fine-tune TTS voice, DPO for TTS hallucination -> SKIPPED (no computation possible; generic fine-tuning/DPO covered in existing chapters); fine-tune ASR on domain/accent -> ai-f9, ai-f12
- Accents/noise; language switching; emotion; ASR errors confirm/correct -> ai-f12, ai-f11, ai-f18 (read-back); emotion matching SKIPPED (no technical content)
- Barge-in -> ai-f3; cascaded vs S2S -> ai-f5; half/full duplex -> ai-f5; WebRTC vs WebSocket -> ai-f6; SIP vs RTP -> ai-f6 (one paragraph); phone audio -> ai-f11; voicemail detection -> ai-f18
- Evaluate voice agent / metrics -> ai-f8, ai-f18; guardrails without latency -> ai-f18 (brief); scale to thousands of calls and cost per minute -> ai-f17
- Multimodal RAG / embeddings / cross-modal search -> ai-f26; evaluate multimodal -> ai-f22 (blind/counterfactual tests), f20
- Real-time multimodal challenges; latency and cost in production -> ai-f19, ai-f20
- Video understanding -> ai-f20; VQA -> ai-f22 (partly), ai-f21 (documents); document understanding -> ai-f21
- Fine-tune a VLM -> SKIPPED (generic fine-tuning covered by existing LoRA/SFT questions; no VLM-specific verifiable content beyond ai-f19/f22)
- Multimodal moderation -> ai-f25; text-to-video -> ai-f27
- Early vs late fusion -> DUP ML27#9
- VLM incorrect descriptions; ignores image -> ai-f22; multi-page documents fail -> ai-f21
- Diffusion ignores precise control (controllability) -> SKIPPED (ControlNet-type adapters: not run, only describable); repetitive images -> ai-f24; slow sampling -> ai-f23

## List A "AI System Design"
- Real-time voice agent; voice assistant architecture; real-time transcription of concurrent streams -> ai-f1, f17, f10
- ChatGPT training to serving -> ai-f32 (+ ai-f30 serving)
- RAG system / enterprise RAG 10M docs with permissions -> ai-f33 (RAG basics DUP ML27#12, ML16#21)
- Memory for assistant; conversation memory across sessions -> ai-f37
- Deep research agent; multi-agent customer support; multi-agent workflow; AI coding agent (agent loop part) -> other batches (agents); coding-assistant indexing -> ai-f36
- On-device assistant -> ai-f31
- Multimodal search system -> ai-f26
- LLM inference platform (vLLM-as-a-service) -> DUP existing ML16#16, IQ34#10 + ai-f30
- LLM evaluation platform -> ai-f38
- Text-to-image / music / video generation services -> ai-f27 (video; image comparison included); music generation SKIPPED (same structure as video, no new content)
- Code generation and review system; code migration -> ai-f36 (partly); otherwise SKIPPED as generic
- Content moderation -> ai-f25; real-time recommendation -> DUP IQ33#9; fraud detection with LLMs -> DUP IQ33#17
- Email assistant; learning assistant; legal document review; financial document pipeline; data extraction pipeline -> SKIPPED (generic pipeline descriptions; document parsing covered by ai-f21)
- Medical diagnosis assistant -> ch33:ai-f4 (tag #47)
- Text-to-SQL -> ai-f35
- Latency vs quality; routing -> ai-f29; caching -> ai-f28; rate limiting and cost -> ch37:ai-f2; failover/fallback/HA/graceful degradation -> ch37:ai-f1; multi-region + capacity planning -> ch37:ai-f3
- E-commerce AI search -> DUP ML16#35, IQ34#4, IQ34#15
- AI gateway -> ai-f28, f29 and ch37:ai-f2 (together cover caching, routing, limits)
- Conflicting information in RAG -> ai-f34
- Multi-tenant chatbot platform -> ch37:ai-f4
- Meeting summarizer; transcription at scale -> ai-f13 (diarisation), f17 (capacity); summarisation map-reduce SKIPPED (arithmetic only)
- Notification prioritisation -> SKIPPED (knapsack/top-B arithmetic only, low depth)
- Anomaly detection for cloud infrastructure -> ch33:ai-f1; dynamic pricing -> ch33:ai-f2; resume screening -> ch33:ai-f3
- Live-streaming moderation -> ai-f25

## List B common "Multimodal, speech and voice AI" (88-97)
88 VLM image interface -> ai-f19; 89 images to video -> ai-f20; 90 voice latency budget -> ai-f1; 91 barge-in -> ai-f3; 92 cascaded vs S2S -> ai-f5; 93 ASR beyond WER / TTS quality -> ai-f8; 94 code-switching and accents -> ai-f12; 95 streaming TTS chunking and jitter buffer -> ai-f7, ai-f6; 96 diarisation with roles -> ai-f13 (Abridge item); 97 multimodal retrieval -> ai-f26
## List B common "AI system design" (98-107)
98 enterprise RAG with permissions -> ai-f33; 99 code assistant -> ai-f36; 100 customer-support agent with actions -> other batch (agents), not written; 101 semantic search over catalogue -> DUP IQ34#15/ML16#35; 102 moderation -> ai-f25; 103 document-intelligence pipeline -> ai-f21; 104 text-to-SQL -> ai-f35; 105 meeting assistant -> ai-f13/f17; 106 LLM gateway -> ai-f28/f29/ch37 f2; 107 consumer chat serving -> ai-f30

## Company sections
- ElevenLabs: streaming TTS proxy with cancel -> ai-f4; TTS capacity -> ai-f17; voice-cloning safety -> ai-f15; latency/TTFA -> ai-f1; text normalisation -> ai-f14; dubbing -> ai-f16; hospital scheduling and IVR replacement -> ai-f18
- Sarvam (voice items only): latency budget -> ai-f1; code-switching/accents -> ai-f12; tokenizer, RLVR, low-resource, cross-lingual RAG, on-device efficiency: not mine (on-device -> ai-f31 anyway)
- Figure AI: behaviour cloning failure -> ai-f51 (tag 60); sim-to-real + RL over IL -> ai-f52; teleop data pipeline / 10 vs 50 demos -> ai-f57; evaluation of manipulation policy -> ai-f55; field degradation -> ai-f56; safety architecture -> ai-f58; VLA vs LLM, Helix split, cloud latency -> ai-f53; action chunking -> ai-f54
- Waymo: minADE/minFDE -> ai-f45; modular vs end-to-end, VLMs -> ai-f46; behaviour-prediction output and gating metrics -> ai-f45; onboard compute/latency -> ai-f46; rare scenarios + similar segments -> ai-f47; new-city safety case and disengagement rate -> ai-f48; trust simulator + 15% hard-braking -> ai-f49; lidar/radar/camera -> ai-f50
- Tesla: NMS -> DUP ML17#10; ring buffer -> ch37:ai-f5; multi-camera 3D detection -> ai-f39; class imbalance -> ai-f40; auto-labelling -> ai-f41; distribution shift -> ai-f42; quantise/prune -> ai-f43; data engine -> ai-f44

## Verification and caveats
Computed (numpy/scipy/sklearn, run): latency budget, endpointing survival numbers, jitter-buffer late fractions, WER and bootstrap CI, shallow-fusion toy, chunk mask density, mu-law vs linear SNR, Erlang B/C, watermark z-scores, text normaliser outputs, asyncio cancellation, DER, Viterbi LID, token counts, DDIM exact-Gaussian, guidance tilt on a 1-D mixture, moderation cascade, modality-gap toy, contrastive decoding, semantic-cache toy, routing simulation, availability/retry/hedging, token-bucket simulation, round-robin vs FIFO, truth discovery, ACL post-filter binomial, anomaly detector, resume selection rates, stereo/ground-plane depth error, focal weights, domain classifier AUC, per-channel quantisation, ring buffer, minADE/minFDE, rule of three, binomial tests, Clopper-Pearson, BC cost simulation, chunk ensembling, stopping distance.
Not run / quoted from memory: all vendor/product behaviour (voice APIs, Helix rates, prompt-cache prices are illustrative assumptions), GPU throughput numbers (assumed 2500 tokens/s per accelerator, 160 TFLOP/s effective), human fatality rate 1.1e-8 per mile, anything about real VLMs, trained TTS/ASR, simulators or robots. Toy simulations (semantic cache, modality gap, cascade, router, watermark on synthetic noise) are illustrative, not measurements of real systems.
Token-bucket simulation finding (honest): reservation policies barely differ when requests finish in seconds against a one-minute window; stated as such in the answer.
No chapter files, builds, or git touched. Possible overlaps: ch34:ai-f28 (caching) and ai-f33 with other aq batches' RAG/serving items; titles checked against aqa-aqe, no duplicates found.
