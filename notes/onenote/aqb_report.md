# aqb report (batch letter B): 39 new questions (38 in ch34, 1 in ch37), file `aqb.tex`
Labels `chNN:ai-k`, tags `AIQB#k`. Verification scripts: `aqb_verify1.py` (+`1b`), `aqb_verify2.py` ... `aqb_verify6.py` (numpy/scipy/sklearn/networkx; all numbers in answers come from these runs or from stated arithmetic). Nothing involving a real LLM, tokenizer, embedding model, vector database or vendor product was run; such statements are marked "not run" or "from memory" in the text. No figures made.
Caveats: all retrieval/index experiments use synthetic data (clustered unit vectors); the IVF curve is shown for a hard (overlapping) data set and the answer says the curve is data dependent (an easy set gave 0.99 at nprobe 1). The HNSW demo is a single-layer proximity graph, not a full multi-layer HNSW (stated). Constrained-decoding, HyDE, multi-hop and corpus-growth models are toys/assumption-driven (stated). McNemar power at n=870 simulated 0.77 (approximation slightly optimistic vs exact test, stated).

## A: Prompt Engineering (32)
1 prompt engineering basics -> DUP ch34:ml-16-22
2 prompt vs context engineering -> covered by ai-6 (context growth, caching) and ai-8 (context assembly)
3 zero/one/few-shot -> DUP ch34:ml-16-22 / existing few-shot item (ch33 few-shot learning)
4 in-context learning vs fine-tuning -> DUP ch34:ml-16-23 (+ ai-18 for RAG vs fine-tuning)
5 CoT -> ai-4 (when it fails) ; basics DUP ch34:ml-16-22
6 self-consistency -> DUP ch34:ml-16-22; extended in ai-4
7 tree of thought -> ai-4
8 ReAct -> skipped (agent topic; existing agent question ch34 "AI agent built on a language model"; belongs to the agents batch)
9 system prompt -> ai-3 (leakage), ai-5 (templates)
10 structured output JSON/XML -> ai-2
11 prompt injection -> ai-3
12 jailbreaking -> ai-3 (merged; safety batch may cover jailbreak taxonomy)
13 optimise cost/latency -> ai-6
14 prompt engineering vs prompt tuning -> skipped: DUP of existing PEFT question (prefix/prompt tuning, adapters) in ch34 (ML "How do adapters, prefix/prompt tuning..." )
15 prompt template -> ai-5
16 multi-turn -> ai-6
17 role prompting -> ai-5
18 prompt chaining -> ai-5
19 evaluate/iterate prompts -> ai-1
20 meta-prompts -> ai-5
21 failure modes/debug -> ai-1, ai-4
22 edge cases/adversarial -> ai-1 (slices), ai-3
23 lost in the middle -> ai-8
24 output parsers -> ai-2
25 multi-language -> ai-7
26 few-shot inconsistent -> ai-1 (ordering/selection bias)
27 sensitivity to wording -> ai-1
28 system prompt leakage -> ai-3
29 injection reveals system prompt -> ai-3
30 CoT not improving -> ai-4
31 English-only works -> ai-7
32 zero-shot cross-lingual fails -> ai-7

## A: RAG (43)
1 what is RAG, 2 architecture, 3 components -> DUP ch34:ml-16-21, ml-27-12
4 chunking strategies/size, 5 fixed/semantic/recursive -> ai-9
6 contextual retrieval -> ai-10
7 embedding models -> DUP ch34:ml-16-35
8 choose embedding model -> ai-38
9 agentic RAG -> ai-17
10 BM25 -> DUP ch34:ml-16-7
11 hybrid search -> DUP ch34:iq-4 (+ ai-27)
12 re-ranking -> ai-11
13 ColBERT -> ai-11
14 reranker architectures -> ai-11
15 multi-doc/multi-hop -> ai-17
16 lost in the middle (RAG) -> ai-8
17 RAG evaluation -> ai-13
18 Self-RAG -> ai-17
19 GraphRAG -> ai-19
20 vectorless RAG -> ai-19
21 structured data/tables/SQL -> ai-20
22 failure modes/debug -> ai-15, ai-16
23 document updates/freshness -> ai-23
24 latency optimisation -> ai-25
25 metadata filtering -> ai-21, ai-22
26 RAG vs fine-tuning -> ai-18
27 long context vs RAG -> ai-18
28 query transformation (HyDE etc.) -> ai-12
29 citations -> ai-24
30 scale to millions of docs -> ai-26, ai-25
31 parent-child chunking -> ai-9
32 hallucinating despite right context -> ai-15
33 overlap redundancy -> ai-8 (MMR/dedup), ai-9
34 retrieval slow at scale -> ai-25, ai-26, ai-30
35 duplicate results -> ai-8
36 per-user access control -> ai-21
37 domain jargon -> ai-27, ai-37, ai-15
38 images and tables -> ai-20
39 versioning knowledge base -> ai-23
40 multi-hop fails -> ai-17
41 contradictory sources -> ai-23
42 outdated answers -> ai-23
43 PDF tables/layout -> ai-20

## A: Vector DBs and Embeddings (29)
1 embeddings, 2 how embedding models convert text -> DUP ch34:ml-16-35 (and ch34 embedding-matrix question)
3 contrastive learning -> DUP ch34:ml-16-35 (+ self-supervised contrastive question)
4 sparse vs dense -> ai-27
5 Matryoshka -> ai-32
6 cosine/dot/Euclid -> DUP ch34:iq-5
7 vector DB vs traditional DB -> DUP ch34:ml-16-36 (partly); 
8 ANN -> DUP ch34:ml-16-36
9 HNSW -> ai-29
10 PQ -> ai-31
11 HNSW/IVF/flat choice -> ai-30
12 embedding cache -> ai-36
13 choose embedding model -> ai-38
14 dimensionality -> ai-32
15 embedding drift on update -> ai-34
16 multimodal embeddings -> DUP ch34 CLIP question (ML "How does CLIP learn a shared image-text embedding space")
17 multi-tenant -> ai-22
18 quantisation of embeddings -> ai-33
19 benchmark embedding quality -> ai-38, ai-13
20 role of metadata -> ai-21, ai-22
21 billions of vectors -> ai-26, ai-30
22 hybrid search -> DUP ch34:iq-4, ai-27
23 fine-tune embedding model -> ai-37
24 memory too large -> ai-26, ai-33
25 cannot scale to millions -> ai-26, ai-30
26 dimension mismatch on new model -> ai-34
27 irrelevant despite high similarity -> ai-35
28 embedding drift crash overnight -> ai-34
29 short queries fail -> ai-35

## B common "RAG and retrieval" 32-43
32 chunking technical docs -> ai-9
33 sparse vs dense -> ai-27
34 reranker -> ai-11
35 evaluate RAG -> ai-13
36 HyDE -> ai-12
37 agentic RAG -> ai-17
38 semantic drift detection -> ai-34
39 permission-aware retrieval -> ai-21
40 HNSW/IVF-PQ/flat -> ai-29, ai-30, ai-31
41 tables, figures, PDFs -> ai-20
42 index freshness -> ai-23
43 claim attribution -> ai-24

## B Cohere
1 token rate limiter -> skipped (not retrieval; ch37 / systems batch)
2 sparse MoE -> skipped (not retrieval)
3 embedding model + reranker two-stage -> ai-11
4 100M docs vector cost -> ai-26
5 multilingual retrieval evaluation -> ai-7 (per-language eval) + ai-14
6 customer 10x docs, quality worse -> ai-16
7 enterprise workflow agent (RFP) -> skipped (agent design, not retrieval)
8 air-gapped deployment -> skipped (infrastructure)
9 evaluate RAG without labels -> ai-14
10 behavioural -> skipped
## B Perplexity (retrieval items only)
1 LLM client pool failover -> skipped (not retrieval)
2 near-duplicate web pages -> DUP existing "Interview question (near-duplicate detection)" (MinHash) in ch33/34 staged file; dedupe in retrieval in ai-8
3 embedding batcher with token limit -> ch37:ai-39
4 beam search -> skipped (decoding, not retrieval)
5 p95 TTFT regression -> skipped (inference serving; ai-25 gives the latency-budget method)
6 reranker choices -> ai-11
7 50 candidates, 10 context budget -> ai-8
8 answer engine 3 s budget -> ai-25
9 retrieval over 100B pages -> ai-25, ai-26
10 ranking BM25+dense+LLM rerank -> ai-11, ai-27, ai-28
11 Comet hybrid browser -> skipped (product architecture, not retrieval)
12 breaking news -> ai-23
13 evaluate answer quality at scale -> ai-13, ai-14, ai-24
14 citation verification -> ai-24
15 what makes an answer great (opinion) -> skipped
## B Harvey
1 clause-safe chunker -> ai-10
2 defined term on page 8 -> ai-10
3 whole contract in context with numbers -> ai-18
4 NDA redline agent -> skipped (agent/document editing)
5 5000-contract review workflow -> skipped (workflow design, not retrieval)
6 new frontier model rollout -> skipped (eval/deployment; not retrieval)
7 claim grounding and unsupported-claim rate -> ai-24
8 overruled case cited -> ai-23 (validity check)
9 opposing partners data isolation -> ai-22
10 cost of diligence over 5000 docs -> skipped (agent workflow cost; method in ai-18/ai-26)
11 missed change-of-control clause -> ai-15
## B Glean
1 merge ranked shard results with permission filter -> ai-21
2 query latency budget -> ai-25
3 chunk and embed heterogeneous content -> ai-9
4 RAG vs fine-tuning for enterprise -> ai-18
5 action-taking agent -> skipped (agents batch); permission principle in ai-21
6 agent orchestration authorization -> skipped (agents); ai-21 states authorization is enforced outside the model
7 connector framework with permission sync -> ai-21 (ACL sync), ai-23
8 knowledge graph ranking -> ai-28
9 cold-start tenant ranking -> ai-28
10 evaluation without customer data -> ai-14
