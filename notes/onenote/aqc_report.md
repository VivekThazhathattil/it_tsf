# Batch aqc (letter C): agents and fine-tuning. 41 new questions, all ch34. Labels `ch34:ai-c1..ai-c41` (prefix `c` added to avoid clashes with other AIQ batches using `ai-<k>`), tags `[interview; AIQC#k]`.
Numbers computed in `scripts/aqc_agents_check.py` and `scripts/aqc_ft_check.py` (numpy/scipy/sklearn). Not run: any real LLM, LangChain/LangGraph, MCP server, vLLM, GPU, container/gVisor/Firecracker sandbox, vendor API. Product/model/paper facts flagged "quoted from memory" in text. No figures.
Existing questions used as DUP targets: ch34:ml-27-13 (agent, p^n, safety), ml-16-17/18/19/20 (LLM stages, SFT, RLHF, DPO), ml-16-32/33/34 (LoRA, adapters/prefix/QLoRA, quantisation), ml-27-6 (catastrophic forgetting), ml-26-17 (distillation), ch33:ml-24-13/14/18 (RLHF Bradley-Terry, reward hacking, human-in-the-loop), ml-13-20 (PPO), jq-12 (best-of-n), ch33:ml-2-4/5 (agent theory).
## List A: AI Agents and Agentic Systems (61 items)
1 agent vs LLM call, 2 agent vs chatbot, 3 agent vs agentic AI, 4 Agentic vs Generative AI, 34 reactive/proactive, 6 harness engineering, 7 model vs harness -> c1 (also partial DUP of ml-27-13)
5 AI agent memory, 21 memory types -> c12
8 ReAct, 9 plan-and-execute -> c2
10 function calling, 11 structured output vs function calling -> c6
12 tool design -> c8
13 tool vs own knowledge -> c9
14 single vs multi-agent, 15 when multi-agent breaks, 20 subagents, 43 orchestration -> c11
16 MCP, 17 MCP vs function calling, 18 MCP vs API, 19 A2A, 29 skills, 30 MCP vs skills -> c7
22 failure/error recovery, 23 agent loop and stopping -> c4 (and c5 for loops)
24 context engineering, 25 compaction, 26 loop engineering -> c13 (26 also c4/c5)
27 graph engineering, 41 state management, 58 LangChain, 59 LangGraph, 60 LangChain/LangGraph/LangSmith -> c25
28 how agents communicate -> c7 (A2A/MCP) and c11 (hub-and-spoke)
31 evaluate/test agents -> c19
32 security risks -> c16 (plus partial DUP ml-27-13), 33 indirect prompt injection -> c16
35 token cost in long workflows, 48 too many tokens, 49 budget limits -> c3
36 human in the loop, 51 deleted production DB -> c15 (also ch33:ml-24-18)
37 guardrails -> c17
38 reflection -> c26
39 code agents vs tool agents, 45 sandbox -> c18
40 multimodal in agents -> c24
42 customer support agent with escalation -> c22
44 Sakana Fugu -> SKIPPED (vendor-specific product I cannot verify)
46 infinite loop -> c5
47 conflicting tools -> c14
50 hallucinated tool capabilities, 55 wrong parameter extraction -> c10
52 wrong tool among many -> c8
53 too slow -> c21
54 drift -> c20
56 computer-use agents, 57 browser agents -> c24
61 OKF (Open Knowledge Format) -> SKIPPED (cannot verify what it refers to; no reliable knowledge)
## List A: Fine-Tuning and Model Adaptation (35 items)
1 when to fine-tune, 17 FT vs RAG vs prompting, 32 LoRA vs full FT -> c27
2 full vs PEFT, 3 LoRA, 5 how fine-tuning works -> DUP ml-16-32/33 (LoRA derivation, params); rank/alpha angle -> c29
4 QLoRA -> c28 (memory), c31 (NF4); also DUP ml-16-33
6 prefix/prompt tuning, 7 adapters -> DUP ml-16-33
8 pretrain/SFT/preference -> DUP ml-16-17
9 RLHF, 10 reward model -> DUP ml-16-19, ch33:ml-24-13
11 PRM vs ORM -> c34
12 Deep RL from human preferences paper -> DUP ch33:ml-24-13 (RLHF, Bradley-Terry); not separately written
13 DPO vs PPO, online RL -> c33
14 instruction tuning -> DUP ml-16-18
15 dataset prep -> c38
16 catastrophic forgetting, 34 forgetting after domain FT -> DUP ml-27-6; mitigation by replay/low LR in c39, c40
18 evaluate fine-tuned model -> partly c19 (benchmark vs users), c38 (contamination), c39 (detection); no separate question
19 synthetic data -> c38
20 hyperparameters -> c29, c39
21 GPU memory math -> c28
22 domain fine-tuning -> c27, c40
23 continual pre-training -> c40
24 merge LoRA adapters, 25 model merging (SLERP, TIES, DARE) -> c30
26 SFT vs alignment -> DUP ml-16-17/18
27 RLAIF, 28 Constitutional AI -> c36
29 RLVR -> c35
30 distillation and legal -> c41 (basics DUP ml-26-17)
31 wrong facts from data quality -> c38
33 memorisation / overfitting -> c39
35 low annotator agreement -> c37
## List B common 44-67 (numbering by position in the fetched text)
44 ReAct vs CoT -> c2 | 45 tool errors, timeouts, retries -> c4 | 46 structured output vs function calling -> c6 | 47 MCP vs function calling -> c7 | 48 how many tools -> c8 | 49 multi-agent -> c11 | 50 memory for long-running agent -> c12 | 51 tool vs own knowledge -> c9 | 52 termination, bound cost and steps -> c4, c3 | 53 reversible/auditable actions -> c15 | 54 human-in-the-loop approval -> c15 | 55 drift -> c20
56 RLHF end to end -> DUP ml-16-19 | 57 DPO vs PPO -> c33 (DPO itself DUP ml-16-20) | 58 GRPO -> c32 | 59 LoRA maths, rank -> c29 (derivation DUP ml-16-32) | 60 QLoRA -> c31, c28 | 61 LoRA/prefix/prompt/full -> DUP ml-16-33, c27 | 62 forgetting -> DUP ml-27-6 | 63 prompting/RAG/FT framework with cost -> c27 | 64 memory maths 7B -> c28 | 65 RLVR -> c35 | 66 reward hacking in RLHF -> DUP ch33:ml-24-14 (best-of-n simulation), jq-12; PRM/ORM c34 and judge noise c36 add angles | 67 distillation -> c41 (basics DUP ml-26-17)
## Company items (only those visible in my fetch: the Cursor/Cognition/Sierra sections themselves lie beyond the 100 000 characters the fetch tool returned, so I used the tags in the common section)
Cursor: design a code assistant -> c23 (index freshness -> c23 Merkle demo); cut serving cost 10x, hallucination detection in RAG -> not agent-related, left to the RAG/inference batches
Cognition: tool-call errors/retries -> c4; how many tools -> c8; multi-agent -> c11; benchmark up but users say worse -> c19; evaluate an agent -> c19; minimal agent loop -> c4; drift -> c20
Sierra: prompt injection layered defence -> c16; guardrails for consumer assistant -> c17; support agent with real actions and escalation -> c22
## Caveats
- Toy simulations (constrained decoding, tool retrieval on 20 invented tools, attention dilution, PRM/ORM, DPO displacement, reflection chain) illustrate mechanisms with stated assumptions, not real-model measurements.
- Prices, GPU peak (989 TFLOP/s bf16, from memory), NF4 table (from memory) and prompt/activation formulas (34sbdL, from memory) are assumptions flagged in the text.
- c34 simulation "PRM best-of-8 summing noisy step scores was worse than ORM" came from my first test run (not in the saved script); the saved script has the stepwise comparison (a quick separate run: ORM best-of-4 0.771 / PRM stepwise 0.938 at s=0.5).
- Question text uses \qref only to labels that exist in chapters/ or staged files (checked); my own blocks cross-refer as ch34:ai-c<k>.
