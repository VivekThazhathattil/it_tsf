# Batch aqe (letter E): Evaluation and Safety. 43 new questions, all ch34, labels ch34:ai-1..43, tags AQE#1..43
Staged: notes/onenote/aqe.tex (concatenation of aqe_p1/p2/p3.tex). Numbers: notes/onenote/aqe_verify.py (functions E*/S*; every number quoted in answers was printed by it; run in this session). Not run: anything on vendor products or real LLMs; toy models (synthetic data, random logits) are labelled as such in the text. Facts quoted from memory and flagged in text: OWASP LLM Top 10 (2025 wording), A100/H100 peak TFLOP/s, Sweeney-type uniqueness claim, Constitutional AI procedure, Elo 400-divisor convention.
## List A "Evaluation and Testing" (source order)
- AI Agent Evaluation / LLM Evaluation / AI Agent Observability (links) -> ai-9, ai-10, ai-12, ai-23
- evaluation-driven development; definition of done; eval framework from scratch -> ai-1 (gate, power), ai-13 (online), ai-14 (no ground truth)
- how evaluate LLM outputs/metrics; BLEU/ROUGE/BERTScore -> DUP ch34/ch33 ML16#26, ML16#27 (BLEU, ROUGE); BERTScore not separately written (embedding-similarity variant of the same idea; skipped as trivia)
- G-Eval; LLM-as-judge and limitations -> DUP JQ34#10 (judge biases) ; calibration of judge in ai-14
- human evaluation -> DUP ML19#19 (pairwise human eval); annotator quality ai-15; pairwise leaderboards ai-16
- red teaming / adversarial testing / structure red teaming for chatbot / multimodal cross-modal -> ai-22
- hallucination detection and measurement; factual consistency -> ai-6, ai-7
- regression test suite -> ai-1, ai-2
- benchmark suites interpretation; contamination -> ai-3, ai-5 (prompt sensitivity), ai-4
- new model higher on every benchmark but users say worse -> ai-4
- RAG end-to-end -> ai-8
- agent quality; autonomous coding agent / SWE-bench -> ai-9, ai-10, ai-12
- offline vs online; continuous evaluation -> ai-13, ai-18
- multi-turn conversation quality -> ai-11
- golden datasets; eval set without ground truth -> ai-14, ai-15
- bias evaluation -> ai-20, ai-19
- compare two models/prompts statistically -> ai-1, ai-2, ai-16 (also DUP ML16#31 for CI of accuracy)
- robustness across input variations -> ai-5
- traditional ML vs LLM evaluation differences -> covered across ai-2, ai-5, ai-14 (no separate question: contrast is the sum of those)
- two fairness metrics conflict -> DUP ML24#2 (criteria and impossibility), plus ai-19 point (vii)
- fair at deployment, biased 6 months later (monitoring) -> ai-19 (audit design) with ai-18 (sequential detection); drift detection itself DUP ML26#9/#10
- auditor cannot reproduce results -> ai-21
## List A "AI Safety, Ethics, and Responsible AI"
- hallucinations and mitigation -> DUP ML19#21, ML16#30; measurement ai-6
- prompt injection types -> ai-26, ai-27 ; guardrails input/output; content safety filters; healthcare chatbot gives diagnoses -> ai-30
- AI alignment importance -> skipped (pure opinion); RLHF content DUP ML16#19, ML24#13; Constitutional AI/RLAIF ai-31
- bias detection/mitigation; hiring resume bias; proxy features; intersectional -> ai-37, ai-19, ai-20 (also DUP ML24#2, ML24#4)
- GDPR/CCPA, PII in prompts, re-identification -> ai-33 ; GDPR explanation for denied loan -> DUP ML24#9 (counterfactual explanation); appeals process -> skipped (process design, no technical content beyond ML24#9 recourse)
- explainability; interpretability vs explainability; mechanistic interpretability; SAEs -> ai-32 (partial DUP ML12#20 on classical SAE; ML23#14 LIME)
- build trust; responsible AI frameworks; EU AI Act high-risk; NIST AI RMF; model cards; carbon -> trust/frameworks/AI Act/NIST/model card DUP ML24#17, ML26#19 ; carbon ai-41
- adversarial attacks/defences -> DUP ML23#21 (FGSM/PGD) and ai-29 (guard evasion)
- data poisoning; hidden backdoor in open-source model; poisoned training data response -> ML24#11 exists; new ai-36 (detection, supply chain)
- copyright/verbatim reproduction -> ai-3 (n-gram overlap) and ai-39 (watermarks/provenance) ; no separate question
- audit trails; auditor asks why 6 months ago; incident response plan; blameless post-mortem -> ai-40 (audit trail); incident response/post-mortem skipped as process, kill switch noted in ai-40/ai-18
- misuse and abuse in production -> ai-30, ai-26
- differential privacy; DP model lost accuracy -> DUP ML24#5, ML24#6 (accuracy vs epsilon computed there)
- federated learning; poisoning in FL -> DUP ML27#7 ; ai-35
- right to be forgotten -> ai-34
- bias feedback loop -> ai-38
- fake-news images watermark -> ai-39
- radiologists over-reliance; mental-health chatbot harm; cross-cultural moderation -> over-reliance ai-25; moderation per-locale thresholds in ai-30; mental-health chatbot case is policy/escalation design, covered by ai-30 last paragraph pattern (no separate question)
## List B common "Evaluation and observability" (68-77)
68 LLM-as-judge design/biases -> DUP JQ34#10 ; 69 eval set without ground truth -> ai-14, ai-15 ; 70 hallucination in production RAG -> ai-6, ai-7, ai-8 ; 71 regression gate -> ai-1, ai-2 ; 72 benchmark vs users -> ai-4 ; 73 contamination -> ai-3 ; 74 observability traces/spans/cost -> ai-23 ; 75 prompt versioning/rollbacks -> ai-23 ; 76 online evaluation design -> ai-13 ; 77 agent vs single response -> ai-9, ai-10, ai-11
## List B common "Safety, security and responsible AI" (78-87)
78 prompt injection layered defence -> ai-26 ; 79 OWASP Top 10 -> ai-28 ; 80 jailbreak vs adversarial -> ai-29 ; 81 guardrails input/output -> ai-30 ; 82 Constitutional AI/RLAIF -> ai-31 ; 83 agent exfiltration via malicious page -> ai-27 ; 84 PII in prompts/logs/training -> ai-33 ; 85 mechanistic interpretability -> ai-32 ; 86 audit for differential performance -> ai-19 ; 87 red-teaming programme -> ai-22
## Company items (only eval/safety sections assigned to me)
- Anthropic eval: design experiment for emergent capability or bias -> ai-20. Anthropic safety: injection attack surface for e-mail agent -> ai-26, ai-27 ; most pressing alignment problem -> skipped (opinion); interpretability vs performance trade-off -> ai-32 (partial) ; safe deployment of AI models -> composite of ai-1, ai-18, ai-22, ai-30 (no separate question)
- OpenAI eval: customer says model got worse after upgrade; slow responses -> ai-18, ai-4 ; ai-24. OpenAI safety: GenAI safety in consumer products; safeguards for action-taking agent -> ai-30, ai-27
- Scale AI eval: subjective preference labels without ground truth -> ai-15 ; benchmark LLM agent tool use (10+ APIs) -> ai-9, ai-11, ai-12 ; 6-point drop though model unchanged -> ai-17. Scale safety: annotators using ChatGPT -> ai-42. Scale "private leaderboard trustworthy" (AI system design, not my section) -> ai-16 partly
- Sierra eval: infinite conversation space -> ai-11 ; 92% misleading -> ai-10 ; escalation doubles after upgrade -> ai-18. Sierra safety: users manipulating branded agent -> ai-26, ai-30
- Harvey eval: new frontier model scores better, what happens before customers -> ai-1, ai-4, ai-18. Harvey safety: every assertion linked to passage, unsupported-claim rate; overruled case; ethical wall data isolation -> ai-6, ai-7, ai-43
- Abridge eval: two clinicians write different notes, evaluating quality; edit rate hides what -> ai-14/ai-15 (rubrics, reliability) and ai-25. Abridge safety: medication never mentioned (incident detection); span-level provenance; PHI to third-party API -> ai-7, ai-33
## Not mine (left to other batches): Meta/Google eval items (Meta harmful-content system design, ETA 1M trips), Figure policy evaluation, Cognition/Perplexity/Cohere-specific questions.
## Caveats
- Several simulations use my own synthetic data (contamination n-grams, backdoor spectral signatures, proxy features, feedback loop); results show mechanisms, not real-world magnitudes. In ai-37 the labels carry a group effect by construction, which is why dropping the proxy moved the selection ratio from 0.95 to 1.03.
- ai-4/ai-5/ai-9/ai-16/ai-21/ai-24 use stated assumptions (Beta task distribution, interaction sd, exponential logit gap, M/M/1); nothing measured on production systems.
- Did not compile LaTeX (no builds per brief); braces, qa begin/end counts (43/43) and label uniqueness/references checked by script. No figures made.
