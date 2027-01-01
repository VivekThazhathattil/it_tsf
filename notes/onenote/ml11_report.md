# ml11 report (S24 responsible AI -> ch33, S27 advanced topics -> ch34). 41 questions written (19 + 22), 0 exact DUP. 16 interview-tagged. 5 figures.
Figures (scripts/fig_ml11_*.py -> figures/): ch33_ml_dpsgd, ch33_ml_rewardhack, ch34_ml_fedavg, ch34_ml_forget, ch34_ml_pso. All viewed at 70 dpi. Other numbers come from throwaway numpy/scipy/sklearn scripts (scratchpad/ml11).
Partial overlaps (more specific angle; existing label named in the text): InfoNCE bound ch34:nce and CLIP ch34:ml-19-14 (ML27#1), covariate shift/importance weighting ch33:ml-5-9 (ML27#5), FGSM ch34:ml-11-26 (ML24#10), 6ND and compute-optimal split ch34:ml-19-12 (ML24#16, ML27#11), GA ch33:ml-3-8 (ML27#15), causal graphs ch33:ml-4-13 (ML27#18), Bayesian optimisation ch33:ml-14-17 (ML27#20), Kalman ch23:kalman (ML27#21), memorisation/bias of generative models ch34:ml-19-22 (ML24#15).
## S24 (ch33)
- 24.1 ethical foundations -> ch33:ml-24-1
- 24.2 bias and fairness -> ch33:ml-24-2 (metrics), ml-24-3 (impossibility, interview), ml-24-4 (unawareness, proxies, mitigation, interview)
- 24.3 privacy-preserving ML -> ch33:ml-24-5 (DP, Laplace/Gaussian, composition), ml-24-6 (DP-SGD, RDP), ml-24-7 (membership inference; federated, MPC, HE, TEE)
- 24.4 data protection, consent -> ch33:ml-24-8 (k-anonymity, GDPR principles, erasure/unlearning)
- 24.5 explainability, transparency, accountability -> ch33:ml-24-9 (counterfactual recourse, model cards, datasheets, audit trails)
- 24.6 adversarial attacks, model security -> ch33:ml-24-10 (+ existing ch34:ml-11-26)
- 24.7 poisoning, manipulation -> ch33:ml-24-11 (label flipping, backdoor)
- 24.8 robustness, reliability -> ch33:ml-24-12 (OOD, selective prediction)
- 24.9 safety, alignment -> ch33:ml-24-13 (RLHF, Bradley-Terry, KL-optimal policy, DPO), ml-24-14 (reward hacking, goal misgeneralisation)
- 24.10 copyright, IP, data ownership -> ch33:ml-24-15
- 24.11 environmental and computational costs -> ch33:ml-24-16
- 24.12 regulation, governance -> ch33:ml-24-17 (EU AI Act, GDPR, standards; qualitative)
- 24.13 human-in-the-loop -> ch33:ml-24-18
- 24.14 responsible deployment in science/engineering -> ch33:ml-24-19
## S27 (ch34)
- 27.1 self-supervised, contrastive -> ch34:ml-27-1 (+ ch34:nce, ch34:ml-19-14)
- 27.2 meta-learning -> ch34:ml-27-2 (MAML derivation, Reptile)
- 27.3 few-shot, zero-shot -> ch34:ml-27-3
- 27.4 transfer learning, domain adaptation -> ch34:ml-27-4 (transfer, negative transfer), ml-27-5 (Ben-David, DANN; importance weighting = ch33:ml-5-9)
- 27.5 continual learning, forgetting -> ch34:ml-27-6 (EWC)
- 27.6 federated, decentralised optimisation -> ch34:ml-27-7 (FedAvg), ml-27-8 (decentralised GD, consensus)
- 27.7 multimodal, cross-modal -> ch34:ml-27-9 (fusion, CCA, CLIP link)
- 27.8 foundation models, pretrained representations -> ch34:ml-27-10 (adaptation ladder, memory arithmetic), ml-27-11 (scaling-law fitting)
- 27.9 retrieval-augmented systems, agents -> ch34:ml-27-12 (RAG), ml-27-13 (agents)
- 27.10 neuro-symbolic -> ch34:ml-27-14
- 27.11 evolutionary computation, GP -> ch34:ml-27-15
- 27.12 swarm, bio-inspired -> ch34:ml-27-16 (PSO, ACO)
- 27.13 quantum ML -> ch34:ml-27-17
- 27.14 causal representation learning -> ch34:ml-27-18
- 27.15 explainable and trustworthy AI -> ch34:ml-27-19 (conformal) + ch33:ml-24-9 (explanation), ch33:ml-10-12 (importance); SHAP/LIME belong to the S23 batch, not repeated
- 27.16 AI for autonomous scientific discovery -> ch34:ml-27-20
- 27.17 digital twins, real-time physical systems -> ch34:ml-27-21
- 27.18 simulation acceleration, surrogates -> ch34:ml-27-22
## Caveats
- Literature, legal and historical statements are marked "from memory" in the text (EU AI Act, GDPR, copyright, Chouldechova/Kleinberg, MAML, EWC, FedAvg, Tang, etc.); legal items must be checked against current texts.
- The Renyi-DP accountant (integer orders) was implemented from memory of the formula; checked only that it reduces to alpha/(2 sigma^2) at q=1; not compared with a library. Epsilon values are indicative.
- Not run (no packages / hardware): PyTorch, deep-network MAML/DANN/CLIP, dense retrievers, real LLM agents, quantum hardware; the demos are numpy/sklearn analogues. S27.4 transfer demo gave negative transfer (reported as is); MAML on linear features gave no advantage over pretraining (reported); PSO did not reach the global minimum of 10-d Rastrigin (reported); FedAvg non-IID penalty small at the end for a convex model (reported).
- ML27#5 sum of terms uses a proxy A-distance (class H not H-Delta-H), flagged as indicative.
