# ml12 report: S25 (Machine Learning Programming and Computational Implementation) and S26 (Deployment and MLOps)
40 questions written (S25: 21, S26: 19), 0 pure DUP (overlaps mapped to existing labels in words), 17 interview-tagged, 5 figures. Labels `chNN:ml-<sec>-<k>`; tags `ML25\#k`, `ML26\#k`.
Figures (scripts/fig_ml12_*.py, support code scripts/ml12/): ch33_ml_diag, ch33_ml_amdahl, ch33_ml_scaling, ch34_ml_retrain, ch34_ml_compress.
Not run (documented interface only, stated in each answer): PyTorch, TensorFlow/Keras, CUDA/GPU, Docker, MLflow/DVC/W&B, REST servers, CI services, cloud, edge runtimes, pandas (not installed), git commands, ONNX/safetensors. Run and verified: all NumPy/SciPy/scikit-learn/joblib demos.

## S25
| bullet | topics | written label | existing related |
|---|---|---|---|
| 25.1 | Python fundamentals | ch33:ml-25-1 | |
| 25.2 | NumPy arrays, vectorisation, broadcasting, linear algebra | ch33:ml-25-2, ch33:ml-25-3 | ch33:ml-20-19 (precision) |
| 25.3 | SciPy numerical methods, optimisation, statistics | ch33:ml-25-4 | |
| 25.4 | Pandas | ch33:ml-25-5 (pandas not installed: interface only, NumPy equivalents run) | |
| 25.5 | Matplotlib and visualisation | ch33:ml-25-6 | |
| 25.6 | scikit-learn preprocessing, training, pipelines, evaluation | ch33:ml-25-7 | ch33:ml-6-18, ch33:leakage |
| 25.7 | PyTorch tensors, autograd, networks, training | ch34:ml-25-8 (not run; mini autograd run) | ch34:ml-11-9 |
| 25.8 | TensorFlow and Keras | ch34:ml-25-9 (not run) | |
| 25.9 | GPU computing and CUDA | ch34:ml-25-10 (not run; CPU roofline run) | |
| 25.10 | batch processing, memory, efficiency | ch33:ml-25-11 | ch34:ml-11-23 |
| 25.11 | parallel and distributed ML | ch33:ml-25-12 (Amdahl measured), ch34:ml-25-13 | ch34:ml-20-20 (all-reduce, async, local SGD) |
| 25.12 | serialisation, checkpoints, experiment tracking | ch33:ml-25-14, ch34:ml-25-15 | |
| 25.13 | version control, reproducible experiments | ch33:ml-25-16 | ch33:ml-6-18, GT24#15 |
| 25.14 | data visualisation and diagnostic plotting | ch33:ml-25-6 | |
| 25.15 | fundamental algorithms from scratch | ch33:ml-25-17 (linear/logistic), ch33:ml-25-18 (k-means, PCA), ch34:ml-25-19 (MLP backprop), ch33:ml-25-20 (decision tree) | ch33:ml-7-1, ml-8-3, ml-9-2, ml-8-7, ch34:fig-gradcheck |
| 25.16 | benchmarking performance and scalability | ch33:ml-25-21 | ch33:ml-25-12 |

## S26
| bullet | topics | written label | existing related |
|---|---|---|---|
| 26.1 | lifecycle, production pipelines | ch34:ml-26-1 | |
| 26.2 | packaging and deployment | ch34:ml-26-2 | ch33:ml-25-14 |
| 26.3 | REST APIs, model serving | ch34:ml-26-3 (server not run; queueing simulated) | |
| 26.4 | Docker | ch34:ml-26-4 (not run) | |
| 26.5 | model versioning, experiment tracking | ch34:ml-26-5, ch34:ml-25-15 | |
| 26.6 | CI/CD | ch34:ml-26-6 (not run; gate statistics computed) | |
| 26.7 | data validation, model validation pipelines | ch34:ml-26-7 | |
| 26.8 | monitoring and performance tracking | ch34:ml-26-8 | |
| 26.9 | data drift, concept drift, degradation | ch34:ml-26-9, ch34:ml-26-10 | ch33:ml-5-9, ch33:ml-5-8 |
| 26.10 | retraining, continual learning | ch34:ml-26-11 | (S27 continual learning by another batch) |
| 26.11 | edge AI, embedded ML | ch34:ml-26-12 (not run) | ch34:ml-11-23 |
| 26.12 | cloud ML infrastructure | ch34:ml-26-13 (not run; Young-Daly simulated) | |
| 26.13 | distributed training and inference | ch34:ml-26-14, ch34:ml-25-13 | ch34:ml-20-20 |
| 26.14 | compression, pruning, quantisation, distillation | ch34:ml-26-15 (quantisation), ch34:ml-26-16 (pruning), ch34:ml-26-17 (distillation) | ch34:ml-11-23 |
| 26.15 | security, reliability, governance | ch34:ml-26-18, ch34:ml-26-19, ch33:ml-25-14 (pickle) | ch34:ml-11-26 (adversarial) |

## Caveats
Quoted from memory (flagged in text): Sculley et al. technical debt, Mitchell et al. model cards, lottery ticket, k-means++ guarantee, Megatron-style tensor parallel, 2:4 sparsity, EU AI Act / NIST mention, energy-per-access order of magnitude, PSI 0.1/0.25 rule of thumb (stated as convention). Amdahl measurement: physical-core count of the machine could not be queried (hyperthreading is an inference). M/M/1 simulation at rho=0.95 had not converged (stated). Cross-references assume labels of other ml batches exist (checked against staged files: ch33:ml-10-4, ml-8-20, ml-6-18, ch34:ml-11-5/7/9/12/23/26, ml-19-9, ml-20-20 found).
