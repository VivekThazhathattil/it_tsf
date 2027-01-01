# ml1 report (S1, S2, S3) - 50 questions written, all in ch33 (`notes/onenote/ml1.tex`)
Labels `ch33:ml-<sec>-<k>`, tags `ML<sec>\#<k>`. Interview-tagged: ML1#1, #11, #17, #18, #28; ML2#1; ML3#1, #2, #10, #12 (10). Figures: `figures/ch33_ml_nonnormal.pdf` (ml-1-2), `ch33_ml_numdiff.pdf` (ml-1-23), `ch33_ml_puzzle.pdf` (ml-3-5); scripts `scripts/fig_ml1_{nonnormal,numdiff,puzzle}.py`.
Written: S1 = 28 (ml-1-1..28), S2 = 9 (ml-2-1..9), S3 = 13 (ml-3-1..13). Explicit DUPs (existing label covers a topic and I wrote only a more specific angle): marked "DUP:" below; no bullet is covered only by a DUP except where stated.

## S1 Mathematical foundations
- 1.1 vectors, matrices, tensors, matrix operations -> ml-1-6 | decompositions -> ml-1-1 (SVD), ml-1-3 (Cholesky), ml-1-5/ml-1-25 (QR); DUP: ch33:pca | eigenvalues, eigenvectors -> ml-1-2 | SVD -> ml-1-1 | orthogonality, projections -> ml-1-5 | positive-definite -> ml-1-3 (DUP-related: ch20:note-20241111-1) | norms -> ml-1-4
- 1.2 limits, continuity -> ml-1-8 | differentiation, partial derivatives, gradients, Jacobians, Hessians, chain rule -> ml-1-7 | Taylor series -> ml-1-8 (DUP-related: ch20:note-20241013-1, conditions for Taylor expansion) | multivariable calculus -> ml-1-7, 1-8, 1-9
- 1.3 gradient, directional derivative -> ml-1-9 | divergence, curl, Laplacian -> ml-1-10 | applications to optimisation -> ml-1-9, 1-10
- 1.4 sample spaces, events, conditional probability, Bayes -> ml-1-11; DUP: ch20:bayes | independence -> ml-1-16; DUP: ch20:note-20241012-5 | random variables -> DUP ch20:rv | distributions, expectation, variance -> DUP ch20:moments | covariance, correlation -> ml-1-16; DUP: ch20:cov, ch22:note-20241012-16
- 1.5 Bernoulli, binomial, multinomial, categorical, uniform, exponential, Poisson -> ml-1-12 | Gaussian, multivariate Gaussian -> ml-1-14 (DUP-related: ch20:gauss-vec) | beta, gamma, Dirichlet -> ml-1-13 | Student's t -> ml-1-13; DUP: ch22:note-20241017-10
- 1.6 joint, marginal, conditional, PDF, CDF -> ml-1-16 (DUP-related: ch20:joint, ch20:note-20241117-1) | MGF, characteristic functions -> ml-1-15 (DUP-related: ch20:note-20241006-34)
- 1.7 descriptive statistics, sampling, population parameters -> ml-1-20 | estimators, bias, variance, consistency -> ml-1-17 (DUP-related: ch22:more4-bessel) | MLE, MAP -> ml-1-18 (DUP-related: ch22:note-20241018-18, ch33:map, ch22:more-map) | confidence intervals -> ml-1-19 (DUP-related: ch22:note-20241017-13) | hypothesis testing -> ml-1-21 (DUP-related: ch22:note-20250107-2, ch22:more6-iv-pvalue, ch22:more3-multitest)
- 1.8 absent in syllabus
- 1.9 numerical differentiation -> ml-1-23 | numerical integration -> ml-1-24 | floating point -> ml-1-22 | stability, conditioning -> ml-1-25 (and 1-22) | computational complexity -> ml-1-26
- 1.10 objectives, constraints, convexity, local/global minima -> ml-1-27 | Lagrange multipliers, KKT, duality -> ml-1-28

## S2 Introduction to AI
2.1 -> ml-2-1 | 2.2 -> ml-2-2 | 2.3 -> ml-2-3 | 2.4 -> ml-2-4 | 2.5 -> ml-2-5 | 2.6 -> ml-2-6 | 2.7 and 2.8 -> ml-2-7 | 2.9 -> ml-2-8 | 2.10 -> ml-2-9

## S3 Search
- 3.1 BFS, DFS, depth-limited, iterative deepening -> ml-3-1 | uniform-cost -> ml-3-1, ml-3-2 | bidirectional -> ml-3-3 (graph BFS/DFS/Dijkstra existing: ch35:bfs, ch35:shortest, ch35:gt-23-5)
- 3.2 heuristic search, greedy best-first, A* -> ml-3-4 (A* optimality proof DUP: ch35:gt-23-2; new: greedy vs A* experiment, inconsistency)
- 3.3 admissibility, consistency, accuracy, design -> ml-3-5
- 3.4 hill climbing, stochastic hill climbing, local beam -> ml-3-6 | simulated annealing -> ml-3-7 (DUP-related: ch22:note-20241108-1, -2)
- 3.5 evolutionary search, GA -> ml-3-8 | 3.6 CSP, backtracking, forward checking, propagation -> ml-3-9
- 3.7 minimax, game trees, alpha-beta, evaluation functions -> ml-3-10 | 3.8 MCTS -> ml-3-11
- 3.9 time/space complexity, completeness, optimality -> ml-3-12 (and ml-3-1) | 3.10 applications -> ml-3-13

## Verification and caveats
All numbers were computed by me with numpy/scipy/sympy/pure Python (scripts in the session scratchpad `ml1/`; no package installed): SVD/eigen/PD/projection/conditioning examples, Taylor errors, softmax Jacobian, MVG conditioning (Monte Carlo), distribution relations, estimator MSEs, MLE/MAP reparametrisation, coverage of Wald vs Jeffreys, power (noncentral t), floating-point and numerical-differentiation/integration experiments, KKT solution (SLSQP), 8-puzzle (full BFS: 181440 states, diameter 31; A* node counts), 8-queens hill climbing, SA, GA, CSP node counts, tic-tac-toe minimax/alpha-beta (549946 / 18297 / 7275 nodes), MCTS on the subtraction game, agent-architecture simulation.
Quoted from memory (not recomputed, marked in the text): AI history dates (Turing 1950, Dartmouth 1956, Minsky-Papert 1969, backprop 1986, Deep Blue 1997, ImageNet 2012, AlphaGo 2016, transformer 2017), Searle 1980, Hajek logarithmic-cooling theorem, alpha-beta O(b^{3m/4}) random-order result, UCB1 logarithmic regret, chess game-tree size ~10^120 (commonly quoted estimate), the boat-race reward-hacking example, NP/PSPACE/EXPTIME hardness statements, the statement that min-conflicts solves million-queens (not stated numerically in the text), and Schema theorem. Timings in ml-1-26 are noisy (multithreaded BLAS). MCTS result at n0=21 and the trap-function GA result are single small experiments, not tuned.
Not run: nothing needed unavailable tools (no PyTorch/TF used). Not built with LaTeX (per brief); only brace/env/label/cross-reference self-checks done (50 qa blocks balanced, 53 unique labels, all \qref/\cref targets exist in chapters or this file).
