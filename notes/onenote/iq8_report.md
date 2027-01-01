# iq8 report (ch35, ch36, ch37, ch38): file notes/onenote/iq8.tex
Counts: ch35 13, ch36 12, ch37 10, ch38 10 (45 qa blocks). Labels `chNN:iq-k`, tags `IQNN\#k` (interview-tagged where classic). No figures made. No chapter files, git or builds touched. Dedupe: grepped all `\begin{qa}` titles of ch35-38 (incl. merged GT/PS blocks) plus keywords; ch35/ch36 are already very saturated (~170/~290 questions), so topics chosen were those with no match (Wilf/Hoffman, Karger, 2-SAT, fill-in, stable marriage, Mantel, TSP 2-approx, Petersen derivation, max-cut spectral bound, tree diameter; ordinal networks, box covering, BT/Elo ranking, Gillespie, graph distances, PPR, 80/20 share, core-periphery, superspreading, bipartite projection, BP final size, growth rate on networks).

## ch35
1 critical path / topological order (verified: orders=5, earliest finishes, critical path 11)
2 union-find amortised cost (verified step counts 24,002,000 vs ~12,000)
3 Wilf/Hoffman chromatic bounds (eigenvalues of Petersen, C5, K5, K33, Grotzsch computed; Hoffman proof only sketched/quoted)
4 Karger min-cut (simulated success 0.50 barbell, 0.55 Petersen; bound derived)
5 2-SAT by SCC (500 random instances vs brute force: all agree)
6 sparse fill-in orderings (natural/RCM/nested dissection nnz computed with SuperLU, k=30,60,100)
7 edge-flow Helmholtz decomposition on pipe network (numbers computed, orthogonality, cycle-space dim)
8 Gale-Shapley (stability checked 300 random n=6; proposals ~ n ln n measured)
9 Mantel/Turan (brute-force max triangle-free edges n=3..8)
10 MST 2-approx TSP (60 random 9-point instances vs brute-force optimum)
11 Petersen spectrum by hand (A^2+A-2I=J; tau=2000, Aut=120 computed)
12 max-cut: random cut, spectral bound n*lmax/4 (brute force on 5 graphs); Goemans-Williamson 0.878 quoted only
13 tree diameter by two BFS (300 random trees; a non-tree counter-example found)
Caveats: Wilf-type "Hoffman" bound proof is sketch only; Tarjan alpha(n) bound, Christofides 3/2, GW ratio, Babai quoted not derived.

## ch36
1 ordinal-pattern transition network (logistic r=4 forbidden pattern, counts, entropies computed)
2 box covering / fractal vs small-world (grid slope -1.65 vs exact -2: stated as finite-size/greedy artefact; BA collapse)
3 ranking from pairwise comparisons: Bradley-Terry, Elo, PageRank (4-team example computed)
4 Gillespie/event-driven SIR vs theory S=1-exp(-cTS) (sim 0.440 vs 0.454)
5 graph distances: cospectral star/C4+K1, C6 vs 2K3 WL (computed)
6 personalised PageRank + sweep cut on ring of cliques (matches networkx; ACL guarantee quoted)
7 power-law share of top q: q^((g-2)/(g-1)) (sampled check; g=2.2 sample deviates, stated)
8 core-periphery vs communities (one SBM sample; greedy modularity splits core)
9 superspreading, extinction prob and top-20% share (fixed-point + 1e6 samples)
10 bipartite projection bias and Barber modularity (one synthetic example)
11 belief propagation for final size: exact on tree-like, overshoots with clustering (4 networks, MC 3000 samples)
12 early growth rate r=beta(kappa-2)-mu (Euler-Lotka derivation; Poisson sim 0.53 vs 0.50 predicted; power-law sim 1.45 vs predicted 1.87 only 4 runs, flagged as unresolved)
Caveats: Q12 power-law discrepancy not resolved; Q11/Q8/Q10 single synthetic samples; ACL theorem and "real fractal networks" statement quoted/hedged.

## ch37
1 URL journey (DNS, TCP, TLS, HTTP; RTT arithmetic)
2 TCP vs UDP, BDP, Mathis formula (formula quoted, numbers computed by arithmetic)
3 process/thread, race, deadlock (deadlock demo run with lock timeouts; race counter NOT reproduced in Python, stated)
4 virtual memory (page table size, TLB reach, EAT arithmetic)
5 cache locality (timed: row 0.026 s vs column 0.251 s, 6000x6000)
6 floating point (all numbers run)
7 Amdahl vs Gustafson (tables computed)
8 hash tables and Bloom filter (Bloom FP measured vs theory, 4 settings)
9 quicksort/lower bound (comparison counts n=2000 run)
10 Python GIL (timings: serial 4.32, threads 4.36, processes 1.69 s; small-task case 0.66 vs 1.95 s on Windows spawn)
Caveats: timings are from one machine, one run each (not averaged).

## ch38
1 Fermi: car power and fuel (arithmetic checked)
2 Caesar's last breath (expected 1.43 molecules)
3 i^i, Euler formula, multivaluedness (numerics checked)
4 Heron/Newton convergence and cycling example (computed iterates)
5 secretary problem (exact + simulation n=100)
6 coin patterns, Conway waiting times, Penney's game (exact Markov chains via sympy)
7 matrix identities (numerical checks)
8 cantilever beam, ruler flat vs edge (625x), tube vs bar
9 harmonic block stacking (blocks needed 4, 31, 227, 12367); Paterson-Zwick n^(1/3) quoted only
10 Monte Carlo pi sample size (40 repetitions per N)
Caveats: Fermi inputs (Cd, area, efficiency, breath volume) are my assumptions and labelled as such.
