# Audit log a_ch35_2: ch35 qa blocks 50-98 (GT1#16 ... GT3#4)

## Substantive errors (fixed)
- 56 (GT1#22): karate-club eigenvalues were for the weighted networkx graph (21.69, 17.11); unweighted Zachary graph has lambda1=6.726, lambda2=4.977, ratio 0.740, about 46 iterations; error values recomputed. Path counts used lambda2/lambda1 although a path is bipartite (plain power method does not converge): clarified, shift s=1 needs about 1.5x more iterations. C6 alternation number depended on the start vector: now start e_0, difference sqrt2.
- 100? no. 52 (GT1#18): crossover statement sharpened (curves cross at n=16, exponential larger for n>=17); "ll" defined.
- 57 (GT1#23): garbled sentence on longest/shortest simple path rewritten.
- 97->GT3#1 (95): definition of walk said "nothing may be repeated" (wrong; that is a path): fixed.
- 53 (GT1#19): flow values rounded inconsistently (0.671/0.329/0.421 -> 0.670/0.330/0.420); turbulent functional is the "content", dissipation is sum r|Q|^3: stated.
- 50 (GT1#16): experiment numbers recomputed (std r 0.012, rho 0.014, max |r| 0.17, max |rho| 0.057); Pareto exponent made unambiguous (tail index 1.8).
- 81 (GT2#21): Laplacian spectrum of complement stated for i>=2 only.
- 87? GT2#28 (86): multigraph condition (loopless needs d1 <= sum of others) added.
- GT3#2 (96): giant-component equation justification made precise.

## Per question
50 FIXED (numbers, tail index) GLOSS+1
51 OK
52 FIXED/CLARIFIED (crossover, notation)
53 FIXED (rounding, content vs dissipation); verified Q, R_eff=2.193, loop dissipation 2.233 with numpy
54 OK GLOSS+1 (totally unimodular)
55 OK (LP/ILP values verified by reasoning: triangle, C5, Petersen, K5, K10)
56 FIXED (see above)
57 FIXED (sentence) GLOSS+1 (polynomial hierarchy)
58 CLARIFIED (tr A^3 sentence) GLOSS+1 (Krylov); table verified (lambda2, kappa, CG iterations 23/52/108)
59 (GT2#1) OK
60 OK (line-graph counts verified by hand)
61 OK GLOSS+1 (thermodynamic limit)
62 OK (config model simulation re-run: loops 1.007, double edges 1.02, P(simple)=0.129)
63 CLARIFIED (nilpotent example made self-contained)
64 CLARIFIED (missing edge weight)
65 OK
66 OK GLOSS+1 (Ising spin glass); eigenvalues 0,2,4,4 and 1,1,4 verified
67 OK
68 OK
69 CLARIFIED (closed walk defined)
70 OK
71 OK
72 OK
73 OK (det H = -24 verified)
74 OK (karate 528 wedges, 45 triangles verified)
75 OK (asymmetric counts 8 and 144, karate |Aut|=480, unique asymmetric 7-node tree verified)
76 OK
77 OK
78 OK GLOSS+1 (colour refinement); sum d^2=1212, tr A^3=270 verified
79 FIXED (Laplacian i>=2)
80 OK (brute force: 12 and 0 colourings verified)
81 OK
82 OK
83 OK
84 OK
85 OK
86 FIXED (multigraph condition); counts 1,2,4,11,31,102,342 and (3,3,2,2,2) two realisations verified
87 OK (EG tests verified, 493 graphical sequences)
88 OK
89 (GT23#1) CLARIFIED (flood cost per flood)
90 FIXED (weighted A*)
91 OK (Johnson example and arbitrage numbers checked)
92 OK GLOSS+1 (white-path theorem)
93 CLARIFIED (timings caveat, not re-measured)
94 OK (BA wedge counts, edge-iterator sums, max degree 1018 verified)
95 FIXED (walk definition)
96 CLARIFIED (giant component equation)
97 OK (transitive closure 42/64 verified)
98 OK
(Numbering above is approximate for 59-98; block order is as in the file: GT2#k is block 58+k, GT23#1-5 are 89-93, GT24#13 is 94, GT3#1-4 are 95-98.)

## Left for the user
- GT23#5 timing and node-count measurements and the random-geometric-graph run were not repeated.
- A* grid experiment re-run with other seeds: consistent (Dijkstra 691-731, Manhattan A* 383-596); inadmissible 2x Manhattan gave 61-102 expansions here vs 66-127 in text (random variation).
- No figures added.
