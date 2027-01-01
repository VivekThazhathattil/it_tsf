# a_ch36_2 log: ch36_complex_networks.tex, qa blocks 46-90 (GT19#1 ... GT24#1)

## Substantive errors fixed
- 79 (GT22#12): the rule "accept a link if observed more than half the time" was said to reject 1 detection in 1 trial; it accepts it (posterior only 0.139 at rho=0.01). Fixed.
- 66 (GT20#12): "lambda_2=2 omega followed to within 0.1% up to omega=0.018" is false (3% below at 0.018, exact up to ~0.01); text and figure caption corrected (recomputed over several relabellings).
- 67 (GT20#14): density 9.9/276 is 0.036, not 0.034; ratio to aggregate 2.7, not 3.
- 72 (GT22#5): error ratios were described as "sqrt5 and sqrt10" for T=500,2000,1e4,1e5; correct factors are 2, sqrt5, sqrt10 (rechecked by simulation).
- 59 (GT20#5): counts 1,2,2,2,7 are correct only if all directed 3-cycles on {1,2,3} (either orientation, any start) are counted; the text said only 1->2->3->1. Reworded, third cycle (delta>=11) listed.
- 86 (GT23#8): question text claimed the world is "small for every r"; false for r>2 (flagged from memory, Martel and Nguyen 2004). Question and text reworded.
- 65 (GT20#11): numbers depend on the random relabelling (lambda_2 of averaged Laplacian 0.87-1.08); stated.
- 83 (GT22#16): Spearman 0.58 is sample dependent (repeat gave 0.46); stated.

## Per question
46 GLOSS+1 (equivalence relation). Example verified.
47 OK (beta=1.00,1.38,1.88 reproduced).
48 GLOSS+1 (cycle space homomorphism / Stokes analogy).
49 CLARIFIED (step definition), GLOSS+1 (frustrated plaquette). Simulation re-run: N=6,10 balance, N=14 none.
50 GLOSS+1 (hypergeometric law). p-values verified.
51 GLOSS+1 (Betti numbers). f, beta of all examples verified.
52 GLOSS+1 (torus). Clustering constant, Penrose formula, percolation checked.
53 GLOSS+1 (AIC/BIC).
54 OK.
55 GLOSS+1 (annealed limit).
56 CLARIFIED (why e reaches only d,a).
57 OK (B values recomputed analytically).
58 OK.
59 FIXED (cycle counting definition), clarified.
60 CLARIFIED (SIS defined, growth rate at mu=1); threshold algebra verified.
61 OK (thresholds tanh(4/sqrt(W-3)) recomputed).
62 CLARIFIED (spectral radius defined).
63 OK (versatility, eigenvalue, P_i verified).
64 OK (table and crossing 2.46 reproduced).
65 FIXED (realisation dependence), GLOSS+1 (concavity of lambda_2).
66 FIXED (departure from 2 omega).
67 FIXED (density).
68 GLOSS+1 (friendship paradox).
69 CLARIFIED (table abbreviations), GLOSS+1 (AUC).
70 CLARIFIED (sample vs exact partial correlations), GLOSS+1 (l1 penalty).
71 FIXED (typo "a causes"), CLARIFIED, GLOSS+1 (faithfulness).
72 FIXED (error factors), GLOSS+1 (errors-in-variables).
73 GLOSS+1 (base-rate effect).
74 CLARIFIED (AA vs RA sentence). Table verified.
75 OK.
76 OK (Katz, lambda_1, hitting and commute times reproduced).
77 GLOSS+1 (Eckart--Young, POD analogy).
78 GLOSS+1 (ERGM degeneracy). Numbers verified.
79 FIXED (rule), GLOSS+1 (EM). Table verified.
80 OK (DAG counts, classes quoted).
81 GLOSS+1 (false-discovery correction). alpha values verified.
82 GLOSS+1 (specificity). Ring tables reproduced.
83 FIXED (sample dependence), GLOSS+1 (Spearman).
84 GLOSS+1 (stationary probability).
85 CLARIFIED (Delaunay). Greedy success table reproduced qualitatively.
86 FIXED (question/claim), CLARIFIED.
87 GLOSS+1 (power iteration). tf-idf scores and iteration counts verified.
88 GLOSS+1 (lazy walks). Fractions and accessibility values verified.
89 CLARIFIED (tilde O).
90 GLOSS+1 (Fiedler vector).

Not re-run: SI bursty simulation (60), sampling numbers (68), window experiment (61), link-prediction tables (69,73), kleinberg table (86), crossing counts (90).
No figures added.
