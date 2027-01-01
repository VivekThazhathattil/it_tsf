# Audit log: ch35, qa blocks 1-49 (a_ch35_1)
Numbers recomputed (numpy/networkx/scipy): walk counts, spectra, Laplacian/pipe-network solution and dissipation, PageRank, effective resistances, Foster sum, dumbbell, giant-component fixed point, attention entropies, Hungarian cost, karate numbers, von Neumann table, mixing gaps/times, MST constant, triangle mean/variance, Burnside-type counts, two-triangle example.
## Substantive errors (fixed)
- Q23 (maxflow): listed augmentations give sa=9,sb=4,ad=5,bd=4, but text/figure flows were sa=7,sb=6,ad=3,bd=6 (a different valid max flow from the library). Text now states both and that only the value is unique.
- Q42 (GT1#8, hard-core transfer matrix): Z=1^T T_lambda^{n-1} 1 is wrong for lambda!=1 (end nodes get weight sqrt(lambda)); fixed to u^T T^{n-1} u with u=(1,sqrt(lambda)), checked n=2.
- Q21 (BFS): counts 4000 visits / 15740 examinations belong to the full 80x50 grid, not "with the body removed"; fixed.
- Q11 (pipe network): "external extraction s_i" contradicted q_0=+Q_0 injected; rewritten as supplied flow q_i.
- Q5: grid spectrum multiplicities ambiguous (+-3.236 once, +-2.236 twice, +-1.236 once, +-1 twice, 0 four times); stated explicitly. Bipartite <=> symmetric spectrum needs "connected" (Q5 summary, Q33 item 4).
- Q34 (jr-x-6): eigenvalue-3 eigenspace of C6 is spanned by cos/sin(4 pi i/6), not (2 pi i/6); fixed.
- Q27: p=0.002 vs quoted theory mean 4.000/var 3.992 and exact 10.667 triangles only hold for p=4/1999; stated.
## Per question
1 OK. 2 OK. 3 OK. 4 OK. 5 FIXED (grid multiplicities, connected-bipartite), GLOSS+1 (Rayleigh quotient). 6 OK. 7 GLOSS+1 (Courant-Fischer). 8 GLOSS+1 (coarea formula). 9 GLOSS+1 (total variation distance). 10 GLOSS+1 (Perron-Frobenius). 11 FIXED (wording), GLOSS+1 (Thomson's principle). 12 GLOSS+1 (pseudo-inverse). 13 OK (RatioCut algebra checked). 14 GLOSS+1 (Wigner's law). 15 OK. 16 OK. 17 GLOSS+1 (Chebyshev truncation); hand example recomputed OK. 18 OK (karate mu2=0.896 reproduced). 19 OK. 20 OK (entropies reproduced). 21 FIXED (full grid). 22 OK (8/16-neighbour factors derived 1/cos(gap/2)). 23 FIXED (flow listing). 24 OK (MST const 0.648 reproduced; limit quoted only as ~0.65). 25 OK (Hungarian 13, Jacobi 1230). 26 GLOSS+1 (NP-hard). 27 CLARIFIED (p). 28 OK. 29 OK. 30 GLOSS+1 (density matrix); table reproduced. 31 OK. 32 GLOSS+1 (partial correlation). 33 FIXED (connected). 34 FIXED (eigenspace). 35 OK. 36 OK. 37 OK. 38 OK. 39 GLOSS+1 (Burnside). 40 OK. 41 OK. 42 FIXED (transfer matrix). 43 OK. 44 GLOSS+2 (Jordan block, non-normal). 45 OK. 46 OK. 47 OK. 48 OK. 49 OK.
Added \providecommand{\glossa} after the keybox. No figures added (chapter already well supplied).
## Not re-verified (quoted from existing text, seed/sim dependent)
Simulation tables in Q14 (SBM), Q26 (timings), Q29, Q13 (half-moons 75.3%/98.7%), Q8 (146-graph check), Q15/Q16 sensor-graph numbers, BA-graph numbers in GT1#14 (my seed gave 14.4/15.9 vs 15.3/16.7 quoted; seed dependent).
