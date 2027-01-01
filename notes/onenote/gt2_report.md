# gt2 report (S3 Paths/Connectivity/Trees, S4 Planarity/Colouring/Matching/Flow)
Output: notes/onenote/gt2.tex (34 qa, all %%CH 35). Figures: scripts/fig_gt2_{blocks,petersen,partition}.py -> figures/ch35_gt_{blocks,petersen,partition}.pdf.
Existing material consulted (not rewritten): ch35:trees (tree, n-1 edges, matrix-tree, Cayley for K_n), ch35:iso-planar (Euler formula, E<=3V-6, K5/K33, Kuratowski mention), ch35:maxflow (max-flow min-cut + Ford-Fulkerson/Edmonds-Karp statement), ch35:mst (cut property, Kruskal/Prim), ch35:colour (greedy chi<=Delta+1, Hall, Konig statements, Hopcroft-Karp), ch35 BFS/DFS, Dijkstra, ER giant component. Bullets that overlap are covered by a MORE SPECIFIC question (different angle: proof, counterexample, comparison) that links to the existing one in words; no bullet is a pure DUP.

## S3
S3.1 | WRITTEN ch35:gt-3-1
S3.2 | WRITTEN ch35:gt-3-1 (closed walks, circuits, cycles) 
S3.3 | WRITTEN ch35:gt-3-1 (simple paths and cycles)
S3.4 | WRITTEN ch35:gt-3-2
S3.5 | WRITTEN ch35:gt-3-2 (giant component; derivation of threshold also in existing ER giant-component question, linked in words)
S3.6 | WRITTEN ch35:gt-3-3
S3.7 | WRITTEN ch35:gt-3-3 (reachability)
S3.8 | WRITTEN ch35:gt-3-4
S3.9 | WRITTEN ch35:gt-3-5
S3.10 | WRITTEN ch35:gt-3-5 (vertex/edge cuts), ch35:gt-3-6 (Menger separators)
S3.11 | WRITTEN ch35:gt-3-6 (own question, proof)
S3.12 | WRITTEN ch35:gt-3-8
S3.13 | WRITTEN ch35:gt-3-7 (also gt-3-6)
S3.14 | WRITTEN ch35:gt-3-9
S3.15 | WRITTEN ch35:gt-3-10
S3.16 | WRITTEN ch35:gt-3-11
S3.17 | WRITTEN ch35:gt-3-12, ch35:gt-3-13
S3.18 | WRITTEN ch35:gt-3-11 (Euler conditions), ch35:gt-3-12 (Hamilton conditions)
S3.19 | WRITTEN ch35:gt-3-14 (partial overlap with existing ch35:trees, new angle: equivalences, forests, leaves)
S3.20 | WRITTEN ch35:gt-3-14
S3.21 | WRITTEN ch35:gt-3-15 (existing ch35:mst covers cut property; new: worked Kruskal/Prim, ties, negative weights, MST vs SPT, complexity)
S3.22 | WRITTEN ch35:gt-3-16
S3.23 | WRITTEN ch35:gt-3-17 (existing ch35:trees only mentions n^(n-2); new: Prufer proof, counts)
## S4
S4.1 | WRITTEN ch35:gt-4-1
S4.2 | WRITTEN ch35:gt-4-1
S4.3 | WRITTEN ch35:gt-4-2 (existing iso-planar states it; new: proof, Platonic solids, consequences)
S4.4 | WRITTEN ch35:gt-4-3
S4.5 | WRITTEN ch35:gt-4-3
S4.6 | WRITTEN ch35:gt-4-4 (greedy bound already in ch35:colour; new: Brooks, Mycielski, chi vs omega)
S4.7 | WRITTEN ch35:gt-4-4
S4.8 | WRITTEN ch35:gt-4-5
S4.9 | WRITTEN ch35:gt-4-6
S4.10 | WRITTEN ch35:gt-4-7
S4.11 | WRITTEN ch35:gt-4-8
S4.12 | WRITTEN ch35:gt-4-9
S4.13 | WRITTEN ch35:gt-4-10
S4.14 | WRITTEN ch35:gt-4-11
S4.15 | WRITTEN ch35:gt-4-12 (existing colour question only states it)
S4.16 | WRITTEN ch35:gt-4-13
S4.17 | WRITTEN ch35:gt-4-14 (existing ch35:maxflow has statement/proof; new: pitfalls, non-unique cuts, integrality, duality)
S4.18 | WRITTEN ch35:gt-4-15
S4.19 | WRITTEN ch35:gt-4-16
S4.20 | WRITTEN ch35:gt-4-17
## Caveats
- Cited literature facts from memory (not derivable here): Dirac/Ore, Komlos-Szemeredi threshold, Frieze zeta(3), Appel-Haken/RSST/Gonthier, Hopcroft-Tarjan, Chen et al. 2022, Goemans-Williamson 0.878, Garey-Johnson-Stockmeyer, Harary-Nash-Williams, Otter 2.955. Everything numerical was computed (networkx/numpy/sympy/scipy).
- gt-3-1 maps S3.1-S3.3, gt-3-5/6 share S3.9-S3.11 as noted above.
