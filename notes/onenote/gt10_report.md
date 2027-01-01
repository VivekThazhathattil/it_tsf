# gt10 report (S19 Directed/weighted/signed/specialised, S20 Temporal and multilayer, S22 Inference and link prediction; there is no S21)
Output: notes/onenote/gt10.tex (39 qa, all %%CH 36; 8 tagged interview). Figures: scripts/fig_gt10_{rgg,supratrans,interdep}.py -> figures/ch36_gt_g10{rgg,supra,interdep}.pdf (infix g10 avoids name clashes; gt9 also wrote ch36_gt_interdep). Extra script scripts/gt10_vortex_contacts.py (numbers of ch36:gt-20-14).
Overlap notes: ch36:gt-20-13 (Buldyrev interdependent percolation) may overlap a gt9 (S17) question; cross-link or drop one at merge. Existing questions linked in words/qref, not rewritten: ch36:temporal, ch36:multilayer, ch36:higher, ch36:corrnet, ch36:te, ch35:gt-2-5/6/7/8/12/13/14, ch36:gt-9-15.

## S19
S19.1 directed structure: ch36:gt-19-1 (also ch35:gt-2-5, ch35:gt-3-3 SCC)
S19.2 weighted networks: ch36:gt-19-2 (also ch35:gt-2-6)
S19.3 weight distributions: ch36:gt-19-2
S19.4 strength: ch36:gt-19-2
S19.5 signed networks: ch36:gt-19-3 (DUP-linked ch35:gt-2-7, gt-2-8)
S19.6 structural balance: ch36:gt-19-3, ch36:gt-19-4
S19.7 Heider balance: ch36:gt-19-3, ch36:gt-19-4
S19.8 triadic balance, unbalanced cycles: ch36:gt-19-3
S19.9 bipartite networks: ch36:gt-19-5 (also ch35:gt-2-12 DUP-linked)
S19.10 projection: ch36:gt-19-5
S19.11 hypergraphs: ch36:gt-19-8, ch36:gt-19-9 (DUP-linked ch35:gt-2-14, ch36:gt-9-15, ch36:higher)
S19.12 simplicial complexes: ch36:gt-19-6 (DUP-linked ch36:higher)
S19.13 simplicial networks: ch36:gt-19-6
S19.14 spatial/geometric networks: ch36:gt-19-7
S19.15 temporal networks: ch36:gt-19-9 (full treatment S20, ch36:temporal DUP-linked)
S19.16 multiplex: ch36:gt-19-9 (ch35:gt-2-13, ch36:multilayer DUP-linked, ch36:gt-20-8)
S19.17 multilayer: ch36:gt-19-9, ch36:gt-20-8
S19.18 interdependent networks: ch36:gt-19-9, ch36:gt-20-13
S19.19 networks of networks: ch36:gt-19-9
S19.20 higher-order representations: ch36:gt-19-8
S19.21 pairwise vs higher-order: ch36:gt-19-8, ch36:gt-19-9 (ch36:gt-9-15 DUP-linked)

## S20
S20.1 static vs time-varying: ch36:gt-20-1
S20.2 temporal representations: ch36:gt-20-1
S20.3 time-stamped edges, interaction sequences: ch36:gt-20-1
S20.4 time-respecting paths: ch36:gt-20-2 (ch36:temporal DUP-linked)
S20.5 temporal reachability: ch36:gt-20-2
S20.6 temporal degree and centrality: ch36:gt-20-3
S20.7 temporal clustering: ch36:gt-20-4
S20.8 temporal motifs: ch36:gt-20-5
S20.9 aggregated networks and limits: ch36:gt-20-6
S20.10 time-window construction: ch36:gt-20-7
S20.11 multilayer representation: ch36:gt-20-8 (ch35:gt-2-13 DUP-linked)
S20.12 intra/interlayer connections: ch36:gt-20-8
S20.13 multiplex centrality: ch36:gt-20-9
S20.14 multilayer community detection: ch36:gt-20-10
S20.15 diffusion on multilayer: ch36:gt-20-11
S20.16 interdependent robustness: ch36:gt-20-13
S20.17 supra-adjacency: ch36:gt-20-8
S20.18 supra-Laplacian: ch36:gt-20-11, ch36:gt-20-12 (ch36:multilayer DUP-linked)
S20.19 layer coupling and structural transitions: ch36:gt-20-12
S20.20 applications to evolving physical/biological systems: ch36:gt-20-14 (and ch36:gt-20-7)

## S22
S22.1 reconstruction from incomplete observations: ch36:gt-22-1
S22.2 structural inference: ch36:gt-22-2
S22.3 correlation-based construction: ch36:gt-22-3 (ch36:corrnet DUP-linked)
S22.4 causal network inference: ch36:gt-22-4, ch36:gt-22-13 (ch36:te linked)
S22.5 time-series-based reconstruction: ch36:gt-22-5 (ch36:te, hvg, recurrence linked)
S22.6 link prediction: ch36:gt-22-6
S22.7 common neighbours: ch36:gt-22-7
S22.8 Jaccard: ch36:gt-22-7
S22.9 Adamic-Adar: ch36:gt-22-7
S22.10 preferential attachment score: ch36:gt-22-8
S22.11 resource allocation: ch36:gt-22-7
S22.12 Katz: ch36:gt-22-9
S22.13 random-walk-based: ch36:gt-22-9
S22.14 matrix factorization: ch36:gt-22-10
S22.15 statistical network inference: ch36:gt-22-11
S22.16 Bayesian reconstruction: ch36:gt-22-12, ch36:gt-22-13
S22.17 threshold selection and sparsification: ch36:gt-22-14 (ch36:corrnet DUP-linked)
S22.18 false positive/negative edges: ch36:gt-22-15
S22.19 validation against reference networks: ch36:gt-22-15
S22.20 uncertainty quantification: ch36:gt-22-16

## Caveats
- ch36:gt-19-4 (Heider dynamics): simulated only N=6,10,14; the fast growth of balance time with N is reported, not explained. ch36:gt-20-6: activity-driven threshold algebra checked numerically, full stochastic model not simulated. ch36:gt-20-14: vortex contact numbers are from one simulation (seed 4).
- ch36:gt-19-7: continuum-percolation threshold 4.51 quoted as a known numerical value (not derived), simulation agrees.
Note (merge): ch36:gt-20-13 was dropped as a duplicate of ch36:gt-17-9 (Buldyrev interdependent percolation); S20.16 maps to gt-17-9; refs redirected.
