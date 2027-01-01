# gt7 report (S13, S14) -- 32 questions written, all in ch36; figures: ch36_gt_pa, ch36_gt_comm
## S13 Scale-Free Networks and Network Growth Models
S13.1 | WRITTEN ch36:gt-13-1 (also DUP ch36:gt-7-6 for definition)
S13.2 | DUP ch36:gt-7-6 (power law, normalisation, moments); ch36:powerlaw (fitting); moments with exponent in ch36:gt-13-1
S13.3 | WRITTEN ch36:gt-13-1 (exponent ranges and moments); exponent estimation DUP ch36:gt-7-10
S13.4 | DUP ch36:gt-7-6 (scale invariance proof)
S13.5 | WRITTEN ch36:gt-13-2 (ablation: growth vs preferential attachment; DUP derivation ch36:ba)
S13.6 | DUP ch36:ba (BA derivation); WRITTEN ch36:gt-13-2 (what each ingredient does)
S13.7 | WRITTEN ch36:gt-13-3
S13.8 | WRITTEN ch36:gt-13-4
S13.9 | WRITTEN ch36:gt-13-5
S13.10 | WRITTEN ch36:gt-13-6
S13.11 | WRITTEN ch36:gt-13-6
S13.12 | WRITTEN ch36:gt-13-7
S13.13 | WRITTEN ch36:gt-13-8
S13.14 | WRITTEN ch36:gt-13-9
S13.15 | WRITTEN ch36:gt-13-10
S13.16 | WRITTEN ch36:gt-13-11
S13.17 | WRITTEN ch36:gt-13-12
S13.18 | WRITTEN ch36:gt-13-2
S13.19 | WRITTEN ch36:gt-13-2 (hubs, first-mover) and ch36:gt-13-1 (k_max)
S13.20 | WRITTEN ch36:gt-13-13
S13.21 | WRITTEN ch36:gt-13-14 (cut-off test, checklist); tests DUP ch36:gt-7-12, gt-7-8, gt-7-10, gt-7-11
## S14 Community Detection and Mesoscopic Network Structure
S14.1 | WRITTEN ch36:gt-14-1
S14.2 | WRITTEN ch36:gt-14-1
S14.3 | WRITTEN ch36:gt-14-1
S14.4 | WRITTEN ch36:gt-14-2
S14.5 | WRITTEN ch36:gt-14-3
S14.6 | WRITTEN ch36:gt-14-3
S14.7 | DUP ch36:gt-8-5 (Girvan-Newman, worked example, cost)
S14.8 | DUP ch36:gt-8-5 (edge betweenness)
S14.9 | WRITTEN ch36:gt-14-4 (degeneracy, random graphs, NP-hardness); definition DUP ch36:modularity
S14.10 | WRITTEN ch36:gt-14-5
S14.11 | WRITTEN ch36:gt-14-5 (modularity matrix); gt-14-6 (pitfalls); also DUP ch36:spectral
S14.12 | WRITTEN ch36:gt-14-6; also DUP ch36:spectral
S14.13 | DUP ch36:louvain (algorithm, gain); resolution use in ch36:gt-14-11
S14.14 | WRITTEN ch36:gt-14-7
S14.15 | WRITTEN ch36:gt-14-8
S14.16 | DUP ch36:mapequation; WRITTEN ch36:gt-14-9 (directed flow, teleportation)
S14.17 | WRITTEN ch36:gt-14-10
S14.18 | WRITTEN ch36:gt-14-12; DUP ch36:sbm and ch35:sbm (detectability threshold)
S14.19 | WRITTEN ch36:gt-14-13
S14.20 | DUP ch36:gt-9-10 (clique percolation); overlap context in ch36:gt-14-13
S14.21 | WRITTEN ch36:gt-14-9
S14.22 | WRITTEN ch36:gt-14-14
S14.23 | WRITTEN ch36:gt-14-15
S14.24 | WRITTEN ch36:gt-14-11
S14.25 | DUP ch36:resolution; WRITTEN ch36:gt-14-11 (resolution parameter and ring-of-cliques check)
S14.26 | WRITTEN ch36:gt-14-16
S14.27 | WRITTEN ch36:gt-14-17
S14.28 | WRITTEN ch36:gt-14-18
## Caveats
- Walktrap (gt-14-10) and the two-level map equation with teleportation (gt-14-9) are my own implementations, stated as such in the text; igraph/Infomap may differ in ties.
- gt-13-10 (ageing): the simple self-consistent beta B(1-beta,1-nu)=1/beta is shown to FAIL at nu=0.5 against simulation; text says so. gt-13-11 (node deletion): mean-field cancellation holds only approximately (simulated tail exponent shifts up); stated.
- Several simulated tail exponents (MLE) are finite-size biased; the text compares with exact stationary recursions where possible.
