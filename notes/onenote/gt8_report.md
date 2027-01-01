# gt8 report (S15 spectral graph theory, S16 random walks and diffusion). File: notes/onenote/gt8.tex
26 questions (S15: 14, S16: 12). ch35: GT15#1-14, GT16#1-9; ch36: GT16#10-12. Interview-tagged: GT15#2, #4, #5, #14, GT16#2, #3, #5, #6, #7.
Figures (scripts/fig_gt8_*.py): ch35_gt_ipr, ch35_gt_modes, ch35_gt_mixscale (data scripts/gt8_mix.json), ch35_gt_returnprob, ch36_gt_stability.
## S15
- 15.1 intro | DUP ch35:jr-x-4 (and ch35:gt-15-1 gives the variational viewpoint)
- 15.2 eigenvalues/eigenvectors | ch35:gt-15-1 (+DUP ch35:adjspec, ch35:gt-5-12)
- 15.3 adjacency spectrum | DUP ch35:adjspec, ch35:gt-5-8; plus ch35:gt-15-8
- 15.4 Laplacian | DUP ch35:laplacian, ch35:gt-5-1; plus ch35:gt-15-2
- 15.5 combinatorial Laplacian | ch35:gt-15-2 (DUP ch35:laplacian, ch35:gt-28-11)
- 15.6 normalised Laplacian | ch35:gt-15-2 (DUP ch35:gt-5-2)
- 15.7 ordering and multiplicity | ch35:gt-15-1 (DUP-partial ch35:gt-5-9)
- 15.8 algebraic connectivity | DUP ch35:lambda2; plus ch35:gt-15-3
- 15.9 Fiedler vector, partitioning | ch35:gt-15-3
- 15.10 spectral clustering | ch35:gt-15-4 (DUP ch35:spectral, ch36:spectral for two groups)
- 15.11 spectral graph partitioning | ch35:gt-15-3, ch35:gt-15-4
- 15.12 Cheeger inequality | DUP ch35:cheeger, ch35:gt-28-12; plus ch35:gt-15-5 (Mohar form)
- 15.13 isoperimetric properties | ch35:gt-15-5
- 15.14 spectral radius and connectivity | ch35:gt-15-6 (DUP-partial ch35:gt-5-11)
- 15.15 spectral moments | ch35:gt-15-7
- 15.16 spectral density | ch35:gt-15-8
- 15.17 graph energy | ch35:gt-15-10
- 15.18 eigenvector localization | ch35:gt-15-11
- 15.19 spectral properties of random graphs | ch35:gt-15-8, ch35:gt-15-7
- 15.20 scale-free spectra | ch35:gt-15-9
- 15.21 Laplacian eigenmodes, structure | ch35:gt-15-12
- 15.22 graph signal processing | ch35:gt-15-13 (DUP-partial ch35:gft, ch35:gfilter)
- 15.23 applications to network dynamics | ch35:gt-15-14
## S16
- 16.1 random walks on graphs | ch35:gt-16-1 (DUP-partial ch35:randomwalk)
- 16.2 discrete-time | ch35:gt-16-1
- 16.3 continuous-time | ch35:gt-16-1
- 16.4 transition matrices | ch35:gt-16-1 (DUP ch35:gt-5-2)
- 16.5 Markov chains/property | ch35:gt-16-2
- 16.6 stationary distributions | ch35:gt-16-2 (DUP ch35:randomwalk for pi=d/2m)
- 16.7 detailed balance, reversibility | ch35:gt-16-3
- 16.8 ergodicity, irreducibility | ch35:gt-16-2
- 16.9 periodicity | ch35:gt-16-2, ch35:gt-16-1 (DUP-partial ch35:randomwalk)
- 16.10 mixing time | ch35:gt-16-4 (DUP-partial ch35:randomwalk)
- 16.11 first-passage, first-return | ch35:gt-16-5
- 16.12 mean first-passage time | ch35:gt-16-5, ch35:gt-16-6 (cover time)
- 16.13 random-walk centrality | DUP ch36:gt-8-10 (staged in gt5; also commute time in ch35:reff)
- 16.14 hitting probabilities | ch35:gt-16-7
- 16.15 absorbing random walks | ch35:gt-16-7
- 16.16 diffusion processes | ch35:gt-16-8
- 16.17 continuous-time diffusion equations | ch35:gt-16-8, ch35:gt-16-1
- 16.18 diffusion and the Laplacian | ch35:gt-16-8
- 16.19 heat kernels | ch35:gt-16-9
- 16.20 spectral decomposition of diffusion | ch35:gt-16-8, ch35:gt-16-9
- 16.21 random walks and community detection | ch36:gt-16-10
- 16.22 PageRank as random walk | DUP ch36:pagerank, ch35:pagerank, ch36:gt-8-7; plus ch36:gt-16-11
- 16.23 transport and spreading | ch36:gt-16-12
## Notes
- All numbers computed (networkx/numpy/scipy); simulations: random walks 2e4-1e5 runs.
- Statements stated from literature, not derived here (named in text): Friedman/Alon-Boppana, Chung-Lu-Vu radius, Farkas tail exponent 2g-1, Feige 4/27 n^3, Cooper-Frieze cover time, Andersen-Chung-Lang bound (order only), Diaconis-Holmes-Neal lifting, Fiedler nodal domains (checked numerically on 2109 graphs).
- Cross references only to ch35/ch36 labels existing in the chapter files or in gt8.tex itself.
