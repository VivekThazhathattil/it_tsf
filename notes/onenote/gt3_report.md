# gt3 report (S5 Graph Representations and Matrix Theory; S28 Essential Theorems)
Output: notes/onenote/gt3.tex (%%CH 35: 16 qa, %%CH 36: 7 qa). Figures: figures/ch35_gt_spectra.pdf, ch35_gt_giant.pdf, ch36_gt_ws.pdf, ch36_gt_bapk.pdf (scripts/fig_gt3_*.py). Check scripts: scripts/gt3/chk_*.py.
Other agents' files were checked (gt1, gt2); S28 bullets already proved there are mapped (DUP), my duplicate drafts were removed.

## S5
- S5.1 Adjacency matrices | WRITTEN ch35:gt-5-1 (A with D, B, L; see also existing ch35:basics, ch35:walks); directed A in ch35:gt-5-5
- S5.2 Incidence matrices | WRITTEN ch35:gt-5-1
- S5.3 Degree matrices | WRITTEN ch35:gt-5-1, ch35:gt-5-2
- S5.4 Distance matrices | WRITTEN ch35:gt-5-3 (Graham-Pollak tree determinant, full proof)
- S5.5 Laplacian matrices | WRITTEN ch35:gt-5-1 (L=BB^T, PSD, kernel); existing ch35:laplacian
- S5.6 Normalized Laplacian | WRITTEN ch35:gt-5-2
- S5.7 Transition probability matrices | WRITTEN ch35:gt-5-2
- S5.8 Adjacency lists and edge lists | WRITTEN ch35:gt-5-4 (interview)
- S5.9 Directed graph matrices | WRITTEN ch35:gt-5-5 (out/in Laplacian, complex spectrum, directed matrix-tree); also DUP ch35:gt-2-5
- S5.10 Weighted and signed matrices | DUP ch35:gt-2-6 (weighted), ch35:gt-2-8 (signed Laplacian); one-line note in ch35:gt-5-5
- S5.11 Powers of adjacency matrices | WRITTEN ch35:gt-5-6 (closed walks, 4-cycles, bipartite test); base DUP ch35:walks
- S5.12 Counting walks | WRITTEN ch35:gt-5-6, DUP ch35:walks
- S5.13 Matrix-tree theorem | WRITTEN ch35:gt-5-7 (full proof, weighted, effective resistance)
- S5.14 Graph spectra and eigenvalue distributions | WRITTEN ch35:gt-5-8 (families, semicircle, Kesten-McKay, BA; figure); also ch35:gt-1-9
- S5.15 Algebraic and geometric multiplicity | WRITTEN ch35:gt-5-9
- S5.16 Perron-Frobenius | WRITTEN ch35:gt-5-10 (interview; full proof, periodicity, reducible)
- S5.17 Spectral radius | WRITTEN ch35:gt-5-11
- S5.18 Eigenvector properties | WRITTEN ch35:gt-5-12

## S28
- S28.1 Handshaking lemma | DUP ch35:gt-2-26 (also ch35:gt-1-4)
- S28.2 Euler's theorem | DUP ch35:gt-3-11
- S28.3 Euler's formula | DUP ch35:gt-4-2
- S28.4 Kuratowski | DUP ch35:gt-4-3 (hard direction only sketched there as here; no full proof in either file)
- S28.5 Menger | DUP ch35:gt-3-6 (full proof)
- S28.6 Hall | DUP ch35:gt-4-11
- S28.7 Konig | DUP ch35:gt-4-12
- S28.8 Cayley | DUP ch35:gt-3-17
- S28.9 Matrix-tree | WRITTEN ch35:gt-5-7
- S28.10 Perron-Frobenius | WRITTEN ch35:gt-5-10
- S28.11 Laplacian spectral properties | WRITTEN ch35:gt-28-11
- S28.12 Cheeger | WRITTEN ch35:gt-28-12 (proofs and tightness; base DUP ch35:cheeger)
- S28.13 Max-flow min-cut | DUP ch35:maxflow, ch35:gt-4-14, ch35:gt-4-15
- S28.14 Erdos-Gallai | DUP ch35:gt-2-30 (necessity proof there; sufficiency via ch35:gt-2-29)
- S28.15 Havel-Hakimi | DUP ch35:gt-2-29
- S28.16 Erdos-Renyi results | WRITTEN ch35:gt-28-16 (threshold catalogue; triangle moments delegated to ch35:gt-1-13)
- S28.17 Giant component | WRITTEN ch35:gt-28-17 (branching proof, duality, critical n^(2/3); figure); base DUP ch35:giant
- S28.18 Molloy-Reed | WRITTEN ch36:gt-28-18 (interview; tricky cases; base ch36:percolation)
- S28.19 Watts-Strogatz | WRITTEN ch36:gt-28-19 (figure)
- S28.20 Barabasi-Albert | WRITTEN ch36:gt-28-20 (exact master equation; figure)
- S28.21 Modularity | WRITTEN ch36:gt-28-21 (bounds proof, spectral form, karate numbers)
- S28.22 Generating functions | WRITTEN ch36:gt-28-22
- S28.23 Percolation thresholds/critical phenomena | WRITTEN ch36:gt-28-23
- S28.24 Structural controllability | WRITTEN ch36:gt-28-24 (interview)

## Caveats
- Fiedler-vector positive-set connectivity is reported as an empirical observation only (128/128 random graphs), not as a theorem.
- Cross-chapter references written in words (no \qref across chapters). Some qrefs point to labels in gt1/gt2 staged files (ch35:gt-1-10, gt-1-13, gt-2-5, gt-2-6, gt-2-8, gt-2-29, gt-2-30, gt-3-6, gt-3-17, gt-4-2, gt-4-11, gt-4-12), valid only once those are merged.
- Literature values quoted without recomputation: 2D percolation exponents (5/36, 4/3, 43/18, 187/91, 91/48), Kesten bond threshold 1/2, p_c(site)=0.5927 (checked by simulation to 0.5918), Barrat-Weigt scaling form for L(p) (not tested), Yuan et al. exact controllability.
