# rbf2 report (page 2 "000 Jwala RBF PS", file lines 34..66 = ids 202602151504..202602151535)
Images: none on page 2 (images=0); page 1 is empty. Nothing unreadable.
Note on ids/labels: the instruction said ids 1501..1535 / k=34..66; file lines 34..66 are ids 202602151504..1535 (1501-1503 are file lines 31-33, left to the other agent). Labels use k = FILE LINE number (34..66), i.e. `ch32:rbf-34` .. `ch32:rbf-66`, so they cannot collide with the other agent (k<=33 by either counting). All items placed in `%%CH 32` (section "Computing turbulence").

page | item | status
2 | 202602151504 (inf-norm vs 2-norm) | WRITTEN ch32:rbf-34
2 | 202602151505 (Barba, convection order loss) | WRITTEN ch32:rbf-35 (mechanism derived; exact source claim not quoted)
2 | 202602151506 (rotationally invariant) | WRITTEN ch32:rbf-36
2 | 202602151507 (computing spectral accuracy) | WRITTEN ch32:rbf-37
2 | 202602151508 (multiquadric/IMQ; "multiquartic" read as multiquadric) | WRITTEN ch32:rbf-38
2 | 202602151509 (stagnation error) | WRITTEN ch32:rbf-39
2 | 202602151510 (shape parameter) | WRITTEN ch32:rbf-40
2 | 202602151511 (ill-conditioning) | WRITTEN ch32:rbf-41
2 | 202602151512 (discrete differentiation amplification) | WRITTEN ch32:rbf-42
2 | 202602151513 (appended polynomials in PHS) | WRITTEN ch32:rbf-43
2 | 202602151514 (fractional step, explicit conv+diff) | WRITTEN ch32:rbf-44 (partial overlap with ch15 fractional-step and ch32:projection-step QAs; more specific: explicit-explicit, TG test)
2 | 202602151515 (lid-driven cavity) | WRITTEN ch32:rbf-45
2 | 202602151516 (RBF-PS vs SPH) | WRITTEN ch32:rbf-46
2 | 202602151517 (shocks and RBF) | WRITTEN ch32:rbf-47
2 | 202602151518 (FVM at best 2nd order, inherent basis) | WRITTEN ch32:rbf-48 (ch32:schemes covers FD/FV/spectral generally, not this)
2 | 202602151519 (raise FVM order) | WRITTEN ch32:rbf-49
2 | 202602151520 (spectral element method) | WRITTEN ch32:rbf-50
2 | 202602151521 (Gauss-Lobatto points) | WRITTEN ch32:rbf-51
2 | 202602151522 (flat RBF ill-conditioning) | WRITTEN ch32:rbf-52
2 | 202602151523 (flat RBF accuracy) | WRITTEN ch32:rbf-53
2 | 202602151524 (Richardson extrapolation) | WRITTEN ch32:rbf-54 (existing ch32 verification QA only uses it for GCI; this is the general mechanism + Romberg)
2 | 202602151525 (parallel matrix inverse) | WRITTEN ch32:rbf-55
2 | 202602151526 (PHS RBF) | WRITTEN ch32:rbf-56
2 | 202602151527 (appended polynomials: why/when) | WRITTEN ch32:rbf-57
2 | 202602151528 (sparse LU) | WRITTEN ch32:rbf-58
2 | 202602151529#1 (solid boundaries) | WRITTEN ch32:rbf-59
2 | 202602151529#2 (moving boundaries, RBF) | WRITTEN ch32:rbf-60
2 | 202602151530 (where FD enters PHS RBF) | WRITTEN ch32:rbf-61
2 | 202602151531 (stencils in RBF-FD) | WRITTEN ch32:rbf-62
2 | 202602151532 (anisotropy via norm) | WRITTEN ch32:rbf-63
2 | 202602151533 (RBF-FD moving boundaries) | WRITTEN ch32:rbf-64
2 | 202602151534 (reduced filter order near wall) | WRITTEN ch32:rbf-65
2 | 202602151535 (FMM on RBF) | WRITTEN ch32:rbf-66
DUP: none (no existing question answers any of these items; grep of RBF/spectral/FV/Richardson/fractional-step/lid-driven titles in chapters/*.tex done).

Figures (scripts/fig_rbf2_*.py -> figures/ch32_rbf2_*.pdf, all viewed at 70 dpi): ch32_rbf2_norms (fig_rbf2_norms.py), ch32_rbf2_shape and ch32_rbf2_rates (fig_rbf2_interp.py), ch32_rbf2_lobatto (fig_rbf2_numerics.py), ch32_rbf2_lu (fig_rbf2_sparse.py). Other numbers (FV orders, Richardson, SPH vs RBF, RBF-FD orders, FMM ranks, 1-D wall collocation, Taylor-Green fractional step, ||D|| amplification) are printed by fig_rbf2_numerics.py / fig_rbf2_sparse.py / fig_rbf2_norms.py.
Self-check: 33 qa blocks, begin/end balanced, labels unique, braces and $ balanced per block, no \\ or refs in titles; a private test compile (scratchpad, preamble.tex + this file) built with no errors and no undefined references.
