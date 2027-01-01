# c2d report (c2 pages 73-96, 39 images, all read)
Format: page | item | status. Existing chapters were grepped by title and body; the book already treats almost all of this material, so only the more specific, not-yet-covered questions were written.

73 (Tp 037-1) img01 | velocity correlation R_ij(r), normalised rho_ij, longitudinal R(r), integral length scale | DUP ch13:qa-fg, ch13:qa-L (and ch13 notes 20250226#165/166, 20250303#168/169/172)
74 (Tp 037-2) img01 | integral time scale T_L = int R_uu dtau, "memory" of a fluid particle | DUP ch10:more-sampling, ch32:more2-neff, ch29:wk
75 (Tp 037-3) img01 | integral time scale T and Taylor hypothesis L ~ U T | DUP ch29:wk (hot-wire autocorrelation/Taylor), ch10:more-sampling
76 (Tp 037-4) img01 | WLLN in turbulence, independent samples spaced by T_I, ergodic time average | DUP ch20:lln, ch32:converge, ch10 qa 20250106#12 (T/(2T_I) independent samples)
77 (Tp 037-5) img01 | SLLN, weak vs strong law, time average in stationary ergodic flow | DUP ch20:note-20241012-13, ch20:note-20241018-4
78 (Tp 038-1) img01 | ergodic theorem stronger than LLN (dependent stationary processes), Reynolds stresses from long records | DUP ch20:comp-p3-24, ch20:note-20241018-4, ch01 qa 20250116#49
79 (Tp 038-2) img01 | table: time/space ergodicity for stationary, homogeneous, both, forced HIT | WRITTEN ch10:c2-p79 (more specific: four cases, decaying-turbulence and channel counter-examples with numbers)
80 (Tp 038-3) img01 | table of canonical flows: driver, homogeneous/inhomogeneous directions, anisotropy | WRITTEN ch10:c2-p80 (ch10 "canonical flows" question only lists the flows)
80 img02 | bullets: HSF, channel, TBL homogeneity | WRITTEN (part of ch10:c2-p80)
80 img03 | HSF: mean inhomogeneous, fluctuations homogeneous | WRITTEN ch10:c2-p80-b (Galilean argument, non-stationarity, growth numbers)
81 (Tp 039-1) img01 | sample moments (mean, raw, central), convergence to ensemble moments | WRITTEN ch20:c2-p81 (bias (N-1)/N, correlated-sample bias 1-2T_I/T, simulations)
82 (Tp 039-2) img01,02,03 | Reynolds-averaged equations derivation (continuity, expansion, averaged momentum, R_ij) | DUP ch10 qa 20250108#17 and #18 (vector and index derivations)
83 (Tp 039-3) img01,02 | pressure Poisson equation, instantaneous and averaged (mean-strain and turbulence sources) | WRITTEN ch12:c2-p83 (only the fluctuating-pressure version exists in ch12; mean version with identity, stagnation and channel checks is new)
84 (Tp 039-4) img01 | closure problem: 10 unknowns/4 equations, models | DUP ch10 qa 20250108#21, ch12:more6-iv-closure, ch29:more6-iv-closure
85 (Tp 039-5) img01,02 | fluctuating-velocity equation and the meaning of its terms | DUP ch12 qa 20250207#105 (equation ch12:eq-fluct with every term derived)
86 (Tp 040-1) img01,02 | production tensor P_ij, trace = k production | WRITTEN ch12:c2-p86 (distinct: derivation, tensor form convention, worked plane-strain example with negative production; simple-shear case is in ch12 qa 20250214#135)
87 (Tp 040-2) img01,02 | transport tensor D_ij: turbulent, pressure, viscous parts; text "redistributes, does not generate or dissipate" | WRITTEN ch12:c2-p87 (flux/divergence-theorem proof and near-wall balance viscous diffusion = dissipation)
88 (Tp 040-3) img01,02 | pressure-strain tensor, trace zero, redistribution | DUP ch12:more-pressurestrain (and ch12 qa 20250214#135)
89 (Tp 040-4) img01,02 | dissipation tensor, symmetric, PSD, trace = epsilon | WRITTEN ch12:c2-p89 (PSD proof, pseudo-dissipation caveat, numerical tensor example; ch12 only states the trace and local isotropy)
90 (Tp 040-5) img01-05 | full derivation of the Reynolds-stress transport equation (time derivative, convection, production, pressure, viscous, nonlinear, final equation) | DUP ch12 qa 20250207#105 (ch12:eq-rst) and 20250214#135
91 (Tp 041-1) img01,02 | transport decomposition D = D^(T)+D^(P)+D^(nu), redistributes only | covered by ch12:c2-p87 (WRITTEN there); also DUP of the derivation in ch12 qa 20250207#105
92 (Tp 041-2) img01 | why not DNS: scales, Delta x <~ eta, N ~ Re^{9/4}, RANS coarser mesh | DUP ch10 (cascade/"Computational consequence" qa), ch13 qa 20250307#189 (label ch13:fig-dnscost region), ch13 qa 20250310#194
93 (Tp 041-3) img01 | consequences of averaging: unclosed equations, closure problem | WRITTEN ch12:c2-p93 (together with p94)
94 (Tp 041-4) img01 | Markovian -> non-Markovian after averaging, memory | WRITTEN ch12:c2-p93 (toy model with memory kernel, figure ch12_c2_nonmarkov; no existing question; ch23 note 20241119#4 only tests Markovianity from data)
95 (Tp 041-5) img01 | limitations of turbulence modelling: tuning, universality, predictive power | DUP ch12:fig-more-choose (how to choose a model; "each closure encodes one calibration flow") and ch12 qa 20250214#136 (RANS consistency)
96 (Tp 044-4) img01 | energy cascade (injection, inertial range Pi=eps, dissipation), Richardson's verse | DUP ch29:more6-iv-cascade, ch13:more6-iv-ladder, ch29:lec-p1-6

Notes
- Errors/caveats in the pasted solutions: p85 first boxed fluctuation equation shows a "+ d(mean u_i'u_j')/dx_j" term on the right but the final form (minus d/dx_j(u_i'u_j' - mean)) is the correct one; p89 calls nu<du_i'/dx_k du_i'/dx_k> "the dissipation" (it is the pseudo-dissipation, equal to eps only in homogeneous turbulence; stated in ch12:c2-p89); the tensor form of P_ij on p86 depends on the convention for grad U (stated in ch12:c2-p86).
- UNPLACED: none.
- Figure: scripts/fig_c2d_nonmarkov.py -> figures/ch12_c2_nonmarkov.pdf (viewed at 70 dpi, no clipping), used in ch12:c2-p93.
