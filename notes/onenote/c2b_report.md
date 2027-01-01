# c2b report (compre_2 pages 25-48; 50 images, all read)
Output: notes/onenote/c2b.tex (11 questions, labels `chNN:c2-p<N>`). Figures: scripts/fig_c2b_all.py, fig_c2b_venn_galerkin.py, fig_c2b_lorenzpdf.py -> figures/ch{10,15,23,24,25,27,29}_c2b_*.pdf (7 figures, all viewed at 70 dpi).
Figure naming note: prefixed `chNN_c2b_` (batch prefix) instead of `chNN_c2_`.
page | item | status
25 | p25_01 elementary processes of turbulence (advection, stretching, tilting, twisting, straining, cascade, dissipation, reconnection) | WRITTEN ch29:c2-p25 (corrects "twisting" as independent term; adds Venn figure)
26 | text only: "Elementary turbulence processes venn diagram" (no images) | WRITTEN ch29:c2-p25 (Venn figure ch29_c2b_venn)
27 | p27_01..p27_06 heat equation by separation of variables (Dirichlet, Fourier sine series) | WRITTEN ch24:c2-p27 (fig ch24_c2b_heat; uniqueness proof, numbers computed)
27 | p27_07..p27_11 wave equation, characteristics, d'Alembert formula | WRITTEN ch25:c2-p27-b (fig ch25_c2b_dalembert; checked against finite differences)
27 | "Bonus:" line (empty, no text) | NOTHING TO ANSWER (empty)
28 | p28_01..p28_04 Fourier-Galerkin spectral solution of the periodic heat equation | WRITTEN ch15:c2-p28 (fig ch15_c2b_galerkin, spectral vs FD2 errors computed; note on lone Nyquist mode)
29 | p29_01..p29_03 inviscid Burgers: characteristics, s=u_x with ds/dt=-s^2, breaking time t_b=-1/min u0' | DUP ch24:more-burgers (Step 1 there has the same ds/dt=-s^2 derivation and shock time)
30 | p30_01..p30_06 Cole-Hopf transformation, heat-equation solution, explicit formula, nu->0 | WRITTEN ch24:c2-p30 (more specific than ch24:more-burgers, which only verifies the transformation for u0=sin x; two numerical checks)
31 | p31_01 definition of chaos (deterministic, sensitive dependence) | WRITTEN ch23:c2-p31 (merged with p43 Lyapunov exponent; fig ch23_c2b_lorenz; Lorenz lambda=0.907 computed)
32 | p32_01 Koch curve fractal dimension ln4/ln3 | DUP ch23:note-20241003-3 (Koch worked there, with computed box counts)
33 | p33_01 definition of fractal (self-similar, non-integer dimension) | DUP ch23:note-20241003-5 (and ch23:note-20241016-1)
34 | p34_01 fractal/box-counting dimension, turbulent interfaces, Lorenz D=2.06 | DUP ch23:note-20241003-3 (box counting) and ch23:note-20241003-11 (Lorenz attractor); the quoted values 2.3-2.4 and 2.06 were not verified and not reproduced
35 | p35_01 multifractal system, intermittency | DUP ch23:note-20241016-4 (and ch29:note-20241003-8, ch29:multifractal)
36 | p36_01 NS linearisation -> normal modes -> Orr-Sommerfeld -> critical Re -> Stuart-Landau | DUP ch26:more-orr-sommerfeld (OS derivation, neutral curve for plane Poiseuille, Re_c=5772), ch27:chebyshev, ch27:landau (Stuart-Landau)
36 | p36_02 supercritical vs subcritical sign of l_r | DUP ch27:landau, ch27:note-20241014-2
37 | p37_01 Stuart-Landau super/subcritical with quintic term, hysteresis | DUP ch27:landau, ch27:fig-more6-hyst, ch27 (normal-form question with mu*a-a^3 and mu*A+A^3-A^5)
37 | p37_02 neutral curve of the Orr-Sommerfeld problem (Re_c=5772, alpha_max=1.097, instability region) | DUP ch26:more-orr-sommerfeld (figure of the same neutral curve computed there); the printed value 1.097 not verified
38 | p38_01 Landau-Hopf picture of the route to turbulence | DUP ch27:chaos
38 | p38_02 flaws of Landau-Hopf (Ruelle-Takens, structural instability, spectrum, intermittency) | DUP ch27:chaos
38 | p38_03 definition of a Hopf bifurcation | DUP ch27:note-20241014-3
38 | p38_04 why a Hopf bifurcation is called a bifurcation (fork) | WRITTEN ch27:c2-p38 (fig ch27_c2b_hopf; normal form integrated numerically)
39 | p39_01..p39_03 Kelvin-Helmholtz vortex sheet, dispersion relation, growth rate, gravity and surface tension | DUP ch27:kh (general densities, growth rate sqrt(rho1 rho2) factor) and ch27:gravity (g and T)
40 | p40_01 broad range of coupled scales, triads, L/eta ~ Re^(3/4) | DUP ch13:qa-cascade (triads, cascade) with ch12:fig-dnscost and ch13:qa-dns-cost (L/eta ~ Re^(3/4))
41 | p41_01 same statement, short version | DUP ch13:qa-cascade (same item as page 40, merged)
42 | p42_01 turbulence depends on boundary conditions (chaos amplification) | WRITTEN ch10:c2-p42 (fig ch10_c2b_lorenzpdf; corrects the overstatement: realisation vs statistics)
43 | p43_01 Lyapunov exponent formula, chaos lambda>0 | WRITTEN ch23:c2-p31 (merged with page 31)
44 | p44_01 mixing enhancement, D_t~u'L, chi~D(grad theta)^2 | WRITTEN ch31:c2-p44 (corrects "grows with Re": chi independent of D)
45 | p45_01 unique features: intermittency, flatness, E(k)~k^(-5/3), anomalous zeta_n | DUP ch29:more-intermittency (flatness), ch29:anom (zeta_p != p/3), ch29:more-k41dimensional (-5/3)
46 | p46_01 random variable as measurable function | DUP ch20:note-20241119-2 and ch20:comp-p4-7 (measurability, pushforward); merged into the new probability-space question
47 | p47_01 probability measure axioms, pushforward law | WRITTEN ch20:c2-p47 (probability space, axioms, law; dice and probe examples; includes page 46 content as definitions)
48 | p48_01 CDF definition, properties, relation to density | WRITTEN ch20:c2-p48 (proofs of the four properties; mixed example; DUP in part with ch20:rp-rv-1, which only covers interval identities)
Totals: pages 24 (25-48); images 50 (p25 1, p27 11, p28 4, p29 3, p30 6, p31-p35 1 each, p36 2, p37 2, p38 4, p39 3, p40-p48 1 each; page 26 none); all read.
Written 11, DUP items 17 (merged into 10 distinct existing questions), unreadable 0, unplaced 0.
Verified numerically (scripts/fig_c2b_all.py, fig_c2b_venn_galerkin.py, fig_c2b_lorenzpdf.py and scratch checks): heat-rod values, d'Alembert vs finite differences (max diff 0.005), Fourier-Galerkin vs FD2 errors, Lorenz lambda1=0.907, logistic ln2, Hopf amplitude 0.2, Cole-Hopf tanh shock (error 1e-15) and step-down shock position, tilting/stretching rates 2.5 and 7.5 s^-1, Lorenz mean z (23.560, 23.562, 23.835), log-law roughness example.
Constants not derived: kappa=0.41, B=5.2 (Pope, Turbulent Flows, 2000); Re of order 50 for the cylinder wake (stated "of order").
