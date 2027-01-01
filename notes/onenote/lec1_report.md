# lec1 report (pages 1, 2, 3, 21 of the OneNote section "Lectures")
Output: `notes/onenote/lec1.tex` (14 qa blocks, chapters 29, 01 and 14). Scripts: `scripts/fig_lec1_mf.py`, `fig_lec1_fin.py`, `fig_lec1_smag.py`, `fig_lec1_code.py` (the Burgers-LES run is cached in `notes/onenote/lec1_smag.npz`). Format: `page | item | status`.

## Page 1 (Vulpiani seminar, 26 images; items numbered k in slide order)
p1 | k=1 difficulties (img 04) | WRITTEN ch29:lec-p1-1
p1 | k=2 troubles from first principles / Euler vs NS singular limit / Gibbs ensemble / spectra sketch (img 05, 06 [same slide as 05], 07, 08) | WRITTEN ch29:lec-p1-2
p1 | k=3 non-Gaussian statistics, turbulence vs finance (img 09) | WRITTEN ch29:lec-p1-3 (partly related: ch29:more-intermittency, ch02:more3-incrementkl)
p1 | k=4 intermittent behaviour 3-D picture (img 10) | DUP ch29:more-intermittency, ch13:more-pmodel
p1 | k=5 closure hierarchy, BGGKY, quasi-normal closure (img 11) | DUP ch12:more6-iv-closure (+ ch12 closure section, ch29 interview closure question); my triad test of the quasi-normal closure stayed positive, so no distinct claim was made
p1 | k=6 fleas, Richardson verse, "does the wind have a speed" (img 12, 13) | WRITTEN ch29:lec-p1-6 (the t^3 law itself is ch29:richardson)
p1 | k=7 cascade cartoon, L/2, L/4, eta, universal ranges (img 14) | DUP ch13 [20250221#154], [20250221#155], [20250226#159], [20250305#184]
p1 | k=8 Weierstrass function (img 15) | WRITTEN ch29:lec-p1-8
p1 | k=9 "short turbulent journey" Sinai/Kolmogorov history quote (img 16) | SKIPPED, biographical quotation, no technical content
p1 | k=10 K41: dv~l^(1/3), eta=L Re^(-3/4), Landau remark (img 17, img 18 is an unreadable 100x30 px fragment of a formula, content duplicated by the slide in img 17) | DUP ch13:more-pmodel, ch13 [20250221#155], ch29:k62 (Landau); img 18 UNREADABLE (tiny fragment)
p1 | k=11 5/3 spectrum with data collapse (img 19) | DUP ch13 [20250305#184], [20250226#159]
p1 | k=12 K62 lognormal zeta_p = p/3 + mu p(3-p)/18 (img 20, top) | DUP ch29:k62, ch29:anom
p1 | k=13 multifractal model 1983-84, its predictions (dissipation range, gradient PDF, acceleration PDF) (img 20, bottom) | WRITTEN ch29:lec-p1-13 (dissipation scale and Re-scaling of gradient moments; the acceleration PDF is not derived, no claim made)
p1 | k=14 first paper 1984 / last paper 2022 title slides (img 21, 22) | SKIPPED, bibliographic slides (the 1984 paper is cited in lec-p1-17)
p1 | k=15 NS scaling invariance, h not fixed by symmetry, K41 global invariance (img 23) | WRITTEN ch29:lec-p1-15
p1 | k=16 multifractal assumption, P(l,h)~l^(3-D), zeta_p=inf(hp+3-D) (img 24) | DUP ch29:multifractal (Legendre relation also re-derived inside lec-p1-17)
p1 | k=17 large deviations remark, parabolic D(h), random beta-model D(h) with x=7/8 (img 25) | WRITTEN ch29:lec-p1-17
p1 | k=18 Rome-Chicago: f(alpha), Renyi dimensions d_q (img 26) | DUP ch29:note-20241003-9, ch29:note-20241003-8, ch23:note-20241016-4
p1 | images 01, 02, 03 (title, summary of talk, Leonardo drawing / collaborators) | SKIPPED, title/outline/credits slides with no content to turn into a question
p1 | image 06 | identical slide to 05 (already used)

Images read: 26/26 of page 1. Accounted for: 01-03 skipped (title, outline, credits), 03/Leonardo sketch is an illustration only; 04 lec-p1-1; 05-08 lec-p1-2; 09 lec-p1-3; 10 dup; 11 dup; 12-13 lec-p1-6; 14 dup; 15 lec-p1-8; 16 skipped; 17 dup; 18 unreadable tiny fragment; 19 dup; 20 dup/lec-p1-13; 21-22 skipped; 23 lec-p1-15; 24 dup (+lec-p1-17); 25 lec-p1-17; 26 dup.

## Page 2 (Information theory; 19 images; k = order of the ids)
Id to k: 1=[20250102.1], 2=[20250116.1], 3=.2, 4=.3, 5=.4, 6=.5, 7=.6, 8=.7, 9=.8, 10=.9, 11=.10, 12=.11, 13=.12, 14=.13
p2 | k=1 [20250102.1] what does information theory study | DUP ch01 [20250102#1] (no label)
p2 | k=2 [20250116.1] examples of the four code classes (img 01 table) | WRITTEN ch01:lec-p2-2 (specific 4-symbol table with Sardinas-Patterson test and the unbounded-delay UD code; the general hierarchy is ch01 [20250109#33])
p2 | k=3 [20250116.2] non-singular (img 02) | DUP ch01 [20250109#31]
p2 | k=4 [20250116.3] uniquely decodable (img 03) | DUP ch01 [20250109#32]
p2 | k=5 [20250116.4] prefix code (img 04) | DUP ch01 [20250109#33]
p2 | k=6 [20250116.5] Venn diagram (img 05) | DUP ch01 [20250109#33] (figure ch01:fig-codes)
p2 | k=7 [20250116.6] objective of variable-length coding, L(C) (img 06) | WRITTEN ch01:lec-p2-7 (Lagrange relaxation, integer optimum by brute force; related but distinct: ch01:t36, [20250109#30])
p2 | k=8 [20250116.7] Kraft inequality (img 07) | DUP ch01:t35 [20250116#35]
p2 | k=9 [20250116.8] McMillan | DUP ch01:t35 (part c)
p2 | k=10 [20250116.9] prove Kraft (img 07, 08, 09, 10) | statement/tree proof DUP ch01:t35; the slide item "extend to infinite prefix code, l_max -> infinity" WRITTEN ch01:lec-p2-10 (also unary and Elias gamma)
p2 | k=11 [20250116.10] E L >= H via D(p||r)+log(1/c) (img 11, 12) | DUP ch01:t36 [20250116#36] (same identity, equality conditions c=1 and r=p)
p2 | k=12 [20250116.11] philosophy of compression (img 13, sentence cut off at the image edge) | WRITTEN ch01:lec-p2-12
p2 | k=13 [20250116.12] main idea of Shannon-Fano-Elias (img 14) | WRITTEN ch01:lec-p2-13 (idea; the construction itself is ch01 [20250116#37])
p2 | k=14 [20250116.13] w(n,eps) minimum Q-weight (img 15-19, a generic AI explanation pasted by the user) | DUP ch01:q-qweights [20250107#16] (the pasted explanation is generic; the book answer is the precise one)
Images read: 19/19. 01 lec-p2-2; 02-04 dup; 05 dup; 06 lec-p2-7; 07-10 Kraft (dup + lec-p2-10); 11-12 dup; 13 lec-p2-12; 14 lec-p2-13; 15-19 dup.
Duplicated rough answers by the user: [20250116.8] "McMillan inequality" is correct; [20250102.1] "limits of communication" is correct.

## Page 3 (Turbulent shear flows)
p3 | k=1 [20250117.1] Reynolds number invariance | DUP ch29:note-20250119-1 (the user's rough answer is correct and is covered there)
p3 | k=2 [20250117.2] empty line, no text | SKIPPED (no question)

## Page 21
p21 | k=1 "How does choosing a fixed C_s make the dissipation rate appear universal for the standard Smagorinsky model?" | WRITTEN ch14:lec-p21-1 (distinct from [20250324#263] which derives Lilly's constant; this one is the energy-balance reading plus a Burgers-LES test)

## Figures
figures/ch29_lec_weierstrass.pdf, ch29_lec_betamodel.pdf, ch29_lec_gradients.pdf, ch29_lec_equilib.pdf (scripts/fig_lec1_mf.py); ch29_lec_finance.pdf (fig_lec1_fin.py); ch14_lec_smag.pdf (fig_lec1_smag.py); ch01_lec_bits.pdf (fig_lec1_code.py). All viewed at 70 dpi.

## Notes
- Every number in lec1.tex is printed by the scripts or derived in the text (Weierstrass slopes 0.333/0.665, beta-model zeta_p and Legendre check 6e-11, kappa_p, sphere sampling, cascade flatness, Burgers-LES table, Huffman bit statistics, Sardinas-Patterson sets).
- Textbook constants used: Pope's C_2 about 2 (skewness from the 4/5 law), K62 mu=0.25 as stated assumption; "zeta_6 of order 1.8" as order of magnitude only. Literature named: Lee 1952 and Kraichnan 1973 (absolute equilibrium), Benzi-Paladin-Parisi-Vulpiani 1984 (on the slide), Richardson 1926.
- Not built, no git, chapters/*.tex untouched.
