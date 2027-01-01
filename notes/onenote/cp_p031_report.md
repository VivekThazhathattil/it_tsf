# cp_p031 report (P685..P701)
WROTE P685 -> ch39:cp-p685
WROTE P686 -> ch26:cp-p686
WROTE P687 -> ch26:cp-p687
WROTE P688 -> ch41:cp-p688
WROTE P689 -> ch41:cp-p689
WROTE P690 -> ch41:cp-p690
WROTE P691 -> ch41:cp-p691
WROTE P692 -> ch41:cp-p692
WROTE P693 -> ch41:cp-p693
WROTE P694 -> ch10:cp-p694
WROTE P695 -> ch10:cp-p695
WROTE P696 -> ch10:cp-p696
WROTE P697 -> ch10:cp-p697 (figure figures/ch10_cp_scatter.pdf, script scripts/fig_cp_p031_scatter.py)
WROTE P698 -> ch31:cp-p698
WROTE P699 -> ch13:cp-p699
WROTE P700 -> ch11:cp-p700
WROTE P701 -> ch11:cp-p701

Counts: 17 WROTE, 0 DUP, 0 SKIP. Chapters: 39:1, 26:2, 41:5, 10:4, 31:1, 13:1, 11:2.

Caveats / corrections (source answers were all empty):
- P685: the garbled equation was read as eps*(x^-2+cos(ln x)) f'' + cos x f' + sin x f = 0. The naive answer (outer cos x + left layer) is WRONG: cos x vanishes at pi/2 (turning point, resonant case b/|a'|=1); numerics (finite differences, eps down to 1e-4) show f ~ 0 in the interior and a single layer at x=2, f ~ cos2*exp(-0.408(2-x)/eps). The reason (C=0) is argued heuristically (Ackerberg-O'Malley resonance), not proved; stated as such.
- P686/P687: the book's eq. (10.99)/(10.100) are not available; I reconstructed f'''+f f''/2=0 with f'(+-inf)=1+-eps. The extra condition (f(0), i.e. cross-stream position) discussion is my own derivation and is verified numerically; no literature results quoted.
- P688: book eq. (11.10)/(11.26) not available; assumed FTCS heat equation, s<=1/2 (consistent with P689/P690).
- P690: D=1 assumed. P692: eqs (11.91)/(11.93) reconstructed as centred/upwind finite differences.
- P693: the book's Section 5 / eq. (11.110) not available; I solved an isothermal compressible NS model (p=rho c^2, no energy equation), stated in the answer. Results at Re=100 (61x61): u_min=-0.2057; Re=400 (101x101): -0.311, vs Ghia et al. -0.211 / -0.327 (quoted from memory, so flagged as such).
- P698/P699: material constants (air rho=1.2, cp=1005; water cp=4186, nu=1e-6) supplied by me and stated. P700: 0.25 mm corresponds to 5 nu/u* (y+=5); the 10.7 nu/u* convention would give 0.54 mm (noted).
- Verification scripts: notes/onenote/cp_p031_verify.py, cp_p031_verify2.py, cp_p031_verify3.py, cp_p031_fem.py, cp_p031_cavity.py (usage: python cp_p031_cavity.py Re M N tend sigma).
