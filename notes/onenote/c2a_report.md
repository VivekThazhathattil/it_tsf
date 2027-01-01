# c2a report (compre_2 pages 1-24, 55 images, all read)
Format: page | item | status. Tag prefix C2-; labels chNN:c2-pN. `[20250322#254]` below means the existing ch15 qa with that tag (no label of its own).

1 | "000", images p1_01..p1_05 | NOT CONTENT: five photographs of people, no text on the page; nothing to convert
2 | Sol 003-1 forward difference operator (p2_01) | WRITTEN ch15:c2-p2
3 | Sol 003-2 backward difference operator (p3_01) | WRITTEN ch15:c2-p3
4 | Sol 003-3 central difference operator (p4_01, p4_02) | WRITTEN ch15:c2-p4 (notation corrected: standard delta is half-step, the pasted delta is mu*delta)
5 | Sol 003-4 mixed/second difference (p5_01) | WRITTEN ch15:c2-p5
6 | "What is it?" (p6_01) | DUP ch15 [20250322#254] / [20250324#258]
6 | "Derive the scheme for first derivative" (p6_03, p6_04, p6_05) | DUP ch15 [20250322#254]; coefficient matching only recapped inside ch15:c2-p6
6 | "What about the tridiagonal system?" (p6_06, p6_07, p6_08) | WRITTEN ch15:c2-p6 (worked 5x5 example, Thomas algorithm, boundary rows)
6 | "Why our solver doesn't use it?" (p6_02, the general disadvantage) | WRITTEN ch15:c2-p6-b in general form; the part specific to the user's own solver is UNPLACED: depends on the solver/case, cannot be answered without it
7 | Sol 021-1 Godunov's idea, local wave interaction, why the discontinuity arises, FD applicability, example (p7_01..p7_04) | WRITTEN ch15:c2-p7 (p7_04 is cut off in the pasted image after "These waves may be:"; completed as shock/rarefaction/contact with a Burgers example I computed)
8 | Sol 021-2 Lax-Friedrichs, origin of the average (p8_01, p8_02) | WRITTEN ch15:c2-p8
9 | Tp 009-5 rotation invariance of Navier-Stokes (p9_01..p9_07) | WRITTEN ch24:c2-p9 (symbolic check added; extra remarks on reflection and rotating frame)
10 | Tp 011-4 continuous Fourier transform and DFT (p10_01) | WRITTEN ch29:c2-p10
11 | Tp 013-1 incompressibility in Fourier space k.u=0 (p11_01) | WRITTEN ch29:c2-p11
12 | Tp 013-2 spectral Navier-Stokes, linear terms and convolution (p12_01, p12_02) | WRITTEN ch29:c2-p12 (the existing ch13 ns-triad/ch29 galerkin only quote the final equation, no term-by-term derivation)
12 | product rule G_i = d_j(u_i u_j), G_ij convolution (p12_03) | WRITTEN inside ch29:c2-p13
13 | Tp 013-3 solenoidal projection of G_i (p13_01) | WRITTEN ch29:c2-p13
14 | Tp 013-4 pressure elimination, P_ij (p14_01) | WRITTEN inside ch29:c2-p13 (label c2-p13 covers pages 12_03, 13, 14)
15 | Tp 013-5 advantages of the spectral formulation (p15_01) | WRITTEN ch29:c2-p15 (limits and numbers added)
16 | Tp 014-1 triads (p16_01) | WRITTEN ch29:c2-p16 (ch29:more-triads is the 2-D energy/enstrophy question: distinct)
17 | Tp 014-2 energy spectrum E(k) (p17_01) | WRITTEN ch13:c2-p17 (the existing ch13 [20250305#183] defines E(kappa) but has no Parseval derivation or normalisation check)
18 | Tp 014-3 Parseval, total kinetic energy (p18_01) | WRITTEN inside ch13:c2-p17 (2*pi factor of the pasted continuous version corrected)
19 | Tp 014-4 modal energy equation dE/dt=-T-2 nu k^2 E (p19_01) | WRITTEN ch29:c2-p19 (sign convention of T fixed: the pasted T is a loss, but later text uses it as a gain)
20 | Tp 014-5 properties of the transfer term T(k) (p20_01) | WRITTEN ch29:c2-p20 (triad detailed balance proved) and ch29:c2-p22 (sign pattern); the bullet "integral T=0" is also DUP ch13:more2-lin
21 | Tp 015-1 dissipation spectrum D(k)=2 nu k^2 E (p21_01) | WRITTEN ch13:c2-p21 (distinct from the definition in ch13 [20250305#183] and from ch13:comp-p2-34)
22 | Tp 015-2 dK/dt=-eps (p22_01, p22_02) | WRITTEN inside ch13:c2-p21
22 | steps 1-2 integral T=0 from the budget (p22_03, p22_04) | WRITTEN inside ch13:c2-p21
22 | "why does the nonlinear term conserve energy" (p22_05) | DUP ch13:more2-lin (physical-space argument); also quoted in ch29:c2-p22
22 | triadic interpretation T(k)+T(p)+T(q)=0 (p22_06) | WRITTEN ch29:c2-p20 (the pasted line is not proved there; proof supplied)
22 | physical interpretation, sign pattern of T (p22_07) | WRITTEN ch29:c2-p22 (the pasted claim that T<0 again near the dissipation range is wrong, corrected)
23 | Tp 015-3 vorticity is a pseudovector (p23_01) | DUP ch24:note-20240922-3
24 | Tp 015-4 vorticity transport equation (p24_01) | DUP ch25:vteq
24 | terms: stretching, tilting, diffusion, 2-D (p24_02) | DUP ch25:vteq and ch25:stretch

Errors found in the pasted solutions (all corrected in the answers): delta operator notation (p4); sign convention of the transfer T inconsistent between pages 19, 20 and 22; "T<0 near the dissipation range" (p22_07); missing (2 pi)^d factor in the continuous Parseval statement (p17/18); p6_07 example matrix omits the known boundary derivatives that must go to the right-hand side.

Counts: 55 images read; 20 questions written (ch13 x2, ch15 x8, ch24 x1, ch29 x9); 3 pages DUP (23, 24, and 6 partly) plus 1 sub-item DUP (p22_05); 1 page not content (1); 1 UNPLACED sub-item (solver-specific part of p6).
Figures (scripts/fig_c2a_*.py -> figures/): ch15_c2_fdorders.pdf (used in c2-p4), ch15_c2_godlf.pdf (used in c2-p7 and c2-p8), ch29_c2_burgersT.pdf (used in c2-p22). scripts/fig_c2a_checks.py reproduces every other number quoted (no figure).
