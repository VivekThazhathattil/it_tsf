WROTE Q357 -> ch41:cp-q357
WROTE Q358 -> ch41:cp-q358
DUP Q359 -> ch38:jq-11 (truncation vs round-off, optimal step; also ch33:ml-1-23)
WROTE Q360 -> ch41:cp-q360
WROTE Q361 -> ch41:cp-q361
WROTE Q362 -> ch41:cp-q362
DUP Q363 -> ch41:cp-q352 (also ch15:c2-p2, ch15:c2-p3, ch15:c2-p4)
DUP Q364 -> ch15:c2-p2 / ch15:c2-p4 / ch15:c2-p5 (forward, central, second difference truncation errors; also ch41:cp-q350)
DUP Q365 -> ch15:c2-p4 (central difference second order, halving h)
DUP Q366 -> ch41:cp-q351 (Taylor-series procedure for order and leading error)
DUP Q367 -> ch41:cp-q357 (consistency; central difference consistency also in ch15:c2-p4)
WROTE Q368 -> ch41:cp-q368
WROTE Q369 -> ch41:cp-q369
DUP Q370 -> ch38:jq-11 (truncation vs round-off, optimal h)
DUP Q371 -> ch41:cp-q360 (modified equation: upwind diffusion/dispersion and central differences are covered there; related ch15:more4-modeq)
DUP Q372 -> ch38:jq-12 (order of accuracy from grid refinement, observed order, Richardson)
WROTE Q373 -> ch41:cp-q373
WROTE Q374 -> ch41:cp-q374
WROTE Q375 -> ch41:cp-q375
WROTE Q376 -> ch41:cp-q376
WROTE Q377 -> ch41:cp-q377
WROTE Q378 -> ch41:cp-q378
DUP Q379 -> ch41:cp-q375 (consistency and leading truncation error of FTCS; the cp-q375 answer includes both)
WROTE Q380 -> ch41:cp-q380
WROTE Q381 -> ch41:cp-q381

Counts: WROTE 15, DUP 10, SKIP 0. All in ch41.

Corrections to source answers:
- Q360: the dispersive coefficient was given as -a dx^2/6 (no Courant factor). Correct (verified symbolically by expanding the amplification factor): -(a dx^2/6)(1-nu)(1-2nu) u_xxx.
- Q371 (merged into Q360): the source gives (1-nu^2); the correct factor is (1-nu)(1-2nu).
- Q368: the source writes the Lax theorem as "consistency + stability <=> convergence"; stated precisely, for a consistent scheme stability is equivalent to convergence.
- Q359/Q370 source: Q370 says h_opt ~ eps^(1/(p+1)) correctly; Q359 gives h_opt ~ eps^(1/3) for the central difference and eps^(1/2) for forward, also correct.

Caveats:
- Q363-Q366 overlap the staged ch41 batch cp_q021 (Q350-Q356) and ch15 C2-Sol003 questions, so they are reported as DUP.
- Q373 first-derivative part is also in ch15:more4-stretch; kept because the second-derivative result (first-order unless h+ - h- = O(h^2)) is new.
- Q378 and Q380 overlap Q377 in the von Neumann analysis; kept as they ask for different results (blow-up behaviour with numbers; Lax/consistency illustration with refinement experiments).
- Numbers verified in scratch scripts (sympy expansions, numpy experiments); no figures made.
