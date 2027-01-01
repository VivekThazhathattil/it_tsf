# cp_p004 report (batch p004, P70..P104)
WROTE P70 -> ch10:cp-p70
WROTE P71 -> ch12:cp-p71
SKIP P72 asks to compare L11 with visible jet widths in two figures that are not available
WROTE P73 -> ch10:cp-p73
WROTE P74 -> ch10:cp-p74
WROTE P75 -> ch10:cp-p75
WROTE P76 -> ch10:cp-p76
WROTE P77 -> ch12:cp-p77
DUP P78 -> ch24:keb (kinetic-energy equation DE/Dt + div T = -2 nu S_ij S_ij with the same T is derived there; also ch24:energy)
WROTE P79 -> ch24:cp-p79
WROTE P80 -> ch24:cp-p80
WROTE P81 -> ch24:cp-p81
WROTE P82 -> ch12:cp-p82
DUP P83 -> ch11 question tagged [20250205#101] (no label; mean-flow kinetic-energy equation DE/Dt + div T = -P - eps, same T, P)
DUP P84 -> ch12:comp-p2-9 (fluctuation equation and exact k equation with T' derived; also ch12 [20250210#116] and [20250212#118])
WROTE P85 -> ch12:cp-p85
WROTE P86 -> ch28:cp-p86
SKIP P87 needs definitions of the time scales in "Table 5.2", not given and not reconstructible
DUP P89 -> ch29:more5-eps (eps = eps_tilde + nu d_i d_j <u_i u_j>); also ch13:more5-dissip
WROTE P88 -> ch10:cp-p88
WROTE P90 -> ch12:cp-p90
WROTE P91 -> ch12:cp-p91
WROTE P92 -> ch13:cp-p92
WROTE P93 -> ch10:cp-p93
WROTE P94 -> ch10:cp-p94
WROTE P95 -> ch10:cp-p95
WROTE P96 -> ch10:cp-p96
WROTE P97 -> ch10:cp-p97
WROTE P98 -> ch10:cp-p98
DUP P99 -> ch10 question tagged [20250115#33] (no label; integral momentum-deficit conservation of the plane wake)
WROTE P100 -> ch10:cp-p100
WROTE P101 -> ch10:cp-p101
WROTE P102 -> ch10:cp-p102
WROTE P103 -> ch10:cp-p103
WROTE P104 -> ch12:cp-p104

Counts: WROTE 28, DUP 5, SKIP 2. Chapters: ch10 16, ch12 7, ch13 1, ch24 3, ch28 1.

## Corrections to the source
- P86: the source estimate has no factor 1/2; the energy balance (and Crocco-Busemann) give Cp(T0-Tinf) = U0(UJ-U0)/2, so the max excess is (gamma-1)Ma^2/8. The printed "Ma^2/(4(gamma-1))" is dimensionally inconsistent; the factor is (gamma-1) in the numerator. Both factors are stated.
- P97: the printed sigma = 2 sqrt2 erf^-1(4/5) is the reciprocal; correct value 1/(2 sqrt2 erf^-1(0.8)) = 0.3902.
- P93/P94: the sign of the stream-difference in the garbled source was re-derived (V(+inf)-V(-inf) = Us[y0' + delta'(I+ - I-)]).
- P96: I0 = 0.24 is the problem's quoted value (gives 0.41 deg ~ 1/2 deg); the 10%-thickness erf with sigma 0.39 gives I0 = 0.156 and 0.27 deg. Both stated.

## Caveats
- P71 and P98 refer to measured data (a figure, experimental g(0), S) that are not in the batch: written as the criterion/derivation with illustrative numbers (threshold computed), explicitly saying the figure values are needed.
- P75 uses <u^2>_0/U0^2 ~ 0.075 (implied by the quoted -0.014); stated as the measured input.
- P74/P76/P93-95/P100-103 refer to equation numbers of the source text that were not given; the equations were reconstructed and fully stated in titles/answers.
- Numerics checked in notes/onenote/cp_p004_verify.py (numpy/sympy/scipy): P71 table, P75, P79/P81 identities, P80, P77/P85 random tests, P86, P88, P92 tensor algebra, P96, P97, P98, P101/P103, P76 identity.
- No figures made.
