# cp_q030 report (source Q526..Q550, all placed in ch41)
WROTE Q526 -> ch41:cp-q526
WROTE Q527 -> ch41:cp-q527
WROTE Q528 -> ch41:cp-q528
WROTE Q529 -> ch41:cp-q529
WROTE Q530 -> ch41:cp-q530
WROTE Q531 -> ch41:cp-q531
WROTE Q532 -> ch41:cp-q532
DUP Q533 -> ch41:cp-q360 (modified-equation procedure with upwind as the worked example; also ch15 existing upwind modified-equation question)
WROTE Q534 -> ch41:cp-q534
WROTE Q535 -> ch41:cp-q535 (Lax-Friedrichs is new; the upwind half duplicates cp-q360 and is only summarised)
WROTE Q536 -> ch41:cp-q536
WROTE Q537 -> ch41:cp-q537
WROTE Q538 -> ch41:cp-q538
WROTE Q539 -> ch41:cp-q539
WROTE Q540 -> ch41:cp-q540
WROTE Q541 -> ch41:cp-q541
WROTE Q542 -> ch41:cp-q542
WROTE Q543 -> ch41:cp-q543
WROTE Q544 -> ch41:cp-q544
WROTE Q545 -> ch41:cp-q545 (figure figures/ch41_cp_stabreg.pdf, script scripts/fig_cp_q030_stabreg.py)
WROTE Q546 -> ch41:cp-q546
WROTE Q547 -> ch41:cp-q547
WROTE Q548 -> ch41:cp-q548
WROTE Q549 -> ch41:cp-q549
WROTE Q550 -> ch41:cp-q550
## Corrections to source answers
- Q534: the source's cubic coefficient -(c dx^2/6)(1-lambda^2) comes from eliminating time derivatives with u_tt=c^2 u_xx only; that is the Lax-Wendroff coefficient. Correct FTCS coefficient is -(c dx^2/6)(1+2 lambda^2) (sympy expansion of ln G, and consistent with the dispersion series 1-(1/6+lambda^2/3)theta^2 of Q539). Q539, Q543 use the corrected value.
- Q548: source's "alternate sign" claim kept; added the numerical factors. Q530: source's last matrix row shown as "0 2 -2" kept (correct).
## Caveats
- Q541/Q538/Q468(cp, earlier) and Q531/Q536 overlap thematically with earlier staged cp-q468, cp-q360, cp-q395 but ask different tasks; written, not DUP.
- Numerics in notes/onenote/cp_q030_verify.py.
