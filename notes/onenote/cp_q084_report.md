# cp_q084 report (batch q084, Q1708..Q1724)
WROTE Q1712 -> ch26:cp-q1712
WROTE Q1713 -> ch26:cp-q1713 (also covers Q1714)
WROTE Q1715 -> ch26:cp-q1715
WROTE Q1716 -> ch26:cp-q1716
WROTE Q1722 -> ch26:cp-q1722
WROTE Q1723 -> ch26:cp-q1723
WROTE Q1724 -> ch26:cp-q1724
DUP Q1708 -> ch26:blasius
DUP Q1709 -> ch11:more6-blasius (also ch26:blasiusnumbers)
DUP Q1710 -> ch26:falknerskan
DUP Q1711 -> ch26:falknerskan (beta meaning, range, beta_s)
DUP Q1714 -> ch26:cp-q1713
DUP Q1717 -> ch26:falknerskan (beta_s = -0.19884)
DUP Q1718 -> ch26:more-hiemenz (delta*=0.648, theta=0.292, H=2.22 vs 2.59)
DUP Q1719 -> ch24:jh
DUP Q1720 -> ch24:jh
DUP Q1721 -> ch24:jh
Corrections to source: Blasius tail (Q1716) had sign error of amplitude constant (A<0); source compared f''(0)=0.332 with 1.2326 across different normalisations (Q1713); source labelled converging wedge as alpha<0 (sign belongs to Re) (Q1722); Type I/II/III names are not standard, replaced by computed branch structure (Q1723).
Verification: notes/onenote/cp_q084_verify.py (Blasius, Hiemenz, Falkner-Skan beta_s=-0.198840, Jeffery-Hamel Re_c(alpha), flux fold R_Q max 20.49 at Re=67 for 15 deg). Runtime ~2.5 min.
Caveat: further multi-reversal JH families are mentioned qualitatively, not computed. Q1720/1721 are DUP of ch24:jh since it already derives the same ODE (more tersely).
