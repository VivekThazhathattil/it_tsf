DUP Q1742 -> ch10:20250108#16 (tag; Reynolds decomposition; also 20250106#10)
DUP Q1743 -> ch10:20250108#17/#18 (incompressible RANS); Favre part -> ch10:more-favre, ch12 Favre question
DUP Q1744 -> ch10:20250108#19/#20 (Reynolds stress meaning), ch11:20250203#89
DUP Q1745 -> ch10:20250108#21 (closure problem), ch29 interview closure question, ch12:20250214#135 (Reynolds stress equation)
DUP Q1746 -> ch10:20250106#11/#12/#13, ch10:c2-p79 (time/ensemble/space averages), ch10:more-favre (Favre)
WROTE Q1747 -> ch10:cp-q1747
DUP Q1748 -> ch11:20250203#91 (Boussinesq hypothesis)
WROTE Q1749 -> ch32:cp-q1749
DUP Q1750 -> ch11:20250203#89 (Reynolds stress tensor properties), ch10:20250108#20
WROTE Q1751 -> ch12:cp-q1751
WROTE Q1752 -> ch12:cp-q1752
DUP Q1753 -> ch11:20250205#104 (production term), ch11:20250205#101
DUP Q1754 -> ch11:20250205#102 (TKE equation derivation)
DUP Q1755 -> ch11:20250205#102 / ch12:20250210#116 (TKE terms)
DUP Q1756 -> ch11:comp-p2-40 (label 202602171129), ch11:20250205#104, ch30 production P+ question
WROTE Q1757 -> ch10:cp-q1757
DUP Q1758 -> ch12:20250212#119 (gradient diffusion of TKE transport)
DUP Q1759 -> ch11:more-budget (log-layer P~eps), ch10:notebook P144, ch12 log-layer eps equation
WROTE Q1760 -> ch11:cp-q1760
DUP Q1761 -> ch13:qa-int (20250221#152, L = k^{3/2}/eps), ch12:20250212#120 (nu_t = Cmu k^2/eps), ch13:202602171127
WROTE Q1762 -> ch29:cp-q1762
DUP Q1763 -> ch11:20250205#104 / #101 (production as exact exchange mean-to-turbulent energy)
Corrections to source answers:
- Q1762: source writes stable stratification as drho/dz>0 and Ri_g with (g/rho0)(drho/dz) in the numerator; correct is drho/dz<0 and Ri=N^2/S^2 with N^2=-(g/rho0)drho/dz (the source's own N^2 definition agrees with this). Also, 0.25 is only an order-of-magnitude threshold, stated so.
- Q1757: source calls nu<d_j u_i d_j u_i> and 2nu<s_ij s_ij> equivalent; they differ by nu d_i d_j <u_i' u_j'> (zero only in homogeneous turbulence). Derived and symbolically checked.
- Q1760: the source quotes P+ = O(10^-1) in the buffer layer; derived P+ = g(1-g) <= 1/4 (peak 0.25), y+~12 from DNS memory (stated as DNS value, not derived).
Caveats: DUPs for items with partial overlap (Q1746, Q1749-type comparisons) were judged by content of existing chapter titles; Q1749 and Q1752 are the closest calls (Q1749 overlaps ch14 Reynolds-vs-filter and ch32 POD/DMD questions but adds the unified comparison and a numerical POD/DMD check). Verification: notes/onenote/cp_q086_verify.py. Existing tagged questions without \label are cited by tag.
