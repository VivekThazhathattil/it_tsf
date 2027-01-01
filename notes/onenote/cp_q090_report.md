# cp_q090 report
WROTE Q1817 -> ch13:cp-q1817
DUP Q1818 -> ch13:20250221#155 (Kolmogorov scales by dimensional analysis, Re_eta=1; no label on that block)
DUP Q1819 -> ch13:20250226#160 (second hypothesis; no label) with ch13:qa-ranges
DUP Q1820 -> ch13:qa-ReL (also ch29:more-scales)
WROTE Q1821 -> ch13:cp-q1821
DUP Q1822 -> ch29:comp-p2-25 (also ch29:more6-real)
DUP Q1823 -> ch13:qa-dns-cost
DUP Q1824 -> ch13:more6-iv-ladder
DUP Q1825 -> ch13:qa-taylor (also ch13:20250303#175)
DUP Q1826 -> ch13:qa-eps-lg (also ch10:more-relambda)
DUP Q1827 -> ch10:more-relambda
DUP Q1828 -> ch13:qa-ReL (also ch29:more-scales)
DUP Q1829 -> ch13:qa-eps-lg
DUP Q1830 -> ch10:more-relambda
WROTE Q1831 -> ch13:cp-q1831
DUP Q1832 -> ch13:20250303#175 (also ch13:qa-ReL)
WROTE Q1833 -> ch13:cp-q1833
WROTE Q1834 -> ch13:cp-q1834
Corrections: Q1828 source answer is internally inconsistent (gets Re_lambda~Re_L^{1/2} then claims L/lambda~Re_lambda^{1/2}); correct: lambda/L~Re_L^{-1/2}, lambda/eta~Re_L^{1/4}~Re_lambda^{1/2}, L/lambda~Re_lambda (all DUP, nothing written). Q1831/Q1834 source says L/eta~Re_lambda^{3/2} (true up to prefactor (3/20)^{3/4}); I give prefactors computed with L=k^{3/2}/eps. Q1834 source "Re_lambda>~100 gives inertial range": I show with Pope's l_DI=60 eta, l_EI=L/6 that one decade needs Re_lambda~600 and ratio 1 at ~130, so 100 is only the onset.
Caveat: all numbers verified in numpy (scratchpad q090v.py). Q1821/Q1833 oceanic numbers (eps=1e-8, N^2=1e-5, u'=0.01) are illustrative.
