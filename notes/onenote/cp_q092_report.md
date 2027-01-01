# cp_q092 report (batch q092, Q1858..Q1882)
WROTE Q1858 -> ch13:cp-q1858
WROTE Q1860 -> ch29:cp-q1860
WROTE Q1861 -> ch29:cp-q1861
WROTE Q1862 -> ch13:cp-q1862
WROTE Q1864 -> ch13:cp-q1864
WROTE Q1869 -> ch13:cp-q1869
WROTE Q1870 -> ch13:cp-q1870
WROTE Q1872 -> ch32:cp-q1872
WROTE Q1880 -> ch13:cp-q1880
WROTE Q1881 -> ch13:cp-q1881
WROTE Q1882 -> ch29:cp-q1882
DUP Q1859 -> ch29:anom (also ch29:cp-q1792)
DUP Q1863 -> ch31:spectra (Obukhov-Corrsin, Batchelor) and ch29:dual (2D inverse/forward cascades)
DUP Q1865 -> ch13 tag 20250221#155 (Kolmogorov scales by dimensional analysis, Re_eta=1); assumptions in 20250221#153 / 20250226#160
DUP Q1866 -> ch13:comp-p2-42 (where the dissipation range begins, (k eta)^{4/3}) and ch13:comp-p2-34
DUP Q1867 -> ch13:qa-cascade and ch13:note-20241101-8
DUP Q1868 -> ch13 tag 20250221#155
DUP Q1871 -> ch13:qa-eps-scaling (ratios eta/l0, u_eta/u0, tau_eta/tau0) and ch13:cp-q1880 (width of inertial range vs Re)
DUP Q1873 -> ch29:anom (intermittency), ch13:cp-q1870 (anisotropy), ch13:cp-q1880 (finite Re)
DUP Q1874 -> ch13:qa-eps-scaling
DUP Q1875 -> ch13:cp-q1880
DUP Q1876 -> ch13:qa-eps-scaling
DUP Q1877 -> ch13:cp-q1870 (local isotropy) and ch13 tag 20250221#153 (first similarity hypothesis)
DUP Q1878 -> ch13:qa-dns-cost (also ch13:more6-iv-cost)
DUP Q1879 -> ch13:cp-q1864 (three scale regimes) and ch13:cp-q1880 (scale separation)

Corrections / caveats
- Q1862/Q1869/Q1880: numbers come from cp_q092_verify.py (Pope model spectrum with constants C=1.5, beta=5.2, c_eta=0.40, c_L=6.78, p0=2 as I recall them from Pope 2000, sec. 6.5; the model's integral of 2 nu k^2 E gives 0.994 eps for L/eta=1000, which supports the constants). The rule "inertial range between L/6 and 60 eta" is also from Pope and is given as a rule of thumb. DNS "Re_lambda ~ 1000 on 1e10-1e11 points" is stated as of order.
- Q1858: source's "2 nu k^2 E ~ 0 in the inertial range" made quantitative (2.25 (k eta)^{4/3} fraction, verified numerically).
- Q1869: source's E~k^alpha exp(-beta k eta), alpha=3.3 not used; replaced by Pope model.
- Q1882: source claims observed eta/L exponents are "often slightly larger than 3/4"; I only state that the multifractal argument predicts larger magnitude and that observed effective exponents are model/moment dependent (no experimental claim).
- Q1860: source ranking kept as a qualitative ordering; added Corrsin-scale criteria (computed y+ >~ 570 for L_S/(60 eta) > 1 using kappa=0.41).
- Q1861: source derivation correct; added the K41 step needed to go from S3 to the typical increment.
- No figures. Verification script: notes/onenote/cp_q092_verify.py. Cross-refs \qref to ch13:cp-q1880, ch29:cp-q1882, ch13:cp-q1881 (all in this file) and ch29:anom (existing).
