# cp_p002 report (source items P18..P52)
WROTE P18 -> ch20:cp-p18
WROTE P19 -> ch20:cp-p19
WROTE P20 -> ch20:cp-p20
WROTE P21 -> ch20:cp-p21
WROTE P22 -> ch20:cp-p22
WROTE P23 -> ch20:cp-p23
DUP P24 -> ch20:c2-p58-b (log-normal moments, mean, variance; the mu=-sigma^2/2 special case follows directly)
WROTE P25 -> ch20:cp-p25
WROTE P26 -> ch20:cp-p26
WROTE P27 -> ch20:cp-p27
WROTE P28 -> ch20:cp-p28
WROTE P29 -> ch20:cp-p29
SKIP P30 depends on the figure (Pope Fig. 3.12) which is not in the source; the natural trapezoid reading gives a^2=24/(5+2 sqrt3), not the garbled a^2 quoted (6/11)(1+2 sqrt3), so the problem cannot be reconstructed reliably
WROTE P31 -> ch20:cp-p31
WROTE P32 -> ch20:cp-p32
DUP P33 -> ch20:rp-cs-2 (Cauchy-Schwarz => |rho|<=1)
WROTE P34 -> ch20:cp-p34
WROTE P35 -> ch20:cp-p35
WROTE P36 -> ch20:cp-p36
WROTE P37 -> ch20:cp-p37
WROTE P38 -> ch20:cp-p38
WROTE P39 -> ch20:cp-p39
WROTE P40 -> ch20:cp-p40
WROTE P41 -> ch20:cp-p41
WROTE P42 -> ch06:cp-p42
WROTE P43 -> ch06:cp-p43
WROTE P44 -> ch10:cp-p44
WROTE P45 -> ch10:cp-p45
WROTE P46 -> ch10:cp-p46
WROTE P47 -> ch10:cp-p47
WROTE P48 -> ch10:cp-p48
WROTE P49 -> ch10:cp-p49
WROTE P50 -> ch10:cp-p50
WROTE P51 -> ch10:cp-p51
WROTE P52 -> ch10:cp-p52
## Notes
- Source answers were all empty; all solutions written from scratch. Numbers checked in cp_p002_verify.py (uniform kurtosis 9/5, gamma moments, kurtosis of mean 3.6 for exponential N=10, Cholesky/whitening Monte Carlo, P34 and P36 correlations).
- P45: the source's chain "= 2<udot^3> + 2<u udot uddot> = ..." is garbled; the derived identity is <u^2 u'''> = -2<u u' u''> = <u'^3>.
- P26: the PDF formula in the source (garbled) was rederived as f_Y = f/(dQ/dV); P31/P32/P37: equation numbers (3.82-3.110) refer to Pope's book, which is not available; the standard definitions were restated in the titles.
- P28 has no figure (the staircase/spike sketch is described in words); the script file cp_p002_verify.py is a verification helper only.
