# cp_p003 report
WROTE P53 -> ch10:cp-p53
DUP P54 -> ch10:more-sampling (variance of time average, 2T_I/T result)
WROTE P55 -> ch10:cp-p55
WROTE P56 -> ch10:cp-p56
WROTE P57 -> ch10:cp-p57
WROTE P58 -> ch10:cp-p58
WROTE P59 -> ch12:cp-p59
WROTE P60 -> ch12:cp-p60
WROTE P61 -> ch10:cp-p61
WROTE P62 -> ch10:cp-p62
WROTE P63 -> ch12:cp-p63
DUP P64 -> ch12:jq-6 (also ch12:more-realiz): nu_T <= k/(3 S_max) realizability bound
WROTE P65 -> ch10:cp-p65
WROTE P66 -> ch10:cp-p66
WROTE P67 -> ch10:cp-p67
DUP P68 -> ch10 tag 20250120#44 (no label; V/U_c derived from continuity and self-similarity, equivalent relation)
WROTE P69 -> ch10:cp-p69 (re-derives the continuity relation inline)
Notes: source answers were all empty, so all solutions are written fresh. P60: the source's A_ki R_ij A_jl was read as A R A^T (garbled); theta_R=68.4 deg (new axis 1 = minor axis; major axis at -21.6 deg), theta_S=45 deg, eigenvalues 1.207, 0.52, 0.273 (numpy-checked). P67/P69 numbers (a=46.9, -0.586, ratio 6.2, 0.0138, -0.113) checked by sympy/numpy; S=0.094 is Pope's value, taken from the problem statement's a~47. P53 assumes independent samples. No figures. Python note: numpy only available via `py`, not `python`.
