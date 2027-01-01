# cp_p027 report (P617..P633)
WROTE P617 -> ch25:cp-p617
WROTE P618 -> ch24:cp-p618
WROTE P619 -> ch25:cp-p619
WROTE P620 -> ch25:cp-p620
WROTE P621 -> ch25:cp-p621
DUP P622 -> ch24:more-index-notation (proves u.grad u = grad(q^2/2) - u x omega in index notation, i.e. the same acceleration identity)
WROTE P623 -> ch25:cp-p623
WROTE P624 -> ch24:cp-p624
WROTE P625 -> ch24:cp-p625
WROTE P626 -> ch24:cp-p626
WROTE P627 -> ch24:cp-p627
WROTE P628 -> ch24:cp-p628
WROTE P629 -> ch24:cp-p629
WROTE P630 -> ch24:cp-p630
WROTE P631 -> ch24:cp-p631
WROTE P632 -> ch24:cp-p632
WROTE P633 -> ch24:cp-p633
Corrections: P617 source gave omega_r = (1/r) du_z/dtheta - d(r u_theta)/dz; correct is (1/r) du_z/dtheta - du_theta/dz (fixed). P626: ch24 already has a small-cube symmetry argument in the Cauchy-stress question; P626 is the Gauss/epsilon_ijk route, treated as not a duplicate.
Caveats: numerical checks (P618, P620, P624, P628, P630, P633) in notes/onenote/cp_p027_verify.py (sympy not installed, numpy/scipy used; run without -I). P630 average pressure uses gauge pressure. No figures.
