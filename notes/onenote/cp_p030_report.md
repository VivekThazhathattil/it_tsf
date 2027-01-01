# cp_p030 report (P668..P684)
WROTE P668 -> ch26:cp-p668
DUP P669 -> ch25:lamboseen
WROTE P670 -> ch26:cp-p670
WROTE P671 -> ch26:cp-p671
WROTE P672 -> ch26:cp-p672
WROTE P673 -> ch26:cp-p673
WROTE P674 -> ch26:cp-p674
DUP P675 -> ch26:blasius (Blasius ODE solved by Runge-Kutta shooting, f''(0)=0.33206)
WROTE P676 -> ch26:cp-p676
WROTE P677 -> ch26:cp-p677
DUP P678 -> ch26:more4-profile-table (sine profile, delta/x=4.795/sqrt(Re), Cf=0.655/sqrt(Re)); also ch26:vonkarman
WROTE P679 -> ch26:cp-p679
WROTE P680 -> ch26:cp-p680
WROTE P681 -> ch38:cp-p681
WROTE P682 -> ch39:cp-p682 (figure figures/ch39_cp_bl.pdf, script scripts/fig_cp_p030_bl.py)
DUP P683 -> ch26:suction (asymptotic suction profile u=U(1-exp(-v0 y/nu)), v=-v0)
WROTE P684 -> ch26:cp-p684
Corrections/caveats:
- P672: source final answer inconsistent (intermediate A wrong, drag taken as -4 pi mu A, quoted 2 pi mu a U(2mu+3mu')/(3mu+2mu')); correct Hadamard-Rybczynski F=2 pi mu a U (2mu+3mu')/(mu+mu'), F=-8 pi mu A, verified with sympy.
- P676: book values (0.74 cm, 0.2 N/m2, 1.05 cm, 0.14, 1.14 N) are reproduced only with plate length 1 m, not 10 m as stated; answer uses 10 m as given and notes this.
- P679: Fig. 10.12 not available; used Prandtl-Schlichting C_D=0.455/(log10 Re)^2.58-1700/Re (about 632 N per side).
- P673: constant B left to matching, as the problem says; force 4 pi mu B verified by sympy.
- Verification script: notes/onenote/cp_p030_verify.py
