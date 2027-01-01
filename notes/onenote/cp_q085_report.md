# cp_q085 report (Q1725..Q1741): 15 WROTE, 2 DUP, 0 SKIP
WROTE Q1725 -> ch26:cp-q1725
WROTE Q1726 -> ch26:cp-q1726
WROTE Q1727 -> ch26:cp-q1727
WROTE Q1728 -> ch26:cp-q1728
WROTE Q1729 -> ch26:cp-q1729
WROTE Q1730 -> ch26:cp-q1730
WROTE Q1731 -> ch26:cp-q1731
WROTE Q1732 -> ch28:cp-q1732
WROTE Q1733 -> ch28:cp-q1733
DUP Q1734 -> ch28:ekman (Ekman spiral, wall layer, same solution and rotation explanation)
DUP Q1735 -> ch28:ekman (delta_E = sqrt(2 nu/f) and its scaling)
WROTE Q1736 -> ch28:cp-q1736
WROTE Q1737 -> ch28:cp-q1737
WROTE Q1738 -> ch28:cp-q1738
WROTE Q1739 -> ch28:cp-q1739
WROTE Q1740 -> ch28:cp-q1740
WROTE Q1741 -> ch28:cp-q1741
## Corrections to source answers
- Q1726: source says no closed form exists; one integration plus multiplier F' gives an elliptic quadrature (Jeffery/Hamel form); only the elementary closed form is lacking (checked numerically).
- Q1731: source says alpha->0 gives F'''=0 (Poiseuille); true only if alpha*Re -> 0. At fixed alpha*Re the limit F'''+2R F F'=0 stays nonlinear, separation at R_c=10.31 (Beta-function closed form, verified).
- Q1730: Hiemenz stagnation flow is an exact solution of full Navier-Stokes (source calls it a boundary-layer approximation).
- Q1736: source M = k x tau/(rho f) points left in the Northern Hemisphere; correct is M = tau x k/(rho f) (right). Verified by numerical depth integration.
- Q1732: nonlinear term is exactly zero (w=0 from continuity), not merely small Ro.
- Q1728: source Re_c ~ C/alpha made quantitative (C = 10.3).
## Caveats
- All numbers come from cp_q085_verify.py (same folder; needs numpy/scipy). Alpha=15 deg values agree with ch24:jh (Re_c=38.2).
- Q1728/Q1725 stability statements are Rayleigh-type arguments plus steady separation; no linear eigenvalue calculation was done. Experimental diffuser angle ("order 10 deg") and stratified-depth scaling u*/sqrt(fN) are stated as "of order"/empirical.
- Q1739 turning angles (8.5, 10.7, 14.4 deg) are for the idealised K=kappa u* z model.
- Existing ch24:jh is a broad JH question (derivation, Stokes limit, Re_c); Q1729 written anyway as it adds flux normalisation and pressure. Overlap of Q1738/Q1736 with ch28:ekman (transport, pumping as part) and ch31:iq-3 judged partial, not duplicate.
