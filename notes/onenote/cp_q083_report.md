WROTE Q1686 -> ch26:cp-q1686
DUP Q1683 -> ch26:scallop (Stokes equations from NS, Re scaling; also ch24:stokesflow)
DUP Q1684 -> ch26:scallop (also ch24:stokesflow)
DUP Q1685 -> ch26:stokesdrag (also ch24:stokesflow)
DUP Q1687 -> ch24:oseen (Stokes paradox for the cylinder)
DUP Q1688 -> ch24:oseen
DUP Q1689 -> ch24:oseen (Stokes inner / Oseen outer regions, validity at r ~ a/Re)
DUP Q1690 -> ch26:scallop (reversibility; also ch24:stokesflow)
WROTE Q1691 -> ch26:cp-q1691
WROTE Q1692 -> ch26:cp-q1692
WROTE Q1693 -> ch26:cp-q1693
DUP Q1694 -> ch24:stokes1 (first problem; second problem in ch24:stokes2 / ch26:stokes2)
DUP Q1695 -> ch24:stokes1 (also ch26:stokes1)
DUP Q1696 -> ch24:stokes1 (layer thickness; 1% value 3.64 sqrt(nu t) verified)
DUP Q1697 -> ch24:stokes1 (wall shear stress)
DUP Q1698 -> ch24:stokes2 (also ch26:stokes2)
DUP Q1699 -> ch24:stokes2 (Stokes layer thickness; contrast with first problem is in cp-q1702)
WROTE Q1700 -> ch26:cp-q1700
DUP Q1701 -> ch26:cp-q1700 (vorticity diffusion/confinement written there)
WROTE Q1702 -> ch26:cp-q1702
WROTE Q1703 -> ch26:cp-q1703
WROTE Q1704 -> ch26:cp-q1704
WROTE Q1705 -> ch26:cp-q1705
DUP Q1706 -> ch26:blasius (similarity of Prandtl equations; power-law edge velocity case in ch26:falknerskan)
DUP Q1707 -> ch26:blasius (Blasius transformation; derivation checked correct)
Corrections to source: Q1686 source says drag is "entirely viscous, not pressure"; for a sphere one third is pressure (2 pi mu a U) and two thirds friction, both of viscous origin, p ~ mu U/L (verified by integration). Q1691 source stresslet formula lacked the factor 3 and sign (u_i = 3 x_i x_j x_k S_jk/(8 pi mu r^5) for extensile pair). Q1705 source claims Stokes layer needs Re_s << 1; wrong, the convective term vanishes identically for an infinite plate, so the solutions are exact at any Re (limits are instability and finite geometry). Q1704 source solution correct; wall shear phase (lag pi/4) added.
Verification: notes/onenote/cp_q083_verify.py (Stokes sphere field, dissipation = 6 pi, drag split, Laplace inversion, Stokes layer/third-problem PDE residuals, settling numbers).
Caveat: the critical Re_s for transition of oscillatory Stokes layers is quoted only qualitatively (several hundred in experiments).
