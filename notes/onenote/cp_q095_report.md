# cp_q095 report (Q1915..Q1931, section 5.8 Free Shear Flows)
WROTE Q1915 -> ch10:cp-q1915
WROTE Q1916 -> ch10:cp-q1916
DUP Q1917 -> ch10:more-mixlayer (Goertler/eddy-viscosity derivation, spreading rate proportional to lambda_s)
WROTE Q1918 -> ch10:cp-q1918
WROTE Q1919 -> ch10:cp-q1919
WROTE Q1920 -> ch10:cp-q1920
WROTE Q1921 -> ch10:cp-q1921
DUP Q1922 -> ch10 tag 20250115#32 (plane wake exponents; round wake in tag 20250115#33)
DUP Q1923 -> ch10:cp-p101 (Gaussian far-wake profile, alpha=ln2; also tag 20250115#32 worked closure)
WROTE Q1924 -> ch10:cp-q1924
DUP Q1925 -> ch10 tag 20250115#33 (momentum-deficit conservation and drag; also ch26:more-r3-wake)
DUP Q1926 -> ch10:more3-wake (theta = C_D D/2, drag coefficient from wake; formula also in tag 20250115#32 example)
DUP Q1927 -> ch10 tag 20250115#33 (U_s b = const and decay exponents)
WROTE Q1928 -> ch10:cp-q1928
WROTE Q1929 -> ch10:cp-q1929
DUP Q1930 -> ch10:cp-p101 (similarity ODE and Gaussian; thin-layer reduction in tag 20250115#32)
DUP Q1931 -> ch10 tag 20250115#33 (plane vs round wake; also ch30 JQ30#4)

Corrections to source answers
- Q1915: the notebook's V_e1+V_e2 ~ DeltaU d(delta)/dx and "slow stream entrains more" were replaced by the exact edge mass/momentum balance: E1+E2 = 2kU_c delta', E1=(kU1-C_theta DeltaU)delta', E2=(kU2+C_theta DeltaU)delta' (fast side supplies more volume for k>2C_theta). Notebook's "r != 0" asymmetry was interpreted with r=U2/U1 (asymmetry grows as r->0, vanishes as r->1).
- Q1924: the notebook says viscous effects vanish "far downstream"; for the plane wake U_s b is constant so U_s b/nu = Re_theta/I is constant (fixed by drag), and in round wakes it decreases as x^(-1/3). Corrected.
- Q1919/Q1928: "very high Reynolds number breaks similarity" qualified: mean-flow similarity improves; only small-scale/higher-order statistics retain Re dependence.
- Q1918: source's "closer to the high-momentum stream" corrected to closer to the denser stream; phase speed of vortex sheet is the rho-weighted mean, roller convective speed is the sqrt(rho)-weighted mean.
Caveats
- Numbers verified in notes/onenote/cp_q095_verify.py (entrainment split, production exponents, density-ratio factors, constants 1.63*0.29=0.473 vs 1/I=0.470, Re_w=1880, nu_T/nu~120, x/theta=2.7e4).
- Typical experimental constants (1.63, 0.29, S~0.09, mixing transition ~1e4, drop of compressible spreading to ~20-30%, C_D values) are quoted as typical values from memory/the existing chapter, not looked up; Q1918 heat-release effect is qualitative only.
- Q1921 overlaps partly with ch10 tags 20250113#31/20250115#32 but asks for meaning, approach and assumptions (no derivation of exponents), so was written.
- No figures made. Labels checked unique in chapters and staged files.
