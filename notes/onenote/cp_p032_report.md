# cp_p032 report (P702..P716)
WROTE P702 -> ch31:cp-p702
WROTE P703 -> ch31:cp-p703
WROTE P704 -> ch10:cp-p704
WROTE P705 -> ch28:cp-p705 (ch28:areamach states the A/A* formula without derivation; this item is the derivation, kept)
WROTE P706 -> ch28:cp-p706 (ch28:more3-shockent only quotes the weak-shock cubic law numerically; here it is derived)
WROTE P707 -> ch28:cp-p707
WROTE P708 -> ch28:cp-p708
WROTE P709 -> ch28:cp-p709
WROTE P710 -> ch28:cp-p710
WROTE P711 -> ch28:cp-p711
WROTE P712 -> ch28:cp-p712
DUP P713 -> ch28:areamach (choked maximum mass flow) and ch28:more6-iv-choke
WROTE P714 -> ch28:cp-p714
WROTE P715 -> ch28:cp-p715
WROTE P716 -> ch28:cp-p716
Corrections/caveats:
- P708: the stated loss "nearly 34.2 kPa" is not reproduced; correct computation gives 33.0 kPa (p01=282.5, p02=249.5 kPa), entropy rise 35.7 J/(kg K). Stated in the answer.
- P711: the "weak shock" method is interpreted as isentropic Prandtl-Meyer compression plus linearised shock angle (source text is empty); stated in the answer. 20 deg at M=2 is not weak (beta 46 vs 53.4 deg).
- P714: "f" interpreted as the Fanno friction parameter 4C_fL/D, "q" as heat per unit mass; stated in the answer.
- P709/P712: standard sea-level p=101.3 kPa (T=288 K) assumed.
- P702: rho=1.2, cp=1005, theta=300 K assumed; result -11 m. P703: K=u'^2 T=0.886 m^2/s.
- P704 relies on the entrainment scaling dDelta/dx ~ DeltaU/Uc plus momentum conservation (stated).
- Numbers verified in notes/onenote/cp_p032_verify.py (run with plain python, numpy/sympy/scipy).
