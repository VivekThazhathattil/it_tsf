# aq2d report (source: dqe_question_list.pdf, J. Liu, "Questions on fluid mechanics, numerics, and turbulence")
Scope note: the PDF is a fluid-mechanics/numerics/turbulence viva list (not ML/software), which is inside this book's own subject, so items were placed in the fluid chapters (13, 24, 25, 27, 28, 29, 32, 40, 41), not only 33/34/37. Text was extracted with pdftotext (WebFetch could not decode the PDF). Most items were already on the site (checked against all qa titles and bodies in chapters/ and notes/onenote/).
Files: aq2d.tex (16 qa), aq2d_verify.py, aq2d_verify2.py, aq2d_verify3.py (numbers).
## Written
- S4.7 Kolmogorov scale growth in jet/wake -> ch13:ai2d-1
- S1.2 absolute pressure incompressible vs compressible -> ch24:ai2d-1
- S1.3 incompressible vs stratified -> ch24:ai2d-2
- S1.13 energy / angular momentum equations -> ch24:ai2d-3
- S1.12 nonlinear terms, linear solutions -> ch24:ai2d-4
- S1.4, S1.5, S1.6 swirl/vorticity/pressure minimum/polar vorticity -> ch25:ai2d-1
- S3.1 linearised equations, BiGlobal, BCs -> ch27:ai2d-1 (1D Ginzburg-Landau-type model computed)
- S6.2 Coriolis frequency/inertial oscillation, Ro, Ek -> ch28:ai2d-1
- S4.6, S1.14 viscosity at high Re, Euler limit -> ch29:ai2d-1
- S4.12 dissipation anomaly, isosurface roughness -> ch29:ai2d-2 (box-counting dim 0.56 vs 0.67 theory for H=1/3: biased low, flagged)
- S4.1 production sign, mean vs turbulent energy -> ch29:ai2d-3
- S4.15 -5/3 in non-isotropic flows, Corrsin -> ch29:ai2d-4
- S5.4 viscous length, sensor size in wall units -> ch32:ai2d-1
- S2.12 backward heat equation -> ch40:ai2d-1
- S2.8 primitive/conserved variables, conservation form -> ch41:ai2d-1
- S2.2, S2.4, S2.5 vorticity-streamfunction wall BC (Thom), pressure, KMM v BCs -> ch41:ai2d-2
## DUP (existing)
- S1.1 potential flow/BCs (several ch25 potential-flow items, no-slip BC question in ch24); S1.7/S1.9 Blasius, cf (ch26 Blasius items); S1.8 Stokes vs high-Re drag (dimensional-analysis drag question); S1.10 golf ball/drag crisis (ch26 IQ30#1); S1.11 vortex stretching (ch25); S1.14 Reynolds similarity (ch24 dynamic similarity question, partly merged above)
- S2.1 pressure Poisson/staggered grid (ch15 IQ15#1, 20241207#1); S2.3 Reynolds stress/modified pressure (20250203#95-97); S2.6 modified wavenumber (20250321#240 etc.); S2.7 eigenvalues vs singular values (ML1#2, GT1#10); S2.9 Burgers (many in ch40/ch41); S2.10 FTCS stability (IQ24#5 and ch15 FTCS); S2.11 heat-equation decay (ch40 items); S2.13 SVD optimality (ch32 Eckart-Young)
- S4.2 isotropic decay (ch29 decay question); S4.3 K41 dimensional analysis; S4.4 two-point correlation and spectrum; S4.5 stress ratio (ch10 viscous share); S4.7 Kolmogorov scales and DNS cost S4.8 (20250221#155-157, DNS cost items); S4.9 backscatter (20250310#196); S4.10 Taylor microscale; S4.11 scales; S4.13 passive scalar; S4.14 stationarity (20250106#12); S4.16 spectrum/filter placement (ch13/14); S4.17 noise vs turbulence (IQ10#2)
- S5.1-5.3, 5.5-5.9 wall flows (IQ11#3, 20250122#57-74, law of wall items, Re_tau for log layer, VLSM); S5.10 Ozmidov (ch28/29 items); S5.11 eta+=(kappa y+)^{1/4} (ch13 body); S5.12-5.14 jet/wake scaling and momentum conservation (ch10, 20250115#34, 20250120#43); S5.15 building wake estimate (IQ10#1)
- S6.1 buoyancy frequency (ch28 parcel question); S6.3 Rossby radius (ch28); S6.4 Boussinesq (ch28)
## SKIP
- none (source is entirely technical; note S4.6/4.7 partly merged)
## Caveats
- Source contents were reduced to topics only; all answers original. Facts from memory flagged in the text (Re=47 wake onset, Onsager exponent, Jeong-Hussain, jet constants assumed). Section numbers refer to the source's numbering. Not run: nothing beyond numpy/scipy/sympy checks.
