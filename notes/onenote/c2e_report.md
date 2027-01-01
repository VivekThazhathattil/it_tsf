# c2e report (compre_2 pages 97-120; images read: 72 of 72)
Almost all content is textbook K41/turbulence-scales material already answered in chapters/ch10, ch13, ch24, ch25, ch29, ch32. Three more specific questions were written. Numbers checked in scripts/fig_c2e_ttime.py (Fourier-mode simulation) and scripts/fig_c2e_topology.py (matrices and 48^3 spectral field).
Errors in the pasted solutions: p110_03/04 give eps=30 nu u'^2/lambda^2 and then call 15 nu u'^2/lambda^2 "the consistent pair" (the factor depends on longitudinal vs transverse Taylor scale, 30 with lambda_f, 15 with lambda_g; correct in ch13:qa-eps-lg); p109_04 uses f(r)=int E11 sin(kr)/(kr) dk (that kernel is for the 3-D spectrum, the 1-D spectrum needs cos(kr)); p120 says "zero real part = shear" (shear has all eigenvalues zero, a zero real part with nonzero imaginary part is a centre; corrected in ch25:c2-p120); p114/115 mention C_eps 0.5-1.0 (book uses about 0.4-0.5, quoted from memory).

page | item | status
97 | p97_01 leakless pipe analogy | DUP ch13:note-20241101-4
98 | p98_01 local isotropy of small scales | DUP ch13:note-20250221-153 (see its isotropy paragraph, ch13 l.201-213)
99 | p99_01 universality, depends only on nu and eps | DUP ch13:note-20250221-153
99 | p99_02 why (cascade erases large-scale memory) | DUP ch13:note-20250221-153
100 | p100_01 eta=(nu^3/eps)^(1/4) by dimensional analysis | DUP ch13:note-20250221-155
100 | p100_02 u_eta=(nu eps)^(1/4) | DUP ch13:note-20250221-155
100 | p100_03 tau_eta=(nu/eps)^(1/2) | DUP ch13:note-20250221-155
100 | p100_04 Re_eta=1 consistency check | DUP ch13:note-20250221-155 / ch13 l.244 (Re_eta=1)
101 | p101_01 L/eta~Re^(3/4), L/lambda~Re^(1/2) | DUP ch13:note-20250221-157, ch13:note-20250303-175
101 | p101_02 lambda/eta~Re^(1/4), summary of ratios | DUP ch13:note-20250303-175
102 | p102_01 second hypothesis, -5/3 in inertial range | DUP ch13:note-20250226-160
103 | p103_01 E(k)=C eps^(2/3) k^(-5/3) by dimensional analysis, S_n~r^(n/3) | DUP ch13:note-20250226-162 (also ch29:note-20241016-14 for K41 summary)
104 | p104_01 spectral energy equation, D(k)=2 nu k^2 E(k), eps=2 nu int k^2 E | DUP ch13:comp-p2-34 (202602171123)
104 | p104_02 D(k) ~ eps^(2/3) k^(1/3), peak then fall-off | DUP ch13:comp-p2-34
104 | p104_03 figure DNS vs Comte-Bellot and Corrsin, E eta/nu^2 and D/(eps eta) vs k eta | DUP ch13:comp-p2-34 (peak of D at k eta about 0.2) and ch13:note-20250305-185 (Kolmogorov-scaled spectrum)
105 | p105_01 D(k) definition and full form with Pao exponential | DUP ch13 l.883-887 (Pao closure) and ch13:comp-p2-34
106 | p106_01 effect of Reynolds number on scales and spectrum (eta~Re^(-3/4), range L/eta, inertial range widens) | DUP ch13:note-20250221-157 and ch13:note-20250305-185
107 | p107_01 integral time scale T_L, R(tau), rho, T_L~L/u' | WRITTEN ch13:c2-p107 (more specific than the T=int R definition already staged in c2c ch10:c2-p72: turnover time L/u'~k/eps, ratio to tau_eta, swept fixed probe L/(U+u'); figure ch13_c2_ttime)
107 | p107_02 T_L as eddy-turnover time, lifetime and memory of large eddies | WRITTEN ch13:c2-p107
108 | p108_01 R(tau), PSD, Wiener-Khinchin statement | DUP ch32:note-20241018-9
108 | p108_02 finite-time Fourier transform derivation of WK | DUP ch32:note-20241018-9 (same periodogram derivation, with AR(1) check)
108 | p108_03 interpretation, R_uu(r)<->E(k) in turbulence | DUP ch13:comp-p2-38 and ch13:note-20250226-164/-165
108 | p108_04 R(r)=int E cos(kr) dk, L=(1/U^2) int R dr, delta function | DUP ch13:note-20250226-165
108 | p108_05 convergence factor, L=(pi/2U^2) int E/k dk | DUP ch13:comp-p2-38 and ch29:note-20241120-2
109 | p109_01 Taylor microscale definition, lambda=sqrt(15 nu/eps) u' | DUP ch13:note-20250303-173, -176, ch29 l.513
109 | p109_02 f(r)=1-r^2/lambda^2, d2f/dr2=-2/lambda^2 | DUP ch13:note-20250303-173/-174
109 | p109_03 sin(kr)/kr route to lambda from E11 (kernel error) | DUP ch13:note-20250305-180; error noted above
109 | p109_04 eps=15 nu u'^2/lambda^2 from isotropic E | DUP ch13:note-20250305-181
109 | p109_05 lambda=sqrt(15 nu/eps) u' final | DUP ch13:note-20250305-181
110 | p110_01 eps=2 nu s_ij s_ij -> 15 nu (du1/dx1)^2 | DUP ch13:note-20250305-181 and ch13 l.1267 (three forms of eps)
110 | p110_02 (du/dx)^2 = -u^2 f''(0) = 2u^2/lambda^2 | DUP ch13:note-20250305-181
110 | p110_03 eps=30 nu u'^2/lambda^2 | DUP ch13:note-20250305-181 (30 with lambda_f, 15 with lambda_g)
110 | p110_04 alternative form discussion (inconsistent factors) | DUP ch13:note-20250305-181 (corrected there)
111 | p111_01 lambda/eta definition ratio | DUP ch13:note-20250303-175
111 | p111_02 simplification | DUP ch13:note-20250303-175
111 | p111_03 Re_lambda substitution | DUP ch13:note-20250303-175
111 | p111_04 lambda/eta=15^(1/4) Re_lambda^(1/2) | DUP ch13:note-20250303-175 (ch13 l.456)
112 | p112_01 Taylor Reynolds number definition and range | DUP ch10 l.566 (Taylor microscale and Re_lambda question)
112 | p112_02 Re_lambda=sqrt15 u'^2/sqrt(nu eps), Re_lambda~Re_L^(1/2) | DUP ch13:note-20250305-182 (Re_L=(3/20)Re_lambda^2)
112 | p112_03 lambda/eta relation | DUP ch13:note-20250303-175
113 | p113_01 dissipation anomaly definition, lim eps = eps_inf > 0, C_eps | DUP ch13:more3-anomaly
113 | p113_02 physical significance and consequences (cascade independent of nu) | DUP ch13:more3-anomaly
113 | p113_03 contrast with laminar flow, lambda~nu^(1/2) | DUP ch13:more3-anomaly (gradients blow up as nu^(-1/2))
114 | p114_01 law of finite dissipation statement, eps~u'^3/L | DUP ch13:more3-anomaly
114 | p114_02 reason: cascade rate set by large scales, eta->0 | DUP ch13:more3-anomaly, ch29 Burgers question l.556
115 | p115_01 velocity gradient tensor, S+Omega definitions | DUP ch24:strain (ch24 l.92) and ch25:more-qcriterion
115 | p115_02 meaning of strain and rotation parts | DUP ch24:strain
115 | p115_03 gradient in Fourier space i k (x) u-hat | WRITTEN ch13:c2-p115 (with solenoidal consequences, single mode Q=R=0, numerics)
116 | p116_01 what the gradient tensor tells (strain, rotation, divergence, principal axes) | DUP ch24:strain, ch24:strain2
116 | p116_02 deformation of a fluid element, Dds^2/Dt, omega, volume change | DUP ch24:strain, ch24:strain2
117 | p117_01 does rotation tensor cause shearing deformation? No | DUP ch24:strain
117 | p117_02 simple shear S and Omega matrices | DUP ch24:strain (simple shear paragraph)
117 | p117_03 solid-body rotation S=0 | DUP ch24:strain (figure ch24_deform) and ch12 l.170
118 | p118_01 normal straining and pure "shearing" examples | DUP ch24:strain, ch24:strain2
119 | p119_01 Q-criterion | DUP ch25:more-qcriterion
120 | p120_01 does gradient tensor determine local flow topology (eigenvalues, P Q R) | WRITTEN ch25:c2-p120 (classification by discriminant D and R, examples verified, relation to Q>0, correction of "zero real part = shear"; figure ch25_c2_topology)

## Written questions
- ch13:c2-p107 (C2-Tp047-4), figure ch13_c2_ttime (script scripts/fig_c2e_ttime.py)
- ch13:c2-p115 (C2-Tp049-2), no figure (numerics in the text)
- ch25:c2-p120 (C2-Tp050-2), figure ch25_c2_topology (script scripts/fig_c2e_topology.py)

UNPLACED: none. UNREADABLE: none.
