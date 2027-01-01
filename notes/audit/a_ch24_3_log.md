# a_ch24_3 audit log (ch24, qa blocks 93-138)
## Substantive errors found and fixed (first)
- 96 (c2-p9): multiplied by Q_in instead of Q_ni in the final step (Q_in Q_ki is not delta) -> Q_ni Q_ki = delta_nk. sympy check of R'=QR reproduced (0.452725,-0.298501,0.199203) with Q the standard rotation matrix.
- 109 (iq-3): claim that the viscosity-gradient force vanishes for u(y) with mu=mu(x) is false (force mu' u' along y); corrected to mu varying only spanwise (z).
- 117 (jq-3): thermal diffusion length at 1 kHz was ~um; correct is sqrt(alpha/(pi f)) ~ 0.1 mm.
- 121 (jq-7): "doubling r doubles the area" -> area x4, velocity x4, Q x16.
- 129 (cp-p5): pathlines are NOT Galilean invariant (parenthetical said same shapes); corrected.
- 135 (cp-p80): Omega_ij Omega_ij = (1/2)|omega|^2, not 1/4 (checked with simple shear).
- 95: "temperature after a shock lags in translational mode" wrong way round; internal modes lag.
- 103: vortex stretching "cubic when written for u" wrong (quadratic, product of gradients); reworded.
- 106: "Euler flow develops vortex sheets and shocks" -> compressible Euler shocks; slope numbers recomputed (5.05, 10.9, 22.6 for u0=sin x).
- 114: p_top at s=9,H=1 is 3.2 kPa not 3.3.
- 113: diffuser "7 deg half-angle" -> total included angle ~7 deg (flagged from memory).
## Per question
93 GLOSS+1 (equipartition), CLARIFIED (c' defined); 94 GLOSS+1 (zero-point), CLARIFIED; 95 FIXED, GLOSS+1 (bulk viscosity); 96 FIXED; 97 GLOSS+1 (Fourier sine series), numbers verified; 98 GLOSS+1 (Laplace's method), numbers verified; 99 OK; 100 OK; 101 OK (Burgers symmetries checked with sympy); 102 OK (projective symmetry verified); 103 FIXED; 104 OK; 105 OK; 106 FIXED; 107 GLOSS+1 (Lagrange multiplier); 108 OK; 109 FIXED/CLARIFIED; 110 OK; 111 OK (stability numbers verified); 112 OK; 113 FIXED; 114 FIXED; 115 OK; 116 OK; 117 FIXED; 118 CLARIFIED (ratio defined); 119 GLOSS+1 (Mohr circle); 120 OK; 121 FIXED; 122 OK; 123 OK (numbers verified); 124 OK; 125 CLARIFIED (exit head), GLOSS+1 (Colebrook), f=0.0195 verified; 126 OK; 127 OK; 128 OK; 129 FIXED; 130 OK; 131 OK; 132 OK; 133 OK; 134 OK; 135 FIXED; 136 OK; 137 OK; 138 OK.
No figures added. \glossa providecommand already present (line 16).
