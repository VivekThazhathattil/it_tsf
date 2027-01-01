# cp_p001 report (items P1..P17)
WROTE P1 -> ch24:cp-p1
DUP P2 -> ch25:psi (stream function: divergence-free by construction, omega=-nabla^2 psi)
WROTE P3 -> ch24:cp-p3
WROTE P4 -> ch24:cp-p4
WROTE P5 -> ch24:cp-p5
WROTE P6 -> ch24:cp-p6
WROTE P7 -> ch25:cp-p7
DUP P8 -> ch24:strain (S, Omega and vorticity in simple shear)
DUP P9 -> ch25:stretch (enstrophy equation from dotting the vorticity equation with omega)
DUP P10 -> ch24:bernoulli and ch25:more-crocco (Bernoulli along streamlines, vortex lines, irrotational; Stokes form is the Lamb form of ch24:more-index-notation)
DUP P11 -> ch24:more-index-notation (suffix-notation proofs of the vector identities)
WROTE P12 -> ch24:cp-p12
WROTE P13 -> ch25:cp-p13
WROTE P14 -> ch24:cp-p14
DUP P15 -> ch24:more-stretch (J, dJ/dt = J div u from the deformation gradient)
WROTE P16 -> ch24:cp-p16
DUP P17 -> ch24:more-stretch (D dx/Dt = (grad u) dx for a material line)
Notes: P1, P7, P13 verified numerically/symbolically (P1 vs finite differences 4e-11; P7 identities; P13 sympy). P3 and P4 refer to a frame-transformation equation not in the batch; I reconstructed it (Omega* = eps_ijk dU_l/dx_j Omega~_lk; "flows considered" = incompressible). P4: source printed Y_i Omega~_ij, which only matches e_dot_i = e_j Omega~_ij; I used the stated e_dot_i = e_j Omega~_ji and noted the convention in the answer (all final terms agree). Source answers were all empty. DUP calls for P8-P11, P15 are partial overlaps (existing broad questions cover the result); restore them if a standalone exercise is wanted.
