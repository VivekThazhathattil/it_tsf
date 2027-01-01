WROTE Q235 -> ch40:cp-q235
WROTE Q236 -> ch40:cp-q236
WROTE Q237 -> ch40:cp-q237
WROTE Q238 -> ch40:cp-q238
WROTE Q239 -> ch40:cp-q239
WROTE Q240 -> ch40:cp-q240
WROTE Q241 -> ch40:cp-q241
WROTE Q242 -> ch40:cp-q242
WROTE Q243 -> ch40:cp-q243
WROTE Q244 -> ch40:cp-q244
WROTE Q245 -> ch40:cp-q245
WROTE Q246 -> ch40:cp-q246
Corrections: Q238/Q240 Robin uniqueness needs a/b>=0 with a not identically zero (source allowed a=0, which is Neumann); Q241 source's Robin sign condition a_i/b_i>=0 at x=0 is wrong for the u_x convention, rewritten with outward-normal form alpha_i>=0 and energy E+(c^2/2)[alpha_1 u(0)^2+alpha_2 u(L)^2]; Q239 added Hadamard example u=sin(nx)sinh(ny)/n^2 and replaced the garbled Fourier-mode Laplace example; Q246 corner conditions g1'(0)=kappa f''(0) kept, wave f''(0)=f''(L)=0 kept.
Caveat: sympy not available, derivations checked by hand (no numerical results needed). No duplicates: ch40 only has P121; related existing items (ch24 classification, ch25 Dirichlet regularity, ch27 ill-posed vortex sheet) ask different tasks.
