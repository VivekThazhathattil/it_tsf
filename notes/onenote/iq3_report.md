# iq3 report (ch10-ch15), 23 new questions in notes/onenote/iq3.tex

Existing coverage of these chapters is very dense (about 100 questions each, plus staged files), so many obvious candidates were found as duplicates and dropped (pressure across the boundary layer, DNS cost scaling, wall-offset errors in log fits, jet kinetic-energy flux, entrainment velocity, stagnation-point anomaly, Cmu calibration, Rotta, decay exponent of k-epsilon, Germano, WALE, resolved-energy fraction, skew-symmetric form, convective outflow). Fewer than the target 8-12 per chapter were written for that reason.

## ch10 (5)
- iq-1 Re of ten everyday flows (numbers computed) - interview
- iq-2 Is turbulence just random noise (Gaussian random-phase signal: derivative flatness 3.01, white noise 2.99, computed) - interview
- iq-3 Turbulence without mean shear: sources of k (Rayleigh number 1.04e8 computed)
- iq-4 Local Reynolds number along the five canonical free shear flows (exponent table; round wake 100^(-1/3)=0.22; jet Re_loc = 0.56 Re_d from assumed 6 and 0.094)
- iq-5 Mean flow of a shedding wake vs instantaneous flow, triple decomposition
## ch11 (4)
- iq-1 Riblet size for an aircraft (Cf=0.455/log10(Re)^2.58, u_tau=8.4 m/s, s=70 um at s+=15; drag-saving chain is an explicit assumption chain) 
- iq-2 Pipe diameter doubled: pressure drop scaling (Prandtl law solved numerically: 183 -> 6.8 Pa/m, ratio 0.0370 vs 2^-4.75=0.0372) - interview
- iq-3 Compare Couette, channel, pipe, boundary layer (qualitative, no new numbers)
- iq-4 Pipe pressure drop to mean dissipation to Kolmogorov length (eps=1.44, eta=29 um, computed)
## ch12 (3)
- iq-1 False diffusion of first-order upwind vs eddy viscosity (de Vahl Davis-Mallinson angle formula evaluated; formula quoted from memory)
- iq-2 Steady RANS of a bluff body does not converge - interview (qualitative; timing numbers arithmetic)
- iq-3 Negative k/epsilon (0-D explicit Euler vs linearised implicit demo, computed) - interview
## ch13 (4)
- iq-1 Pressure spectrum -7/3 (units checked by hand, computed Gaussian-field Poisson check on 192^3: slope -2.29 at 12-40, only consistent, not proof)
- iq-2 eps = nu <omega^2> (identity verified on a 96^3 synthetic solenoidal field: ratio 1.00000)
- iq-3 Taylor microscale from zero crossings (Rice formula verified numerically: 0.02324 vs 0.02311; noise sensitivity computed)
- iq-4 Reynolds number for a decade of inertial range (uses Pope's L/6 and 60 eta from memory; Re_lambda ~ 610)  - interview
## ch14 (3)
- iq-1 nu_T/nu = Cs^2 (Delta/eta)^2 and table with Pope model spectrum (computed; model constants from memory, eps check 0.994/0.997) - interview
- iq-2 SGS share of the log-layer stress (Cs Delta / kappa y)^2 (computed)
- iq-3 LES with nu=0 and implicit LES - interview (uses the table of iq-1; scaling extension to 10^3 eta is an extrapolation)
## ch15 (4)
- iq-1 Pressure Poisson cost: Jacobi/GS/CG/multigrid (Jacobi and CG iteration counts measured for N=32,64 (128 for CG); multigrid statement not run) - interview
- iq-2 Amdahl's law and halo-exchange ratio 6/n (arithmetic) 
- iq-3 LES blow-up checklist (CFL and diffusion-limit numbers by arithmetic) - interview
- iq-4 Immersed-boundary method (qualitative only, nothing run)

## Caveats
- Quoted from memory, flagged in the text: riblet optimum s+~15 and 8-10 percent reduction, Lyapunov exponent order 0.1/tau_eta, typical derivative flatness 5-10, Pope's spectrum constants and L/6, 60 eta, Lilly Cs=0.17, de Vahl Davis-Mallinson formula, jet constants 6 and 0.094.
- No figures made. Scratch scripts are in the session scratchpad (iq3/*.py), not in the repo.
- Labels ch10..ch15:iq-k are unique within iq3.tex; no check against other batches' iq files was possible (none existed).
