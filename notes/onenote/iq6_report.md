# iq6 report (ch29-ch32), 32 new qa blocks, 8 per chapter; file notes/onenote/iq6.tex
No figures (none needed). Computations: scratch scripts in the session scratchpad (c.py, c2.py), not in the repo. Existing titles checked in chapters and notes/onenote/*.tex; near-duplicates dropped (near-wall y^3, King's law, manufactured solutions, PIV peak locking).

## ch29 (labels ch29:iq-1..8)
1 Coffee-cup estimate eps~u^3/L, eta, Re, heating. 2 Cascade turnover-time sum 2.70 tau0, dissipative anomaly, Onsager. 3 Sweeping vs eddy turnover time, Eulerian frequency spectrum. 4 Nastrom-Gage spectrum and Ozmidov scale. 5 Sphere drag as dissipative anomaly (F=0.22 N, P=2.2 W). 6 Gaussian random-phase -5/3 field counterexample. 7 S2 crossover (15 C2)^(3/4)=12.8 eta, upper end u'^3/eps. 8 Navier-Stokes regularity vs turbulence theory.
Verified by computation: 1,2,3,4 (numbers), 5, 6 (simulation: S2 slope 0.679, skewness ~0, flatness 2.9-3.1), 7.
Caveats: 4 mechanisms stated as debated, eps values assumed; 5 wake volume 0.2 D^3 chosen to match (stated in text); 2/8 Onsager/regularity statements are textbook-level, not computed.

## ch30 (ch30:iq-1..8)
1 Drag crisis, golf ball/baseball Re=2e5, baseball force. 2 Secondary flow of Prandtl's second kind in square ducts, why linear eddy viscosity fails. 3 Relaminarisation, K parameter in a nozzle. 4 Shape factor H: Blasius 2.591, 1/7 law 1.286, separation ~4.0. 5 Pipe pressure drop/pumping power, doubling flow (Colebrook solved). 6 Wind-tunnel Re/Mach similarity for a 1:5 car model. 7 River u_tau from slope, delta_nu, roughness. 8 Boundary-layer trip height from Re_k (Blasius profile integrated).
Verified: 1 (numbers), 3, 4 (ODE solutions), 5, 6, 7, 8.
Caveats: 2 vorticity-equation algebra (linear EVM gives only diffusion of Omega_x) done by hand, not by computer; K~3e-6, Re_k~600, H~2-2.5 for turbulent separation, drag-crisis Cd values are quoted guideline/order values; H at separation ~4.0 from numerical FS family (m=-0.0904 gave 3.97, textbook 4.03).

## ch31 (ch31:iq-1..8)
1 Coffee and milk: diffusion vs stirring time. 2 Lock-exchange gravity current speed. 3 Ekman spiral, depth, transport. 4 Bent-over buoyant plume rise z~F^(1/3)x^(2/3)/U (Briggs coefficient 1.6 empirical). 5 Pipe mixing length (Bessel eigenmodes, eps_t=0.1 u_tau R). 6 Stirred-tank scale-up (3 strategies). 7 Buoyant thermal scalings w~1/z. 8 Rayleigh-Taylor growth rate and mixing-zone width.
Verified: 1,2,3 (Ekman solution integrated numerically: transport 0.944 m^2/s, 45 deg), 4 (number), 5, 6 (ratios), 7 (scaling consistency by hand), 8 (numbers).
Caveats: eps_t coefficient (0.1-0.15), Briggs 1.6, RT alpha 0.02-0.03, front Froude numbers are literature values of order, flagged in text; 7 has no numerical constant.

## ch32 (ch32:iq-1..8)
1 Pitot tube: compressibility and turbulence errors. 2 Cell Peclet number, central vs upwind (solved numerically, Pe=100, N=10..200). 3 Train/test leakage with shuffled snapshots (synthetic AR(1) experiment: 1.74 random vs 2.65 block, 30 repeats). 4 Amdahl/Gustafson, memory of N=4096 field. 5 PIV/LDV seeding response time, Stokes number table. 6 LDV velocity bias (+9% mean, resampling check, 1/|u| correction recovers 1.001). 7 Periodic box size vs correlation images (exponential model). 8 Stationarity diagnostics and transient bias A tau/T.
Caveats: 3 uses synthetic data, only the size of the effect is meaningful; 7 uses an assumed exponential correlation (real longitudinal correlation decays faster; stated); St<0.1 and Pitot yaw statements are rules of thumb; no experiment/DNS data were used.
