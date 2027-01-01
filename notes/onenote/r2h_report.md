# Batch r2h report (round 2): ch29, ch30, ch31, ch32
Staged file: notes/onenote/r2h.tex (33 questions; labels `chNN:jq-k`, tags `JQNN#k`). Verification script: notes/onenote/r2h_verify.py (sections p1,h1,c1,f1,f2,d1,g1,s1,q1,t1,e1,b1,r1,w1,k1,j1,i1,s2,x1,y1,rw,rk,tg,hw,bs,sp,nd,fn,sh); TG outputs r2h_tg_32.npy / r2h_tg_64.npy. No figures were made. No chapter files edited, no builds, no git.
All new titles were checked against the chapter's existing question titles and the round-1 iq1..iq8 staged questions (ch29-32 had 8 each).

## ch29 (8)
1 JQ29#1 Pressure in turbulence: Poisson eq (=2Q), p'~rho u'^2, k^-7/3 spectrum. VERIFIED: 128^3 Gaussian solenoidal k^-5/3 field: p'/(rho u'^2)=0.78, pressure shell-spectrum slope -2.45 (k=4..14) vs -7/3 (velocity slope fits -1.75). Caveat: Gaussian field, short range; "0.8-1 in DNS" quoted from memory.
2 JQ29#2 Heisenberg eddy-viscosity closure, C_K=(8/(9 kappa))^(2/3). VERIFIED the two 3/4 integrals by quadrature and the kappa->C_K table (0.3,0.4,0.5 -> 2.06,1.70,1.47; C_K=1.5 needs kappa=0.48). k^-7 dissipation-range result recalled, not derived.
3 JQ29#3 Corrsin scale; L_C=kappa y in log layer; L_C/eta=(kappa y+)^(3/4)=16,91,512 (computed).
4 JQ29#4 Spectral flux Pi(k) from the Pope model, L/eta=1e4 (and 100): flux/cumulative dissipation at k eta=0.05..1, half-dissipation at k eta=0.34 (computed; model integral 0.997 eps).
5 JQ29#5 2D third-order laws (+3/2 eps r inverse cascade); general-d formula -12/(d(d+2)) checked arithmetically (-0.8, -1.5). Factor 3/(d+2) for d=2 and enstrophy-range 1/8 law quoted from literature.
6 JQ29#6 Quasi-normal approximation, why it fails, EDQNM. Conceptual only, nothing run (stated in answer).
7 JQ29#7 Friction-arrested inverse cascade scale (eps/mu^3)^(1/2): 0.032 m, 10 m, 100 m (computed from formula; last two rows illustrative orders of magnitude); condensate.
8 JQ29#8 Homogeneous shear turbulence: S k/eps=6, growth 0.13 S from b12=-0.15, P/eps=1.8 (arithmetic only; inputs are literature values).

## ch30 (8)
1 JQ30#1 Pipe transition: linear stability, puffs/slugs, Re~2040, meaning of 2300. Literature only; arithmetic for example.
2 JQ30#2 Vortex identification (Q, lambda2, swirling strength). VERIFIED numerically: simple shear Q=0; Lamb-Oseen Q>0 for r<1.08 r_c.
3 JQ30#3 TNTI, nibbling vs engulfment, fractal-area argument gives Re-independent entrainment. VERIFIED the scaling arithmetic (product=1.0 at Re=1e3,1e4,1e5). D=7/3, alpha~0.054 from literature.
4 JQ30#4 Self-similar free shear flows exponents (jets, wakes, mixing layer) from invariants; algebra only.
5 JQ30#5 Sudden expansion/backward-facing step: Borda-Carnot Cp=2b(1-b) (computed for b=2/3,1/2,1/3); reattachment 6-7 h, k-eps underprediction, flapping St: literature, flagged.
6 JQ30#6 Turbulent pipe entrance length: 4.4 Re^(1/6) vs BL estimate 1.46 Re^(1/4) (computed table: 20/15, 30/26, 44/46).
7 JQ30#7 Rossiter cavity tones: f_m=(U/L)(m-gamma)/(M+1/kappa); computed St=0.319,0.743,1.168 and 650/1516/2383 Hz at M=0.6, L=0.1 m. kappa=0.57,gamma=0.25 are recalled empirical constants.
8 JQ30#8 TS vs bypass transition; Abu-Ghannam-Shaw correlation Re_theta,t=163+exp(6.91-Tu) used from memory (flagged) and evaluated for Tu=0.1..5% (computed).

## ch31 (8)
1 JQ31#1 Wind-profile extrapolation to hub height, log vs 1/7 power law, power factor U^3 (computed, table over z0).
2 JQ31#2 Heskestad fire plume/flame height; recomputed the constants 25.0 and 1.03 from first principles; table of dT, w for 1 MW fire (computed). Correlations taken as published, not tested.
3 JQ31#3 Turbulent jet-flame length L_f/d = B sqrt(rho_j/rho_inf)/Z_st = 67 (CH4), 103 (C3H8), 47 (H2) with B=5 (computed). Caveat: order of magnitude only; accuracy vs measured lengths stated as ~factor 2, not checked against data.
4 JQ31#4 Internal waves: omega=N sin(alpha), group velocity perpendicular to phase velocity, critical slope; computed M2 ray angles 8.1, 2.7, 0.8 deg and example phase/group speeds.
5 JQ31#5 Simpson-Hunter mixing-front criterion h/U^3 = 2 eps_m C_D/B0 = 313 s^3/m^2 (computed with stated assumptions; observed values quoted "from memory", unchecked).
6 JQ31#6 Air-sea gas transfer, Sc^-1/2 vs Sc^-2/3, k660=0.31 U^2 (quoted), equilibration time 13.7 days for a 50 m layer (computed); CO2 buffering time-scale discussion is rough/recalled.
7 JQ31#7 Dense-gas slumping box model R^2=R0^2+2 Fr sqrt(g'V/pi) t (computed table; Fr=1 assumed).
8 JQ31#8 Lagrangian random walk with variable K: naive scheme vs drift-corrected. VERIFIED by simulation (40000 particles): naive piles up near the wall (3.04 vs 1.00 in lowest fifth; 17.5% vs 2.1% in lowest 2%).

## ch32 (9)
1 JQ32#1 Dynamic Smagorinsky/Germano identity. Not run (stated); typical C_s^2 values from literature.
2 JQ32#2 Time-integrator stability regions: computed limits (imag/real): Euler 0/2.0, RK2 0/2.0, RK3 1.73/2.51, RK4 2.83/2.79, AB2 0/1.0.
3 JQ32#3 3D Taylor-Green validation. VERIFIED by own pseudo-spectral RK4 code: K0=1/8, eps0=3 nu/4=4.69e-4 (exact); eps peak 0.0078 at t=9.0 (32^3), 0.0133 at t=9.4 (64^3); benchmark 0.0128-0.013 recalled from memory, not re-fetched; 64^3 is not fully converged.
4 JQ32#4 Hot-wire ambient-temperature drift (1.4-1.6% velocity error for 1 K at 200 K overheat with illustrative King constants) and yaw cooling (computed).
5 JQ32#5 Block bootstrap for correlated series. VERIFIED on AR(1) (n=5000, tau=20): naive se 0.0146, block b=200 0.0890, theory 0.0895, true 0.0855 (400 realisations).
6 JQ32#6 Random-split leakage for ML on time series. VERIFIED on synthetic data: random split R2=0.70, chronological block split -0.94, gapped 5-fold -0.99; flagged as artificial, partly extrapolation.
7 JQ32#7 Nudging data assimilation on Lorenz-63 (observe x only). VERIFIED: error 25 (mu=0) vs 1e-7 (mu=20,50); mu=5 intermittently desynchronised (reported honestly).
8 JQ32#8 Fourier neural operator and resolution invariance. VERIFIED that a spectral layer gives identical outputs on N=32..512 grids (diff <= 7e-16). Limits discussed qualitatively.
9 JQ32#9 Schlieren/shadowgraph: Gladstone-Dale numbers (deflection 9e-5 rad, 0.09 mm spot shift, 0.9% shadowgraph contrast; arithmetic only).

## Notes / caveats
- Stopped at 8-9 per chapter: remaining ideas overlapped existing questions (Onsager, bottleneck, p-th moment convergence, Betchov, Lilly, dissipation spectrum, first-cell height, Taylor-Green 2D, Kalman/assimilation, Dittus-Boelter, Chilton-Colburn, z0, ground-level plume, Lyapunov mixing were all already present in the chapters).
- Several items rest on literature constants quoted from memory and marked as such in the answers (Rossiter kappa/gamma, Abu-Ghannam-Shaw, Wanninkhof, puff statistics, backward-step reattachment, TG benchmark peak). Worth a check by the author before publication.
- Not compiled (no builds). LaTeX uses only macros already in preamble (\uu not used; \bm, \Re, \qref, booktabs). \qref{ch29:jq-3} is referenced inside JQ29#8 (same file, label exists once staged is merged).
