# r2g report (ch27, ch28), file notes/onenote/r2g.tex

Verification scripts: scripts/r2g_verify.py, scripts/r2g_verify2.py (numbers), scripts/r2g_patch.py (text fix-ups only). No figures made.

## ch27 (11 new, JQ27#1-11; labels ch27:jq-1..11)
1. Rayleigh broken-line shear layer (closed form sigma = 0.5 sqrt(exp(-4a)-(1-2a)^2); max 0.2012 at a=0.399, cutoff 0.639; tanh comparison 0.1897 at 0.445). VERIFIED (sympy determinant + Chebyshev collocation).
2. Kelvin/Orr mode in uniform shear, gain 1+b0^2/a^2. VERIFIED numerically (26.000 at t=5).
3. Benard-Marangoni vs buoyancy estimate (Ra=98, Ma=632, d*=2.5 mm). VERIFIED arithmetic; Ma_c~80 and Ra_c~1100 quoted from literature, flagged.
4. Galerkin for rigid-rigid Rayleigh-Benard (1749.98, 1708.55, 1707.76; kd=3.116). VERIFIED (sympy).
5. Cigarette-smoke plume transition height from Gr_z (0.32 m for Gr_c=1e8). Arithmetic only; Gr_c is an assumed typical value; not compared with measurement (stated).
6. Debugging a mismatch between eigenvalue code and DNS (checklist; Orszag benchmark omega_i=0.00374 quoted from literature).
7. Edge tracking / minimal seed / threshold amplitude scaling. Qualitative; exponent range -1 to -3/2 from memory, flagged as not reproduced.
8. Imperfect pitchfork, fold at h_c=2r^1.5/(3 sqrt3). VERIFIED (cubic roots).
9. Sphere vs cylinder wake transitions (20, 210, 270 vs 5, 47, 190, 260). Literature values from memory, flagged approximate, not computed.
10. Light-jet absolute instability (Monkewitz-Sohn S<~0.7; R=1.315 mixing layer). Literature values, flagged, not recomputed.
11. Reynolds-number estimates for six everyday flows. VERIFIED arithmetic.

## ch28 (7 new, JQ28#1-7; labels ch28:jq-1..7)
1. Compressible vortex sheet, growth rates vs M, threshold M=2 sqrt2 (Mc=sqrt2). VERIFIED numerically (root solve of the dispersion relation). Oblique-mode remark is literature, flagged.
2. Rocket nozzle exit speed, Isp, area ratio (M_e=3.21, A_e/A_t=9.1, 2838 m/s, 289 s). VERIFIED arithmetic.
3. Tsunami speed, Green's law (4.47 from 4000 to 10 m). VERIFIED arithmetic.
4. Foucault pendulum vs inertial oscillation. VERIFIED by ODE integration (plane rotation = 1.0000 Omega sin phi).
5. Sonic boom geometry (30 deg, 17.3 km, 28.9 s). VERIFIED arithmetic; refraction remark qualitative.
6. Raindrop terminal speed (Schiller-Naumann). VERIFIED numerically; the measured 6.5 m/s for 2 mm is from memory, flagged.
7. Rayleigh bubble collapse time (92.5 microseconds). VERIFIED by quadrature and Beta-function value.

## Stopped because
ch27 and ch28 are already densely covered (190 and ~90 titles plus iq1-8 and other staged batches); remaining candidate themes were duplicates (Lyapunov exponents, bathtub vortex, gravity currents, blast wave, Deborah number, scallop theorem, Stokes drag, Faraday/Mathieu tongues, KH wind threshold) or would have needed heavier computations (Holmboe/Taylor-Goldstein, Kuppers-Lortz). Fewer than 20 per chapter reflects that. Caveats: items 3, 7, 9, 10 (ch27) contain literature numbers not recomputed; marked in the text.
