# Audit log a_ch14_1 (ch14, questions 1-43)
Recomputed (numpy/scipy/by hand): jet and DNS/LES point counts, Gaussian/top-hat transfer values, Lilly C_s=0.173 and nu_T coefficient 0.097, sanity numbers, modified wavenumbers, Van Driest/Piomelli factors, WALE-free numbers, triad wavenumbers, van Cittert numbers, Pope model spectrum (80 % energy at kcL=35, 0.23 % dissipation: confirmed). Burgers-experiment numbers (spectra, 77 %, 0.42/1.45 ratios) are the author's own computed values; not re-run.

## Substantive errors / inconsistencies fixed
- Q26 (#211): Boussinesq buoyancy sign was -g*beta*(T-T0) with x3 up; corrected to +.
- Q1: "kcL~35" derived from the pure power law; the power law gives 38, the 35 comes from the model spectrum; text now says both.
- Q3: 1960s-70s memory "10^3-10^5 words" too small (a 32^3 field needs ~10^5); changed to ~10^5-10^6, flagged from memory.
- Q36 (#229): scale similarity "vanishes in laminar flow" is not true (L_ij is non-zero in laminar shear); now "vanishes in a uniform flow".
- Q31 (#224): text implied dynamic C_s=0.32 matches the true dissipation; added that it overshoots to 145 % (consistent with the a-priori question).
- Q7: "-3 dB cutoff" was wrong (G=1/2 is -6 dB); reworded.
- Q43 (#238): claim I_hat->0 at k_max only holds if G_hat(k_max) is small (0.47 in the worked example); qualified.

## Per question
1 FIXED (80 % number), GLOSS+1 (inertial range). 2 OK. 3 FIXED (memory size), flagged from memory. 4 CLARIFIED (largest DNS, from memory). 5 OK. 6 OK. 7 FIXED (dB wording). 8 OK. 9 GLOSS+1 (dispersion relation). 10 OK. 11 OK. 12 FIXED (irrelevant cref removed). 13 CLARIFIED (k vs kappa symbol clash: k_tot, k_res). 14 FIXED (stray "+..." removed; exact identity). 15 CLARIFIED (which tau, filter factor g^4). 16 FIXED (conservative-form remark made precise). 17 OK. 18 OK. 19 GLOSS+1 (Galerkin truncation). 20 CLARIFIED (30-50 % flagged from memory). 21 OK. 22 OK. 23 CLARIFIED (Galilean invariance bullet explained). 24 CLARIFIED (correlation values flagged from memory). 25 OK. 26 FIXED (sign). 27 GLOSS+1 (mixing length). 28 OK. 29 CLARIFIED (streak lengths renamed l_x, l_z to avoid clash with filter width Delta; Chapman scaling and WMLES cost statement softened, from memory). 30 OK (Piomelli damping form quoted from memory by the author; unchanged). 31 FIXED (overshoot), GLOSS+1 (Germano identity). 32 OK. 33 OK (a-priori correlations 0.8-0.9 quoted from memory by author, unchanged). 34 OK. 35 OK. 36 FIXED. 37 OK. 38 OK. 39 OK. 40 GLOSS+1 (Neumann series). 41 OK. 42 OK. 43 FIXED (qualified).
Added \providecommand{\glossa}[2]{#1} after the first keybox (chapter has no \gloss line). No figures added (chapter already well illustrated). Dollar signs checked balanced; qa count 129 begin/129 end unchanged.
