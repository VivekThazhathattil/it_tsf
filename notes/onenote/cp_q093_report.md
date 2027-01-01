WROTE Q1894 -> ch10:cp-q1894
WROTE Q1889 -> ch14:cp-q1889
WROTE Q1890 -> ch14:cp-q1890
WROTE Q1893 -> ch15:cp-q1893
DUP Q1883 -> ch29:ps-t13 (universal small scales: what they allow for DNS/LES/modelling, and limits)
DUP Q1884 -> ch14:more6-iv-three (DNS vs LES vs RANS: resolved/modelled)
DUP Q1885 -> ch13:qa-dns-cost (DNS grid-point and cost scaling; also ch13:more6-iv-cost)
DUP Q1886 -> ch14 tags 20250317#213 and 20250317#217 (filtering and filtered NS; no labels on these)
DUP Q1887 -> ch14 tags 20250317#217, 20250317#218, 20250317#220 (SGS stress origin, properties, dissipation)
DUP Q1888 -> ch13:qa-dns-cost and ch13:more-kmax (Kolmogorov scale, resolution of dissipation range)
DUP Q1891 -> ch32:leslayers and ch15:more-counts (wall-resolved vs wall-modelled LES cost)
DUP Q1892 -> ch14:more6-iv-three (DNS vs LES comparison)
Corrections: none substantive. Source Q1890 had Smagorinsky |S| etc. fine; the garbled scale-similarity formula was reconstructed as the Bardina form. Source Q1894 claimed the near-field jet "width grows slowly"; kept qualitative, no empirical constants given. Source Q1891's N~Re_tau^1.8 not used (that is Chapman's Re_L law, not Re_tau).
Caveats: Q1889 percentages come from Pope's model spectrum (cL=6.78, p0=2, beta=5.2, c_eta=0.40, Re_L ~1e5; normalisation checked to 1.2%), see cp_q093_verify.py. WALE in solid-body rotation is nonzero (0.90) in the check.
