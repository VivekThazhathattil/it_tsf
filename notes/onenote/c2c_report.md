# c2c report (compre_2 pages 49-72; images read: 47 of 47)
Format: page | item | status. All pages are textbook-style definition sheets (probability); converted to question + verified answer. Numbers checked in scratchpad scripts (scipy/sympy/Monte Carlo).

49 | p49_01 PDF definition, properties, f dx interpretation | DUP existing ch20:rv (random variable, PDF, CDF, probability from a PDF)
50 | p50_01 mean, raw moments; p50_02 central moments, skewness, kurtosis | WRITTEN ch20:c2-p50 (raw and central moments, conversion, exponential example; p50_02 and p52_01 merged here)
51 | p51_01 variance definition, shortcut formula, continuous/discrete | WRITTEN ch20:c2-p51
51 | p51_02 variance properties, standard deviation | WRITTEN ch20:c2-p51 (same question)
52 | p52_01 n-th central moment, special cases n=1..4 | WRITTEN ch20:c2-p50 (merged with p50)
53 | p53_01 kurtosis, excess kurtosis, meso/lepto/platy | WRITTEN ch20:c2-p53 (figure ch20_c2_kurtosis)
54 | p54_01 standardisation Z=(X-mu)/sigma | WRITTEN ch20:c2-p54
55 | p55_01 uniform distribution | WRITTEN ch20:c2-p55
56 | p56_01 exponential distribution, memoryless | WRITTEN ch20:c2-p56
57 | p57_01 Gaussian pdf and properties | WRITTEN ch20:c2-p57
57 | p57_02, p57_03 Gaussian CDF via erf (derivation and result) | WRITTEN ch20:c2-p57-b
58 | p58_01 log-normal definition, PDF, CDF, mean, variance, median, mode | WRITTEN ch20:c2-p58-b (properties) and ch20:c2-p58 (PDF and CDF)
58 | p58_02 applications (droplets, dissipation, multiplicative growth, wealth) | WRITTEN ch20:c2-p58-b (figure ch20_c2_lognormal)
58 | p58_03 log-normal PDF derivation | WRITTEN ch20:c2-p58
58 | p58_04 log-normal CDF derivation | WRITTEN ch20:c2-p58
59 | p59_01 power-law pdf and normalisation, p59_02 CDF, CCDF, properties | WRITTEN ch20:c2-p59 (figure ch20_c2_powerlaw; related but distinct from existing ch20:note-20241111-4 Pareto types)
60 | p60_01 joint pdf, marginals, independence factorisation | WRITTEN ch20:c2-p60 as a specific worked example (partly covered by existing ch20:joint, so written as a distinct more specific question)
60 | p60_02 conditional pdf, E[g(X,Y)] | WRITTEN ch20:c2-p60 (same question)
61 | p61_01 covariance | WRITTEN ch20:c2-p61 (with p62, p63)
62 | p62_01 correlation coefficient definition | WRITTEN ch20:c2-p61
63 | p63_01 correlation properties and interpretation | WRITTEN ch20:c2-p61 (proof of |rho|<=1 added, partly covered by ch20:joint)
64 | p64_01 conditional pdfs of X given Y and Y given X | WRITTEN ch20:c2-p64
64 | p64_02 conditional key properties, independence criterion | WRITTEN ch20:c2-p64
65 | p65_01 conditional mean definition | WRITTEN ch20:c2-p65
65 | p65_02 interpretation, law of total expectation | WRITTEN ch20:c2-p65
66 | p66_01 independence implies conditional = marginal | WRITTEN ch20:c2-p64 (merged, proof both directions)
67 | p67_01 independence implies E[XY]=E[X]E[Y], rho=0, not conversely | DUP existing ch20:joint (uncorrelated is weaker than independent; the factorisation argument); also restated inside ch20:c2-p61
68 | p68_01 discrete random variables, pmf, CDF, expectation | WRITTEN ch20:c2-p68
68 | p68_02 variance, joint/marginal/conditional pmf, sums vs integrals | WRITTEN ch20:c2-p68
69 | p69_01 pmf properties, connection to expectation | WRITTEN ch20:c2-p68
69 | p69_02 pmf interpretation | WRITTEN ch20:c2-p68
70 | p70_01 histogram binning, estimator normalisation | WRITTEN ch22:c2-p70 (Scott and FD already in ch20:binning and ch22:more-bins; this question adds normalisation, Sturges derivation and comparison; figure ch22_c2_sturges)
70 | p70_02 bin width rules (Sturges, Scott, Freedman-Diaconis) | WRITTEN ch22:c2-p70
71 | p71_01 PDF-PMF core distinction | WRITTEN ch20:c2-p71 (existing ch20:rv only mentions pmf in passing)
71 | p71_02 integral vs sum, PDF as limit of PMF | WRITTEN ch20:c2-p71
71 | p71_03 unified interpretation, key takeaway | WRITTEN ch20:c2-p71 (added mixed distribution example)
72 | p72_01 temporal autocorrelation R(tau), integral time scale, spectrum, exponential and oscillatory forms | WRITTEN ch10:c2-p72 (figure ch10_c2_autocorr; correction: spectrum formula on the sheet omits the factor <u^2>, noted in the answer)

UNPLACED / UNREADABLE: none. All 47 images legible.
Pages 49-72: 24 pages; text files contain only the titles.
Figures (scripts/fig_c2c_*.py -> figures/): ch20_c2_kurtosis, ch20_c2_lognormal, ch20_c2_powerlaw, ch22_c2_sturges, ch10_c2_autocorr (all viewed at 70 dpi, no clipping).
Corrections to the sheets: Gaussian "95.4%" should read 95.45% (rounds to 95.5%); power-law density scale invariance is exact (f(cx)=c^-alpha f(x)); autocorrelation spectrum lacks the <u^2> factor.
