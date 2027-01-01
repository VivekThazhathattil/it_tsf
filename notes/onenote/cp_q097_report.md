# cp_q097 report (Q1953-Q1972)
DUP Q1953 -> ch11:20250122#71 (also ch11:more6-iv-law)
DUP Q1954 -> ch11:20250122#71 (definitions of u_tau, y+, viscous length; also ch11:20250127#80 for the profile; P148 for u_tau/U)
DUP Q1955 -> ch11:20250124#78 (linear sublayer, stress balance, y+<5; corrnote in ch11:20250122#71)
DUP Q1956 -> ch11:20250122#66 (Reynolds stress ~ y^3, viscous stress dominates as y+->0)
WROTE Q1957 -> ch11:cp-q1957
WROTE Q1958 -> ch11:cp-q1958
WROTE Q1959 -> ch11:cp-q1959
DUP Q1960 -> ch11:20250124#78 (also ch30:models, ch11:20250127#80)
DUP Q1961 -> ch30:models (Spalding limits y+=U+ + O(U+^4) and log law stated there; ch11:more5-onepoint uses it)
DUP Q1962 -> ch11:more-diag (also ch30:more4-kfit)
DUP Q1963 -> ch11:more-rough
DUP Q1964 -> ch30:comparison
DUP Q1965 -> ch11:cp-q1966 (same three-layer question; Q1966 includes ranges and scales)
WROTE Q1966 -> ch11:cp-q1966
DUP Q1967 -> ch11:more-matching
DUP Q1968 -> ch11:more-matching
DUP Q1969 -> ch11:more-matching
DUP Q1970 -> ch30:outersim
DUP Q1971 -> ch11:more3-power (incomplete similarity/power law vs log law; scale invariance in ch11:20250122#76)
DUP Q1972 -> ch11:more-matching

Corrections/caveats:
- Q1971 source says "complete similarity would imply a pure power law"; in Barenblatt's classification the log law is the complete-similarity case and the power law with Reynolds-dependent exponent is the incomplete one. Not written (DUP), noted here only.
- Q1959 source writes the van Driest transform with a wall-density factor; the written form U_vD = int sqrt(rho/rho_w) dU is the standard one.
- Q1966: source quotes inner layer to y+<100 and log layer to 0.1 Re_tau; I used 0.15 Re_tau (as the existing chapter) and said limits are conventional. Stress shares and production peak (0.24 at y+~10) come from a van Driest mixing-length model with channel stress at Re_tau=1000, flagged as an estimate; verified in cp_q097_verify.py.
- Q1957: the source's "dU/dy ~ 1/y" numbers verified numerically; B=5.28 (A+=26) and B=-1.23 (undamped) are computed, not quoted.
- The roughness constant 8.5 (Nikuradse) is the textbook value, named as such.
- 5 of 20 items were not duplicates by my reading (4 written): 4 WROTE, 16 DUP, 0 SKIP. Q1965 DUP points to my own staged label.
