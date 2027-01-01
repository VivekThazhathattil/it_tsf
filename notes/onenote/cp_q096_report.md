# cp_q096 report
WROTE Q1932 -> ch10:cp-q1932
DUP Q1933 -> ch31:more3-jpf (jet vs plume vs fountain, what is conserved in each; also ch31:forced for the buoyant jet)
DUP Q1934 -> ch31:mtt (integral equations of the plume; also ch10:more6-plume)
DUP Q1935 -> ch31:mtt
DUP Q1936 -> ch31:plume (also ch10:more6-plume)
WROTE Q1937 -> ch31:cp-q1937
WROTE Q1938 -> ch10:cp-q1938
DUP Q1939 -> ch31:forced (jet-to-plume transition, l_M)
WROTE Q1940 -> ch31:cp-q1940 (also covers rotation, so Q1951 is a DUP of it)
DUP Q1941 -> ch30:jq-3 (TNTI, nibbling/engulfment; also ch10:20250120#47)
WROTE Q1942 -> ch31:cp-q1942
DUP Q1943 -> ch31:mtt
WROTE Q1944 -> ch31:cp-q1944
DUP Q1945 -> ch10:20250120#47 (no label; entrainment vs molecular diffusion; also ch30:jq-3)
DUP Q1946 -> ch31:mtt (and ch31:plume for growth Q~z^{5/3})
WROTE Q1947 -> ch31:cp-q1947
WROTE Q1948 -> ch31:cp-q1948
DUP Q1949 -> ch30:jq-3
WROTE Q1950 -> ch32:cp-q1950
DUP Q1951 -> ch31:cp-q1940 (same environmental effects; length scales given there)
WROTE Q1952 -> ch31:cp-q1952
Counts: WROTE 10 (ch10: 2, ch31: 7, ch32: 1), DUP 11, SKIP 0.
Corrections/caveats:
- Q1937: source says Fr>>1 means pure jet; true only for z<<L_M (any B0!=0 is plume-like far enough). Added L_M = (pi/4)^(1/4) Fr D = 0.94 Fr D (derived).
- Q1938: source says Gaussian arises because diffusion Green's function is Gaussian; true only for the plane far wake (constant nu_T). Round jet with constant nu_T gives (1+k r^2/z^2)^-2 (sympy check, nu_T=A/(8k)). Rewritten accordingly.
- Q1944: source "derivation" was circular scaling; replaced by power-law self-similarity argument (alpha = (2-m) c_Q beta/(2 pi)).
- Q1948: source attributes larger alpha for plumes to turbulence intensity; I note the plume cone is narrower (0.12z vs 0.16z) and the explanation is not settled.
- Q1932/Q1952: DNS/LES claims kept at qualitative level; stated as literature-reported, not re-derived. Source claims of log corrections and P!=eps not reproduced as facts.
- Rise-height coefficients (jet 2.40 M0^1/4 N^-1/2, plume 4.33 F0^1/4 N^-3/4, alpha=0.1) computed by my MTT integration; ch31:strat quotes 4.32 for the plume (tiny start-up difference). Plume rotation length (F/f^3)^(1/4) is dimensional only.
- Verification script: notes/onenote/cp_q096_verify.py. No figures.
