# cp_q089 report (batch q089, Q1805-Q1816)
DUP Q1805 -> ch10:fig:ergodic (ergodic hypothesis and averaging time); also ch13:more-avg, ch32:converge (error of time mean, N_eff=T/2T_I)
WROTE Q1806 -> ch10:cp-q1806
DUP Q1807 -> ch32:note-20241020-3 (wide-sense stationarity and checks); also ch33:ml-15-2, ch13:comp-p3-12 (stationarity diagnostics)
WROTE Q1808 -> ch10:cp-q1808
WROTE Q1809 -> ch10:cp-q1809
DUP Q1810 -> ch13:comp-p3-11 (stationary but inhomogeneous, channel flow); also ch10 averaging along homogeneous directions (ch10:fig:wallstress block / C2-Tp038)
DUP Q1811 -> ch13:comp-p3-14 (decaying turbulence: ensemble/space averages); also ch30:conditional (conditional averaging), ch32:more5-phase (phase averaging), ch13:comp-p3-7 (non-ergodic example)
DUP Q1812 -> ch13:fig-inertial (Kolmogorov scales by dimensional analysis, Re_eta=1); also ch13:qa-eps-scaling
DUP Q1813 -> ch13:fig-inertial (same derivation of eta)
DUP Q1814 -> ch13:fig-inertial (derivation of u_eta, tau_eta, consistency eta=u_eta tau_eta)
DUP Q1815 -> ch13:note-20241109-5 (why damping at Re_eta=1 means dissipation); also ch13:note-20241101-5
DUP Q1816 -> ch13:note-20241101-5 (Re_eta = 1)
Notes: labels of ch10/ch13 qa blocks were found by reading the first label after the \begin{qa} line (several have no label directly on that line, e.g. ch10 line 130 -> ch10:fig:ergodic is a figure label inside the block; the qa block itself starts at ch10_turbulence_basics_free_shear.tex:130). Verification script: notes/onenote/cp_q089_verify.py (power-law correlation variance ratios, AR(1)/OU coverage 0.9495 vs naive 0.335, drift/shedding bias numbers, decaying-window mean 0.647).
Source corrections: the source's Var(mean)=2R(0)tau_c/T uses tau_c as one-sided integral time (the "2" then is correct); the claim that R~tau^-alpha with alpha<=1 gives Var not tending to 0 is only exact for alpha->0 (Var ~ T^-alpha for 0<alpha<1); fixed in Q1806/Q1809. Source's "Neff ~ T/tau_c" replaced by T/(2 T_I).
