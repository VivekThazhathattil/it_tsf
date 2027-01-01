WROTE Q551 -> ch41:cp-q551
WROTE Q552 -> ch41:cp-q552
WROTE Q553 -> ch41:cp-q553
WROTE Q554 -> ch41:cp-q554
WROTE Q555 -> ch41:cp-q555
WROTE Q556 -> ch41:cp-q556
WROTE Q557 -> ch41:cp-q557 (related to ch41:cp-q400 adaptive backward Euler, but general embedded/Newton scheme; kept)
WROTE Q558 -> ch41:cp-q558
WROTE Q559 -> ch22:cp-q559 (overview; related to ch22:cp-p474, cp-p463, cp-p466; kept as general introduction)
WROTE Q560 -> ch01:cp-q560
DUP Q561 -> ch20:note-20241206-4 (dS=dQ/T, S=k ln Omega, Gibbs, Shannon link)
DUP Q562 -> ch20:more-thermo (Boltzmann derivation S=(U-F)/T, S=k_B ln2 H); also ch23:boltz (max-entropy derivation)
Corrections: none substantive. Note the source's exponent in the step-size formula uses p+1; I stated it for the embedded order q (exponent 1/(q+1)). Added that BDF2 decays like |z|^(-1/2), not 1/z.
Numerics verified in notes/onenote/cp_q031_verify.py (RK4 interval -2.785, R(z) limits, Radau/Gauss/SDIRK/TR-BDF2, BDF2/BDF3 roots, Fisher Gaussian).
Caveat: Q557 refers to ch41:cp-q400 in words only; Q400 label is in cp_q023.tex (staged).
