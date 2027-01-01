WROTE Q650 -> ch33:cp-q650
WROTE Q651 -> ch20:cp-q651
WROTE Q652 -> ch20:cp-q652
WROTE Q653 -> ch20:cp-q653
WROTE Q654 -> ch20:cp-q654
WROTE Q655 -> ch20:cp-q655
WROTE Q656 -> ch22:cp-q656
WROTE Q657 -> ch22:cp-q657
WROTE Q658 -> ch22:cp-q658
DUP Q659 -> ch03:more-dpi-conditioning (conditioning can increase MI, XOR counterexample)
WROTE Q660 -> ch06:cp-q660
DUP Q661 -> ch20:interaction
WROTE Q662 -> ch20:cp-q662
WROTE Q663 -> ch22:cp-q663
WROTE Q664 -> ch22:cp-q664
DUP Q665 -> ch01:t27
DUP Q666 -> ch01:t27 (n-variable chain rule included)
DUP Q667 -> ch04 item 20250222#121 (chain rule for mutual information; also ch03:more-dpi-conditioning)
DUP Q668 -> ch04 item 20250222#121 (iterated chain rule)
DUP Q669 -> ch20:cp-q651 and ch04 item 20250222#121
DUP Q670 -> ch03:more-dpi-conditioning
DUP Q671 -> ch03:more-dpi-conditioning
DUP Q672 -> ch02:20250128#78 (chain rule of relative entropy)
WROTE Q673 -> ch02:cp-q673
WROTE Q674 -> ch33:cp-q674

WROTE 15 / DUP 10 / SKIP 0. Chapters: ch20 x6 (Q651,652,653,654,655,662), ch22 x5, ch06 x1, ch02 x1, ch33 x2.
Corrections to source: Q651 third form is -I (sign), source noted it; Q659/Q670/Q671 source correctly says the claim is false (XOR), covered by ch03 so DUP.
Q662: source's contraction coefficient defined circularly; rewrote with eta_KL(K). Q650 source 'KL-regularised' remark expanded with E_s D = I(S;A)+D(marginal||rho).
Caveat: ch04 item 20250222#121 has no \label. Numerics in cp_q036_verify.py (needs numpy).
