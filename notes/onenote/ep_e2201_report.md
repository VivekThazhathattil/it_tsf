# ep_e2201 report (E2-201 problem sets 1-10; staged in notes/onenote/ep_e2201.tex)
Counts: WROTE 40, DUP 18, SKIP 0. Per chapter: ch01 4, ch02 1, ch03 9, ch04 6, ch05 1, ch06 4, ch07 8, ch20 7.
Numerical checks: notes/onenote/ep_e2201_verify.py (all results below verified there).

WROTE PS1.1 -> ch20:ei-ps1-1 (notes/onenote/ep_e2202.tex did not exist yet, only its verify script; possible overlap with its limsup/liminf items)
DUP PS2.1 -> ch01:q-qweights
DUP PS2.2 -> ch20:cp-q695 (also ch02:iq-4)
WROTE PS2.3 -> ch01:ei-ps2-3
DUP PS2.4 -> ch01 tag 20250109#33 (prefix-free codes are uniquely decodable, class hierarchy)
WROTE PS2.5 -> ch01:ei-ps2-5 (literal statement is TRUE: H(X|Y=y) can exceed H(X); explicit example)
DUP PS2.7 -> ch01:pp-1
DUP PS3.1 -> ch02 tag 20250121#53 (Cesaro mean, convergence implies Cesaro convergence, not conversely)
DUP PS3.2 -> ch02:cp-q869 (Fekete's lemma with proof)
WROTE PS3.10 -> ch01:ei-ps3-10
WROTE PS4.1 -> ch01:ei-ps4-1 (answer max entropy = h(0.4) = 0.971 bit)
WROTE PS4.2 -> ch20:ei-ps4-2
WROTE PS4.3 -> ch20:ei-ps4-3
WROTE PS4.4 -> ch02:ei-ps4-4
DUP PS4.5 -> ch02:cp-q1002 (number of types = C(n+m-1,m-1))
DUP PS4.6 -> ch02:cp-q1003 (Stirling for type class size)
WROTE PS4.10 -> ch20:ei-ps4-10
WROTE PS5.1 -> ch03:ei-ps5-1
WROTE PS5.2 -> ch03:ei-ps5-2
WROTE PS5.3 -> ch03:ei-ps5-3
WROTE PS5.4 -> ch03:ei-ps5-4
WROTE PS5.5 -> ch03:ei-ps5-5
WROTE PS5.6 -> ch03:ei-ps5-6
WROTE PS5.7 -> ch03:ei-ps5-7 (P* = exponential tilt, t=0.6296, H=1.9728 bit, D to uniform 0.612 bit vs 1.863 bit for 80 sixes/20 ones)
DUP PS5.8 -> ch03:comp-p1-73 (Cramer's LDP, includes the Chernoff upper bound; closest match, not word-for-word)
DUP PS5.9 -> ch22:cp-q736 (factorisation theorem proof)
WROTE PS5.10 -> ch03:ei-ps5-10 (loss is exactly zero: Y sufficient)
DUP PS6.1 -> ch20:lec-p8-1 (chain rule for D, joint vs sum of marginal divergences, numerical example)
WROTE PS6.2 -> ch20:ei-ps6-2 (part (b) chain rule overlaps ch20:cp-q680; kept in one question together with (a), which is new)
DUP PS6.3 -> ch20:lec-p8-3 (I(X,Y;Z) >= I(X;Y) is false; counterexample; the true inequality is in ch20:cp-p251)
WROTE PS6.10 -> ch03:ei-ps6-10
WROTE PS7.1 -> ch04:ei-ps7-1 (strong/empirical-frequency typicality; existing ch04:cp-q810 uses weak typicality)
DUP PS7.2 -> ch05:q190
DUP PS7.3 -> ch05:q174 (capacity log5-1 = 1.32 bit)
DUP PS7.4 -> ch05:q174 (also contains the two-use zero-error code, 0.5 log5 = 1.161 bit/use)
WROTE PS7.5 -> ch04:ei-ps7-5 (C = 4 bits per use, Hamming (7,4) is perfect, zero error; decoder enumerated)
WROTE PS7.6 -> ch20:ei-ps7-6
DUP PS7.7 -> ch01:jq-13 (dots 1, dashes 2: noiseless channel capacity log(golden ratio))
WROTE PS7.8 -> ch04:ei-ps7-8
WROTE PS7.9 -> ch04:ei-ps7-9 (convention W(1|1)=eps; limit is 1/e in nats, log2(e)/e = 0.5307 in bits, verified numerically)
WROTE PS7.10 -> ch05:ei-ps7-10
WROTE PS8.1 -> ch06:ei-ps8-1
WROTE PS8.2 -> ch04:ei-ps8-2 (shown with (M-1)/tau <= M/tau)
WROTE PS8.3 -> ch06:ei-ps8-3
WROTE PS8.7 -> ch06:ei-ps8-7 (see correction below)
WROTE PS8.8 -> ch04:ei-ps8-8 (correct directions: f(P_X,P_Y*) <= f(P_X*,P_Y*) = C <= f(P_X*,Q))
WROTE PS8.9 -> ch06:ei-ps8-9
WROTE PS8.10 -> ch07:ei-ps8-10
WROTE PS10.1 -> ch07:ei-ps10-1
DUP PS10.2 -> ch07:q-S
WROTE PS10.3 -> ch07:ei-ps10-3 (0.798 sigma, 0.3634 sigma^2 vs 0.25 sigma^2, verified)
DUP PS10.4 -> ch07:q-lloyd
WROTE PS10.5 -> ch07:ei-ps10-5
WROTE PS10.6 -> ch07:ei-ps10-6 (S(D) = h(1/2-D) - h(2D)/2; reading d(1,0)=1, d(0,1)=inf as in the batch)
WROTE PS10.7 -> ch07:ei-ps10-7 (R(D) only parametric for a != b; checked against Blahut-Arimoto)
WROTE PS10.8 -> ch07:ei-ps10-8
WROTE PS10.9 -> ch07:ei-ps10-9 (R(D) = 1 - D)
WROTE PS10.10 -> ch20:ei-ps10-10

## Corrections / readings chosen
- PS8.7: the batch text has the first inequality as ">=" ; the true (and capacity-giving) direction is "<=": I(X;X+Z_G) <= I(X_G;X_G+Z_G) <= I(X_G;X_G+Z). The answer says so and gives a numerical counterexample to ">=" (binary input 0.486 bit < 0.5 bit).
- PS6.3: not written (DUP), the existing answer already treats the literal (false) claim.
- PS7.9: parameter convention stated explicitly (W(1|1)=eps).
## Caveats
- Labels of the two DUP targets with tags only (ch01 20250109#33, ch02 20250121#53) were not found as explicit labels; cited by tag.
- PS5.8 -> comp-p1-73 and PS2.4 -> 20250109#33 are judgement calls (existing questions cover the content, wording differs).
- No figures were made. Nothing was built or compiled; checks were brace/dollar balance per qa block, 40 begin/end pairs, unique labels, chapter prefix equals %%CH.
