WROTE Q1008 -> ch02:cp-q1008
DUP Q1009 -> ch02 [20250123#60] (number of types bound, stars-and-bars count; chapters/ch02_dependent_sources_types.tex line 176)
WROTE Q1010 -> ch03:cp-q1010
DUP Q1011 -> ch02 [20250123#57] (universal type-based code, line 281) and ch01:cp-q846
WROTE Q1012 -> ch01:cp-q1012 (also covers the "why entropy vs R(D)" content)
DUP Q1013 -> ch01:cp-q1012
WROTE Q1014 -> ch21:cp-q1014
WROTE Q1015 -> ch21:cp-q1015
DUP Q1016 -> ch07:q-rdconv (R(D) convex, non-increasing; also ch07:more6-bennett)
DUP Q1017 -> ch07:q-rdach (rate-distortion theorem; source coding theorem in ch01)
DUP Q1018 -> ch21:note-20241002-11 (zip vs codecs, entropy vs R(D), factor 5+)
WROTE Q1019 -> ch21:cp-q1019
WROTE Q1020 -> ch21:cp-q1020
WROTE Q1021 -> ch21:cp-q1021
Corrections: Q1010 source says the universal test detects any alternative; it only detects alternatives with D(R||Q) > eta, and the miss exponent is min over D(P||Q)<=eta of D(P||R) (Hoeffding). Q1012 source says R(0)=H "for many discrete sources"; it holds exactly when d(x,xhat)=0 only for xhat=x.
Numerics checked in notes/onenote/cp_q051_verify.py. Q1020 numbers (text 34%, float32 84%) come from zlib on this repo's ch01 text and a synthetic signal.
