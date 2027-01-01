WROTE Q1072 -> ch04:cp-q1072
DUP Q1073 -> ch04:20250227#137 (BSC transition probabilities/matrix; unlabelled qa in ch04_channels_coding.tex)
DUP Q1074 -> ch05:q172
WROTE Q1075 -> ch04:cp-q1075
WROTE Q1076 -> ch04:cp-q1076
WROTE Q1077 -> ch04:cp-q1077
WROTE Q1078 -> ch04:cp-q1078
WROTE Q1079 -> ch04:cp-q1079
WROTE Q1080 -> ch04:cp-q1080
WROTE Q1081 -> ch21:cp-q1081
WROTE Q1082 -> ch04:cp-q1082
DUP Q1083 -> ch05:q173
DUP Q1084 -> ch05:q173
WROTE Q1085 -> ch05:cp-q1085
WROTE Q1086 -> ch04:cp-q1086
DUP Q1087 -> ch04:cp-q1086 (identical to Q1086)
WROTE Q1088 -> ch04:cp-q1088
WROTE Q1089 -> ch04:cp-q1089
WROTE Q1090 -> ch21:cp-q1090
WROTE Q1091 -> ch04:cp-q1091
DUP Q1092 -> ch05:q173
DUP Q1093 -> ch05:q173 (also ch05:more-arq)
WROTE Q1094 -> ch05:cp-q1094
WROTE Q1095 -> ch05:cp-q1095
DUP Q1096 -> ch05:q180 (also ch05:q177)
Corrections/caveats: source Q1079 Z-channel matrix was inconsistent with its text (rows 1-p,p / 0,1 vs "P(Y=1|X=1)=1"); rewrote with the standard convention (0 always correct, 1 -> 0 with prob q) and gave the closed-form capacity (verified numerically, q=0.5: 0.3219 bit, a*=0.4). Source Q1075 (c) is right (C=1 at p=1). Q1094 finite-blocklength numbers checked numerically (normal approximation vs exact binomial MDS rate). Q1082 diagram given as arrow list, no figure. Verification script: notes/onenote/cp_q054_verify.py. Q1089 kept although close to ch05:more5-bscbec (different task: general condition eps<h(p)).
