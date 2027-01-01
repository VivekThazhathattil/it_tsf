# cp_q057 report (Q1135..Q1159)
DUP Q1135 -> ch06:20250325#237 (label ch06:fig-units)
DUP Q1136 -> ch06:20250325#246 (label ch06:fig-quant)
DUP Q1137 -> ch06 interview "why can differential entropy be negative" (ch06:more6-iv-negh)
DUP Q1138 -> ch06:20250325#243 (ch06:fig-maxent) and ch05:q200
DUP Q1139 -> ch06:20250325#242 (uniform entropy; ch06:pp-5 for the maximum)
WROTE Q1142 -> ch06:cp-q1142
WROTE Q1144 -> ch20:cp-q1144
DUP Q1140 -> ch06 "change of variables Y=g(X)" question (and ch06:cp-p405)
DUP Q1141 -> ch06:20250325#245 (ch06:fig-scaling)
DUP Q1143 -> ch06:20250325#231 (ch06:fig-cap) and ch06:more6-iv-capacity
DUP Q1145 -> ch06:20250325#243 / ch05:q200
DUP Q1146 -> ch06:20250325#242
DUP Q1147 -> ch20 "Show that among continuous densities with given variance ... exponential" question and the ch20 exponential-burst exam question
WROTE Q1148 -> ch06:cp-q1148
DUP Q1149 -> ch06:20250327#252 (ch06:fig-uv)
WROTE Q1150 -> ch06:cp-q1150
WROTE Q1151 -> ch06:cp-q1151
WROTE Q1152 -> ch06:cp-q1152
DUP Q1153 -> ch20 "Show that among continuous densities with a given variance the Gaussian ... exponential ... interval" question (also ch06:pp-5)
WROTE Q1154 -> ch06:cp-q1154
WROTE Q1155 -> ch06:cp-q1155
DUP Q1156 -> ch06:20250327#250 (chain rule, with the -E log f(x_i|x^{i-1}) derivation)
DUP Q1157 -> ch06:20250327#249
WROTE Q1158 -> ch06:cp-q1158
WROTE Q1159 -> ch06:cp-q1159

Counts: WROTE 10 (ch06: 9, ch20: 1), DUP 15, SKIP 0.
Verified numerically (scipy): entropies of Gaussian/Laplace/Cauchy, beta and gamma formulas against scipy.stats entropy, quantised-vs-differential table, KL example, bivariate Gaussian and unit-disc mutual information, VAE numbers.
Corrections to source: none substantive. Source Q1148 compared "equal scale"; I added the caveat that equal scale is not equal variance. Source Q1151 said small alpha,beta reduce entropy "because structured"; I state the exact fact (beta entropy <= 0, maximum 0 at uniform).
Caveat: the existing site questions carry mostly no explicit \label, so DUP targets are given by tag; Q1155/Q1158 overlap partly with ch06 #248/#250 but add the subadditivity/iff-independence content. Q1154 refers in words to the Laplace/Cauchy question (cp-q1148).
