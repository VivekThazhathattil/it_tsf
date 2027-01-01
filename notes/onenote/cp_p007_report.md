# cp_p007 report (items P147..P177)
WROTE P147 -> ch11:cp-p147
WROTE P148 -> ch11:cp-p148
WROTE P149 -> ch11:cp-p149
WROTE P150 -> ch11:cp-p150
WROTE P151 -> ch11:cp-p151
WROTE P152 -> ch11:cp-p152
WROTE P153 -> ch11:cp-p153
WROTE P154 -> ch13:cp-p154
WROTE P155 -> ch11:cp-p155
WROTE P156 -> ch13:cp-p156 (first half overlaps ch13:more-etawall, but the eta/L ratio is new)
WROTE P157 -> ch11:cp-p157
DUP P158 -> ch26:more5-cf
DUP P159 -> ch24:poiseuille
DUP P160 -> ch26:more-pipe-friction-law (same 3/(2 kappa) defect-law integral)
DUP P161 -> ch26:more-pipe-friction-law
WROTE P162 -> ch11:cp-p162
WROTE P163 -> ch11:cp-p163
DUP P164 -> ch26:vonkarman (same momentum-integral result)
WROTE P165 -> ch11:cp-p165
WROTE P166 -> ch11:cp-p166
WROTE P167 -> ch11:cp-p167
WROTE P168 -> ch11:cp-p168
WROTE P169 -> ch12:cp-p169
WROTE P170 -> ch12:cp-p170
WROTE P171 -> ch12:cp-p171
WROTE P172 -> ch12:cp-p172
DUP P173 -> ch12:c2-p86 (production tensor for simple shear already given)
WROTE P174 -> ch12:cp-p174
WROTE P175 -> ch12:cp-p175
WROTE P176 -> ch12:cp-p176
WROTE P177 -> ch10:cp-p177
## Notes
- The source had no equation numbers resolved (Pope Eqs. 7.xx); each title restates the content. Re/Re0 conventions for P147/P148 were reconstructed from the stated results (Re=2*delta*U/nu, Re0=delta*U0/nu), which make 4/3, 16/(3Re), 12/Re consistent.
- P154: the value eps0+ ~ 0.2 is an estimate (wall-shear rms 0.4 and 0.2 in wall units, "of order"); the source figure (Fig. 7.18) is not available. P163 uses B2=8.5, kappa=0.41 (Nikuradse fully rough, quoted).
- P152: the peak-at-equal-stress statement holds to O(1/Re_tau) (neglecting dT/dy); stated in the answer. P156 assumes L=C_L*y.
- Numerics verified in scratchpad (P149, P148, P162 via root finding, P156, P163, P167, P168 sympy, P177 Monte Carlo, P174, P175 numbers).
- Source answer for P176 and P177 were correct; no corrections needed. No figures made.
