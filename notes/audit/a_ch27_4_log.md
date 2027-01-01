# Audit log a_ch27_4 (ch27_stability_transition.tex, qa blocks 130-172 = WK#26 .. CY#57)

## Substantive errors fixed
- 139 (CY#14): projection integral claim reversed (it is non-zero for every n unless beta*L/2pi is an integer); corrected.
- 136 (CY#7): coupled Landau competition (g_AB g_BA > g_AA g_BB) gives bistability, not "faster grower wins"; corrected.
- 143 (CY#18): 0.095*7000^0.67 is 35.8, text said 37; set to 36 (consistent with 147, 172).
- 166 (CY#45): dislocation = one full cycle (2 pi) phase slip, text said half cycle in one place; corrected.
- 167 (CY#46): mode B linear onset is 259, not "230-260"; subcritical/quintic wording fixed (stabilising -h|a|^4 a).
- 148 (CY#23): autocorrelation wavelength is the lag of the first maximum (4x first zero crossing), not 2x.
- 149 (CY#24): ribs of the same sign are 0.8D apart, opposite-sign neighbours 0.4D (consistent with s=0.4D).
- 130 (WK#26): response at Omega/omega0=0.8 (unstable, F=0.02) re-integrated: 3.3, not 2.7.
- 162 (CY#41): Floquet maxima rechecked numerically: 0.561 (eps=0.1), 0.551 (eps=0.3), peak angle 60, 59, 56 deg.
- 169 (CY#48): lambda_c at Re=250 is 0.96D (was 0.95D).

## Verified numerically (scipy): WK#26 stable-mode gains 2.42/7.97/2.42 and unstable 24.5; WK#32 lock bands (additive 0.88-1.12; symmetric 1.75-2.24, unlocked at Omega=1: 0.979); CY#30 viscous Floquet values 0.0561/0.0453/0.0237/0.0021; CY#47 periods 121/28/581; Fourier/box numbers in CY#14.

## Per question
130 FIXED(2.7->3.3; amplitude vs phase relaxation clarified) GLOSS+1 (Stuart-Landau)
131 CLARIFIED/verified GLOSS+1 (lock-in)
132 CLARIFIED (soften unverified claims, "from memory") GLOSS+1 (hyperbolic braid instability)
133 CLARIFIED (beta, u-hat defined; selection argument softened) GLOSS+1 (Floquet multiplier)
134 OK
135 OK
136 FIXED (competition) CLARIFIED (A* from memory)
137 CLARIFIED (soften causal claim, ref from memory)
138 OK
139 FIXED (projection)
140 CLARIFIED (soften qualitative claim)
141 OK
142 OK
143 FIXED (37->36)
144 OK
145 OK
146 OK
147 OK
148 FIXED (autocorrelation)
149 FIXED (rib spacing) CLARIFIED
150 OK
151 CLARIFIED (k, nu defined; wavelength-selection sentence rewritten)
152 CLARIFIED
153 OK
154 OK
155 OK
156 OK
157 CLARIFIED (Moore-Saffman ratio convention, from memory)
158 OK
159 OK
160 CLARIFIED
161 OK
162 FIXED (numbers) GLOSS+1 (parametric resonance)
163 GLOSS+1 (inertial wave)
164 OK
165 CLARIFIED (removed unsupported stretch/compress claim)
166 FIXED (full cycle)
167 FIXED (B onset, quintic wording)
168 CLARIFIED (memoryless assumption)
169 FIXED (0.96D)
170 OK
171 CLARIFIED (soften unverified claim)
172 OK

Figures: none added. Doubtful: Re-integrated lock numbers agree; Williamson/Leweke-Williamson attributions and Moore-Saffman limit are quoted from memory and flagged in text. The Fig. caption/script of CY#41 (ch27_cy_elliptic) quotes values not regenerated.
