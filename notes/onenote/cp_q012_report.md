# cp_q012 report (Q181..Q196), all placed in ch39
WROTE Q181 -> ch39:cp-q181
WROTE Q182 -> ch39:cp-q182
WROTE Q183 -> ch39:cp-q183
WROTE Q184 -> ch39:cp-q184
WROTE Q185 -> ch39:cp-q185
WROTE Q186 -> ch39:cp-q186
WROTE Q187 -> ch39:cp-q187
WROTE Q188 -> ch39:cp-q188
WROTE Q189 -> ch39:cp-q189
WROTE Q190 -> ch39:cp-q190
WROTE Q191 -> ch39:cp-q191
WROTE Q192 -> ch39:cp-q192
WROTE Q193 -> ch39:cp-q193
WROTE Q194 -> ch39:cp-q194
WROTE Q195 -> ch39:cp-q195
WROTE Q196 -> ch39:cp-q196
Corrections to the source answers:
- Q181: inequality at the ends is <=0 (v may vanish at an endpoint), contradiction still holds; the source's variational sketch for "exactly n-1 zeros" replaced by the Prufer-angle argument.
- Q182: Green's function must solve L_x G = delta(x-xi) (source had r*delta, and a jump condition with r); jump is p(xi)[G_x]=-1.
- Q185: seismometers are not generally overdamped (usually tuned to zeta near 0.7); removed that example.
- Q189: source said zeta=1 is the "largest" damping avoiding oscillation; it is the smallest. Also added that 2% settling is shortest at zeta about 0.78, not at 1.
- Q196: "E ~ exp(-2 zeta wn t)" is the envelope only (dE/dt = -c xdot^2 vanishes twice per cycle).
Caveats: numerics checked in notes/onenote/cp_q012_verify.py (settling times, M_r, half-power points, Green series, Rayleigh quotient, resonance ODE). Q184/186/188/189 overlap in content but each asks a different task (classification, underdamped derivation with ICs, overdamped, critical); Q185 vs Q193 differ (physical comparison with numbers vs transient/steady state). No figures.
