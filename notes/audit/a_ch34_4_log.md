# Audit log a_ch34_4: ch34 qa blocks 148-196 (ML11#3 .. ML12#21)
Numerics rechecked with numpy (finite differences, RR/WR SGD, Nesterov/heavy ball, local SGD, async delay limits, AdamW, orthogonal products, Lyapunov, residual Jacobian, pooling shift, karate-club spectrum, parameter counts by hand).
## Substantive errors (fixed)
- 156 (ML11#11): claim "reshuffling error scales as eta^2" was wrong for the quoted mean-square numbers. Simulation + derivation: MSE ~ eta^3 N^2 s^2/24 for eta*N<~1 (ratios 4.4, 6.3, 7.3 -> 8), saturating to eta s^2/2 - s^2/N for eta*N>~2. Text, summary line corrected; FIG ch34_rr_wr added.
- 160 (ML11#15): explanation of the Adam-L2 simulation was wrong (lambda*w does not dominate v-hat). Correct: decay divided by sqrt(v-hat)~s, rms ~ sqrt(eta s/2 lambda) (0.022, 0.0071 reproduced); also noted the AdamW 0.0597 is a single run vs theory 0.071.
- 151 (ML11#6): "residual std 0.3" inconsistent with MSE 0.078 (0.039+0.919): now MSE 0.078 (rms 0.28), sigma=1.
- 188 (ML12#13): scaled dot product 1/sqrt(d_k) attributed to Luong; it is Vaswani et al. Fixed.
- 148 (ML11#3): "tanh in gates of LSTMs" -> sigmoid gates, tanh candidate; GELU symbol phi clashed with normal density phi (renamed GELU(z)).
- 172 (ML11#27): tanh network "tends to constant" clarified (bounded, constant set by output weights, not data range).
- 186 (ML12#11): BERT described as "masked attention" -> unmasked self-attention trained by masking tokens.
## Per question
148 FIXED (above) + GLOSS+1 (saturated unit)
149 OK
150 CLARIFIED (free energy / Boltzmann statement made precise)
151 FIXED (above)
152 CLARIFIED (d defined)
153 OK (counts rechecked: 535,818 params, 535,040 MACs)
154 OK (FD errors reproduced) GLOSS+1 (adjoint)
155 CLARIFIED (run-to-run variability of 1.1e-7 / 427 noted; Euler analogy reworded)
156 FIXED + FIG ch34_rr_wr (script scripts/fig_audit_ch34_rr_wr.py, label ch34:fig-audit-rr)
157 OK
158 OK (iteration counts reproduced to +-1) GLOSS+1 (L-smooth, mu-strongly convex, kappa)
159 OK
160 FIXED
161 OK (singular-value experiment reproduced qualitatively) GLOSS+1 (Haar-uniform)
162 CLARIFIED (draw-to-draw variation of exponents noted) GLOSS+1 (sensitivity to initial conditions / Lyapunov)
163 CLARIFIED (g^y defined)
164 FIXED-minor (batch size 1 only for dense layers; regulariser remark) 
165 CLARIFIED (wording)
166 OK
167 CLARIFIED GLOSS+1 (bias-corrected)
168 OK (all counts rechecked)
169 OK (best quadratic 0.661, cubic 0.557 reproduced) GLOSS+1 (dense in C(K))
170 OK
171 CLARIFIED (what the averaged norms refer to)
172 FIXED (above)
173 OK (cliff numbers, clipping, Adam spike 6900 steps checked)
174 OK (delay thresholds, ring volumes, local-SGD fixed points reproduced) GLOSS+1 (all-reduce)
175 OK (DARTS count 1.08e18 rechecked) GLOSS+1 (bilevel)
176 CLARIFIED (pointer to existing tent-map figure ch34:fig-uat)
177 CLARIFIED (apples-to-oranges ratio explained)
178 CLARIFIED (2-D kernels for the 27C^2 vs 49C^2 count; receptive fields rechecked)
179 OK
180 OK
181 OK (LeNet, VGG-16, bottleneck counts recomputed)
182 OK
183 OK
184 OK
185 OK
186 FIXED (BERT)
187 CLARIFIED (token x in beam example)
188 FIXED (Luong/Vaswani)
189 CLARIFIED (softmax commutes with permutation, not "invariant")
190 OK
191 OK
192 OK (KV cache numbers) GLOSS+1 (arithmetic intensity)
193 OK (ViT-B/16 total 86,567,656 recomputed)
194 OK (karate eigenvalues 0.899, -0.582, -0.692 reproduced)
195 OK
196 OK GLOSS+1 (score)
## Left for the user
- Experiments quoted without code in the text (MLP extrapolation, digits FGSM/CASH, schedule comparison, toy NAS edge, IG check, BN backward check) could not be re-run exactly (random seeds unknown); structure and closed-form parts were checked.
