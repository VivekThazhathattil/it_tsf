# ml10 report (S22 Physics-informed and scientific ML, S23 Model evaluation, validation and interpretability)

`notes/onenote/ml10.tex`: 42 qa blocks (21 for S22, 21 for S23), runs `%%CH 32` (S22 data-driven flow modelling: ml-22-11..18), `%%CH 33` (S23 classical evaluation/interpretability: ml-23-1..19), `%%CH 34` (S22 SciML methods ml-22-1..10, 19..21; S23 deep-learning items ml-23-20, ml-23-21). 15 interview-tagged. 4 figures (scripts/fig_ml10_*.py -> figures/ch34_ml_pinnbias, ch34_ml_lorenzgrad, ch34_ml_stencilamp, ch33_ml_cvleak; each viewed at 70 dpi). Figure data file: `notes/onenote/ml10_pinn.pkl` (PINN training history). Verification scripts (stdout only): `scripts/ml10_calc1.py` .. `ml10_calc38.py`.
Labels: `ch32:ml-22-k`, `ch33:ml-23-k`, `ch34:ml-22-k`, `ch34:ml-23-k`. Cross-references (`\qref`) only point to labels in the same chapter (existing chapter file or this file); other chapters are cited in words.

## S22 bullets
- 22.1 introduction to scientific ML -> ch34:ml-22-1
- 22.2 data-driven vs physics-based -> ch34:ml-22-1 (misspecified physics vs kernel regression, in range and extrapolation)
- 22.3 hybrid physics/data models -> ch34:ml-22-2 (residual, closure, parameter, architecture forms; right-structure model); universal DEs also ch34:ml-22-7
- 22.4 PINNs -> ch34:ml-22-3 (spectral bias, hand-derived-gradient PINN); existing ch34:pinn (Burgers nu sweep), ch32:pinn, ch34:ml-12-25 (conditioning, other batch)
- 22.5 conservation laws/governing equations in loss -> ch34:ml-22-4 (weights, trivial minimiser, hard constraints, stream function)
- 22.6 automatic differentiation, differentiable programming -> ch34:ml-22-5 (forward/reverse/complex step, Lorenz gradient explosion); existing ch34:ml-11-9 (backprop = reverse mode, other batch)
- 22.7 neural differential equations -> ch34:ml-22-6 (neural ODE), ch34:ml-22-7 (neural SDE, UDE, CDE, drift/diffusion identifiability)
- 22.8 neural ODEs -> ch34:ml-22-6 (adjoint vs discrete adjoint, memory, instability)
- 22.9 neural PDEs -> ch34:ml-22-8 (learned stepper, amplification factor, rollout stability)
- 22.10 Fourier neural operators -> ch34:ml-22-9 (truncation, Gibbs, aliasing); existing ch34:fno, ch34:ml-12-26 (other batch)
- 22.11 DeepONets and operator learning -> ch34:ml-22-10 (Chen-Chen theorem, numerical experiment)
- 22.12 ML reduced-order modelling -> ch32:ml-22-11 (Kolmogorov n-width, transport); existing ch32:galerkin, ch32:more-poddmd, ch32:gm-1
- 22.13 ML for turbulence modelling -> ch32:ml-22-12 (realizability, projection, a-priori vs a-posteriori); existing ch32:mlclosure, ch34:equi, ch34:closure
- 22.14 flow-field reconstruction, super-resolution -> ch32:ml-22-13 (MSE vs spectra, divergence-free reconstruction); existing ch32:superres, ch34:sr
- 22.15 data assimilation and state estimation -> ch32:ml-22-14 (EnKF, inflation, localisation, Lorenz-96); existing ch32:more4-kalman
- 22.16 SINDy -> ch32:ml-22-15 (noise, weak form, threshold); existing ch32:sindy
- 22.17 DMD and extensions -> ch32:ml-22-16 (Hankel DMD, DMDc); existing ch32:dmd, ch32:more2-dmdnoise, ch32:more-poddmd
- 22.18 Koopman operator learning -> ch32:ml-22-17 (EDMD convergence, residual test); existing ch32:kp-1, ch32:kp-2
- 22.19 discovering governing equations -> ch32:ml-22-18 (PDE-FIND on Burgers), ch32:ml-22-15, ch34:ml-22-2
- 22.20 UQ and physical consistency -> ch34:ml-22-19 (ensembles, aleatoric/epistemic, coverage, consistency checks); conformal in ch33:ml-23-10
- 22.21 generalisation across Re, geometry, BC -> ch34:ml-22-20 (log-linear vs trees/nets, regime change, regime-wise CV); existing ch34:pitfalls
- 22.22 applications (fluids, aerodynamics, heat transfer, computational physics) -> ch34:ml-22-21 (surrogate economics, heat conduction example), ch34:ml-22-20 (heat transfer correlation), ch34:ml-22-1; aerodynamic surrogates only described, not run

## S23 bullets
- 23.1 training/validation/testing -> ch33:ml-23-1
- 23.2 holdout and k-fold -> ch33:ml-23-1; existing ch33:cv
- 23.3 stratified, grouped, nested CV -> ch33:ml-23-2 (stratified, grouped), ch33:ml-23-3 (nested)
- 23.4 temporal and spatial validation -> ch33:ml-23-4 (+ figure); existing ch33:leakage
- 23.5 bias-variance decomposition -> ch33:ml-23-5 (0-1 loss decomposition, experiment); DUP existing ch33:biasvar, ch33:learncurve, ch33:ml-10-11 (other batch)
- 23.6 significance testing and confidence intervals -> ch33:ml-23-6 (McNemar, corrected resampled t); ch33:ml-23-7 (bootstrap CIs); existing ch33:ml-14-16 (other batch)
- 23.7 bootstrap and permutation tests -> ch33:ml-23-7 (bootstrap), ch33:ml-23-8 (permutation test); existing ch33:ml-10-4 (bagging/OOB, other batch)
- 23.8 calibration and UQ -> ch33:ml-23-9 (temperature scaling, ECE fragility), ch33:ml-23-10 (conformal); existing ch33:calibration; ensembles ch34:ml-22-19
- 23.9 feature and permutation importance -> ch33:ml-23-11; existing ch33:ml-8-8, ch33:ml-10-12 (other batches)
- 23.10 PDP and ICE -> ch33:ml-23-12
- 23.11 SHAP -> ch33:ml-23-13 (exact enumeration)
- 23.12 LIME -> ch33:ml-23-14
- 23.13 saliency maps, integrated gradients, activation visualisation -> ch34:ml-23-20 (activation visualisation/class-activation maps only described); existing GT25#22 (graph explanation, other batch)
- 23.14 counterfactual explanations -> ch33:ml-23-15
- 23.15 robustness, sensitivity analysis, adversarial examples -> ch33:ml-23-16 (Sobol, Morris), ch34:ml-23-21 (PGD, adversarial training, gradient masking); existing FGSM question ch34:ml-11-26 (other batch)
- 23.16 out-of-distribution detection -> ch33:ml-23-17; existing ch33:ml-5-9 (distribution shift, other batch)
- 23.17 reproducibility, seeds, statistical variability -> ch33:ml-23-18
- 23.18 benchmarking and fair comparisons -> ch33:ml-23-19; ch33:ml-23-1 (winner's curse)

## Caveats
- Not run / recalled from literature (stated in the text): Kernel SHAP and Tree SHAP, Fourier-feature remedy for PINNs, least-squares shadowing, momentum-style stabilisers for learned solvers beyond noise injection, randomised smoothing, CAM/activation visualisation on a CNN, aerodynamic surrogate speed-ups, deterministic-GPU switches, Friedman tests, purging/embargo terminology, theorem statements (Chen-Chen, Nadeau-Bengio correction), Lyapunov exponent 0.9 of Lorenz-63, Dittus-Boelter and laminar Nu=3.66 (textbook values).
- Single-realisation numbers: EnKF table (ch32:ml-22-14), super-resolution table (ch32:ml-22-13), the PGD/FGSM equality (network nearly linear locally).
- Unexplained residuals: nested CV still shows 0.536 vs 0.5 (ch33:ml-23-3); the continuous adjoint gave accurate parameter gradients even when state reconstruction failed (ch34:ml-22-6), so the stiff failure case is argued from the reconstruction error, not shown to break the gradient.
- Calculation scripts for figures re-run the experiments (cvleak, stencilamp, lorenzgrad) for provenance.
