# ml5 report: S11 (neural networks) and S20 (optimisation)

Output: `notes/onenote/ml5.tex` (51 qa blocks: 27 for ML11 in ch34, 24 for ML20 of which 21 in ch33 and 3 in ch34). Runs in the file: `%%CH 34` (ML11#1-27), `%%CH 33` (ML20#1-17, 19, 21-23), `%%CH 34` (ML20#18, 20, 24). Parts `ml5_p1/p2/p3.tex` are the unmerged pieces (identical content). Compiled once standalone in scratch with the book preamble: no errors, all 4 figures found; only the usual cross-reference warnings (labels live in other files) and a few overfull hboxes from long inline maths.
Figures (scripts/fig_ml5_*.py -> figures/): ch34_ml_act (ML11#3), ch33_ml_cg (ML20#7), ch33_ml_saddle (ML20#16, #17), ch33_ml_bo (ML20#22). All viewed at 70 dpi after the last run.
Counts: 51 written, 0 pure DUP (every item overlapping an existing question is a more specific one that points to it), 16 interview-tagged (ML11: 1,5,6,7,9,11,15,19,20,27; ML20: 2,7,11,12,18,19).

## S11 (labels ch34:ml-11-k unless noted)
- 11.1 biological inspiration, artificial neurons: ml-11-1
- 11.2 McCulloch-Pitts, perceptron: ml-11-1 (gates, learning rule, Novikoff bound)
- 11.3 single-layer and multilayer perceptrons: ml-11-1, ml-11-2 (region counts), ml-11-8; existing ch34:xor
- 11.4 activations sigmoid, tanh, ReLU, Leaky ReLU, ELU, GELU, softmax: ml-11-3 (all but softmax), ml-11-4 (dying ReLU, leaky/ELU remedies), ml-11-5 (softmax)
- 11.5 forward propagation: ml-11-8
- 11.6 losses MSE, BCE, CCE, NLL: ml-11-6 (NLL view, MSE+sigmoid trap), ml-11-7 (softmax-CE)
- 11.7 backprop and chain rule: ml-11-9 (reverse vs forward mode, checkpointing), ml-11-10 (skip/shared/gate nodes); existing ch34:backprop, ch34:ps-g10
- 11.8 gradients of network parameters: ml-11-7 (W, b, logits), ml-11-10, ml-11-18 (BN backward); existing ch34:backprop
- 11.9 GD and SGD: ml-11-11 (reshuffling), ml-11-12 (batch/LR scaling); existing ch34:op-1, op-2, ch33:op-7
- 11.10 mini-batch GD: ml-11-11, ml-11-12; existing ch34:op-1
- 11.11 momentum, Nesterov, AdaGrad, RMSProp, Adam, AdamW: Nesterov ml-11-13; AdaGrad ml-11-14; AdamW ml-11-15; momentum existing ch34:op-3, op-6; RMSProp ch34:op-9; Adam ch34:op-4, op-5; compare ch34:opt
- 11.12 Xavier, He, orthogonal: ml-11-16 (orthogonal, dynamical isometry, Xavier uniform bound/backward variance); Xavier/He derivation existing ch34:init
- 11.13 vanishing and exploding gradients: ml-11-17 (exploding, Lyapunov exponent), ch34:ml-20-18 (clipping); vanishing existing ch34:ps-m11; ml-11-10 (residual paths)
- 11.14 batch norm, layer norm, others: ml-11-18 (BN backward, scale invariance), ml-11-19 (train/eval, small batch, LN/IN/GN/RMSNorm); existing ch34:ps-m12 (layer norm)
- 11.15 dropout and other regularisation: ml-11-20 (dropout), ml-11-21 (early stopping, input noise, weight decay, label smoothing, augmentation, max-norm)
- 11.16 LR schedules and warm-up: ml-11-22 (schedule comparison, Adam warm-up, RAdam rho_t, transformer schedule); existing ch34:sched
- 11.17 architectures and computational complexity: ml-11-23 (params/FLOPs/memory, 6ND), ml-11-8, ml-11-2; existing ch34:cost
- 11.18 universal approximation: ml-11-24 (non-polynomial theorem, numerical test); existing ch34:uat
- 11.19 interpretability and limitations: ml-11-25 (gradients, integrated gradients), ml-11-26 (adversarial/FGSM), ml-11-27 (extrapolation and other limits)

## S20
- 20.1 unconstrained and constrained optimisation: ch33:ml-20-1
- 20.2 convex and non-convex: ch33:ml-20-2
- 20.3 GD and SGD: ch33:ml-20-3 (descent lemma, rates), ch33:ml-20-4 (SGD rates, averaging); existing ch34:op-1, op-2, ch33:op-7
- 20.4 Newton and quasi-Newton: ch33:ml-20-5 (Newton, Gauss-Newton, LM), ch33:ml-20-6 (BFGS, L-BFGS)
- 20.5 conjugate gradient: ch33:ml-20-7 (figure)
- 20.6 coordinate descent: ch33:ml-20-8
- 20.7 proximal gradient: ch33:ml-20-9 (ISTA, FISTA, prox examples), ch33:ml-20-14 (projected gradient)
- 20.8 subgradient: ch33:ml-20-10
- 20.9 Lagrangian duality and KKT: ch33:ml-20-11, ch33:ml-20-12 (failures); existing ch33:svm
- 20.10 constrained optimisation and penalty methods: ch33:ml-20-13 (quadratic/l1 penalty, augmented Lagrangian), ch33:ml-20-14 (log barrier, projected gradient)
- 20.11 learning-rate selection and adaptive optimisation: ch33:ml-20-15; adaptive: existing ch34:op-4, op-5, op-9, new ch34:ml-11-14, ml-11-15
- 20.12 landscapes, saddles, local minima: ch33:ml-20-16 (figure), ch33:ml-20-17
- 20.13 gradient clipping and numerical stability: ch34:ml-20-18 (clipping), ch33:ml-20-19 (stability)
- 20.14 distributed and parallel optimisation: ch34:ml-20-20 (ring all-reduce, staleness, local SGD)
- 20.15 hyperparameter optimisation (grid, random, Bayesian, successive halving): ch33:ml-20-21 (grid vs random), ch33:ml-20-22 (Bayesian, figure), ch33:ml-20-23 (successive halving, Hyperband)
- 20.16 NAS and AutoML: ch34:ml-20-24

## Caveats
Every number in the answers was computed here with numpy/scipy/scikit-learn/sympy (scripts in the scratchpad `ml5/`, figure scripts in `scripts/`). Statements quoted from memory and marked as such in the text: Montufar et al. region lower bound, Hanin-Sellke/Lu et al. widths, reshuffling O(1/K^2) rate, AdamW paper claims, Zhang et al. clipping smoothness, Baldi-Hornik/Kawaguchi no-bad-minima results, Lee et al. saddle result, Dauphin et al., edge-of-stability, NAS GPU-day cost, auto-sklearn description, local-SGD theory, bfloat16 format. Not run: no PyTorch/TensorFlow/CUDA/MPI; distributed training and async updates are numpy toy models (delayed-gradient recursion, local-SGD fixed points), real all-reduce was not executed. The GOE positive-definiteness probabilities are Monte Carlo (141 events at n=6). Trust-region Newton on 50-d Rosenbrock landed in the known second local minimum (reported as such).
