# ml6 report (S12 Deep Learning Architectures, S19 Generative AI)

All questions are in `notes/onenote/ml6.tex` (single `%%CH 34` run, 49 qa blocks: 27 for S12, 22 for S19). Label prefix `ch34:ml-<sec>-<k>`.
Verification scripts (stdout only): `scripts/ml6_calc1.py`, `ml6_calc2.py`, `ml6_calc2b.py`, `ml6_calc3.py`, `ml6_calc3b.py`, `ml6_calc3c.py`, `ml6_calc4.py`, `ml6_calc5.py`, `ml6_calc6.py`. Figures: `scripts/fig_ml6_<name>.py` -> `figures/ch34_ml_<name>.pdf` (skipgrad, gamegd, langevin, opmodes, iwae, gcnsmooth), each viewed at 70 dpi.

## S12 bullets
- 12.1 hierarchical feature learning -> ml-12-1, ml-12-2 (existing: ch34:uat, ch34:ps-m8 what is deep learning)
- 12.2 deep feedforward networks -> ml-12-2, ml-12-1 (existing: ch34:xor, ch34:backprop, ch34:init)
- 12.3 CNNs -> ml-12-3, ml-12-4 (existing: ch34:cnn, ch34:ps-m5, ps-m9)
- 12.4 convolution operations, kernels, strides, padding, dilation, receptive fields -> ml-12-3 (arithmetic, receptive field), ml-12-4 (kernel/input gradient, transposed convolution)
- 12.5 pooling and feature maps -> ml-12-5 (feature-map sizes also ml-12-3)
- 12.6 LeNet, AlexNet, VGG, ResNet, Inception, EfficientNet -> ml-12-6
- 12.7 residual and skip connections -> ml-12-7 (existing partial: ch34:ps-m11 vanishing gradient)
- 12.8 RNNs -> ml-12-8 (existing: ch34:rnn)
- 12.9 BPTT -> ml-12-8
- 12.10 LSTM -> ml-12-9
- 12.11 GRU -> ml-12-10
- 12.12 bidirectional recurrent networks -> ml-12-11
- 12.13 encoder-decoder -> ml-12-12
- 12.14 attention mechanisms -> ml-12-13 (additive/multiplicative/Nadaraya-Watson), ml-12-14 (existing: ch34:attn)
- 12.15 transformers: self-attention -> ml-12-14, ml-12-17 (KV cache), existing ch34:attn; multi-head -> existing ch34:ps-m23, ch34:ps-m10 (DUP); positional encoding -> ml-12-16 (RoPE etc.), existing ch34:posenc; feedforward blocks -> existing ch34:ps-g11 (DUP); layer norm placement -> ml-12-15 (existing ch34:ps-m12)
- 12.16 ViT -> ml-12-18
- 12.17 GNNs: graph convolution, message passing, graph attention, graph pooling -> ml-12-19 (existing ch36:gt-25-18 for aggregators/expressivity)
- 12.18 autoencoders: undercomplete, sparse -> ml-12-20; denoising -> ml-12-21; variational -> ml-12-22 (reparameterisation), ml-19-5 (ELBO gap), existing ch34:ae, ch34:vae
- 12.19 GANs -> ml-12-23, ml-19-6 (existing: ch34:gan, ch34:ps-m2, ch34:ps-m3)
- 12.20 diffusion and score-based -> ml-19-9, ml-19-10, ml-19-11, ml-12-21 (existing ch34:diff)
- 12.21 deep RL architectures -> ml-12-24
- 12.22 PINNs -> ml-12-25 (existing ch34:pinn)
- 12.23 neural operators: FNO, DeepONet, related -> ml-12-26, ml-12-27 (existing ch34:fno)

## S19 bullets
- 19.1 discriminative versus generative -> ml-19-1
- 19.2 joint probability modelling, likelihood-based learning -> ml-19-2
- 19.3 autoregressive models -> ml-19-3, ml-19-4 (decoding), ml-12-12, ml-12-17
- 19.4 VAEs -> ml-19-5, ml-12-22, ml-12-20 (existing ch34:vae, ch34:ps-g11 collapse figure)
- 19.5 GANs -> ml-12-23, ml-19-6 (existing ch34:gan)
- 19.6 normalising flows -> ml-19-7, ml-19-8 (existing ch34:flow)
- 19.7 diffusion probabilistic models -> ml-19-9 (existing ch34:diff)
- 19.8 score matching and denoising score matching -> ml-19-10, ml-19-11, ml-12-21
- 19.9 transformer-based generative models -> ml-19-12 (6ND, scaling), ml-19-13 (VQ tokens), ml-19-3 (existing ch34:llm, ch34:ps-g1)
- 19.10 multimodal generative models -> ml-19-14 (CLIP), ml-19-13 (image tokens), ml-19-15 (text conditioning)
- 19.11 conditional and controllable generation -> ml-19-15 (classifier-free guidance), ml-19-16 (ControlNet-type conditioning), ml-19-4
- 19.12 fine-tuning and personalisation -> ml-19-16
- 19.13 evaluation: likelihood -> ml-19-2, ml-19-19; FID -> ml-19-17; precision/recall -> ml-19-18; human evaluation -> ml-19-19
- 19.14 limitations, bias, safety, responsible use -> ml-19-20 (model collapse), ml-19-21 (hallucination), ml-19-22 (bias, privacy, misuse, energy)

## Counts
49 written, 0 exact DUP (partial overlaps are listed above and linked in the text), interview-tagged: 34 (19 in S12, 15 in S19; the tags in the .tex are authoritative), figures 6.

## Caveats
- Computed by me (numpy/scipy/sklearn/networkx, scripts above): all numbers in tables and the text of the quoted numerical experiments, parameter counts (LeNet 61,706; VGG-16 138,357,544; ResNet-50 25.5M; ViT-B/16 86,567,656), receptive fields, BPTT gradient check, MADE/coupling-layer checks, DDPM/DDIM Gaussian test, FID bias, precision/recall, model-collapse simulation.
- Not run (described honestly in the text): PyTorch/TensorFlow models, GNN training, DQN, PINN or operator training, diffusion fine-tuning, GPU/hardware throughput.
- Attributions and facts quoted from memory (marked "from memory" in the text): Telgarsky depth separation, Veit et al., Pascanu et al., Hochreiter-Schmidhuber/Gers/Jozefowicz, Chung et al., Xiong et al. (pre-LN vs post-LN), RoPE/ALiBi, GQA/MQA, ViT data requirement, Kipf-Welling, Baldi-Hornik, DQN architecture, Chen-Chen/DeepONet/FNO, Greif-Urban n-width, Ng-Jordan, Theis et al., Burda et al., Rainforth et al., Holtzman et al., FFJORD, Ho et al. schedule, Song-Ermon, Hoffmann et al. (D/N about 20), VQ-VAE, CLIP, classifier-free guidance, DreamBooth/textual inversion, FID/precision-recall definitions, Kalai-Vempala, Shumailov et al. The two toy experiments whose outcome differed from the textbook claim (naive Bayes vs logistic regression at n=10; pre-LN vs post-LN Jacobian norm) are reported as measured.
