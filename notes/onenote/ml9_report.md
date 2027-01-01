# ml9 report (S17 Computer Vision, S18 Graph ML, S21 Causal Inference)

`notes/onenote/ml9.tex`: 53 qa blocks (S17: 20 in `%%CH 34`, labels `ch34:ml-17-1..20`; S18: 12 in `%%CH 34`, `ch34:ml-18-1..12`; S21: 21 in `%%CH 33`, `ch33:ml-21-1..21`). Figures: `ch34_ml_edges`, `ch34_ml_flow`, `ch34_ml_squash`, `ch33_ml_ipw` (scripts `scripts/fig_ml9_{edges,flow,squash,ipw}.py`). All numbers computed in numpy/scipy/scikit-learn/networkx (no OpenCV/PyTorch). Not run (described from memory and marked as such): R-CNN family/YOLO, video networks, TGN/temporal GNNs, GraphSAGE samplers, RAFT, large mesh simulators.
Cross-refs to staged labels of other batches (ch34:ml-12-18, ch34:ml-12-19, ch34:ml-19-14, from ml6) must exist after merging.

## S17 Computer Vision
- 17.1 representation, colour spaces, transformations -> ml-17-1 (array, gamma, RGB/grey/HSV/YCbCr), ml-17-2 (homogeneous transforms, interpolation, repeated resampling blur)
- 17.2 filtering, convolution, edge detection -> ml-17-3 (convolution vs correlation, separable, FFT), ml-17-4 (Sobel, Canny, hysteresis; fig)
- 17.3 segmentation and feature extraction -> ml-17-5 (Hough, Harris), ml-17-6 (Otsu, k-means, region growing, watershed)
- 17.4 image classification -> ml-17-7 (equivariance vs invariance, receptive field, 1x1, parameter counts), ml-17-8 (FGSM adversarial examples). Existing: ch34:cnn, ch34:ps-m5, ps-m9, ml-12-3
- 17.5 R-CNN, Fast, Faster R-CNN, YOLO -> ml-17-9 (evolution, RoI pooling, RPN, anchors, loss), ml-17-10 (NMS, IoU, anchor assignment)
- 17.6 semantic/instance/panoptic -> ml-17-12 (FCN, U-Net, Mask R-CNN, PQ)
- 17.7 image generation -> ml-17-14 (latent diffusion, classifier-free guidance; basic theory existing ch34:vae, ch34:gan, ch34:diff)
- 17.8 optical flow -> ml-17-15 (Lucas-Kanade, aperture, pyramids; fig), ml-17-16 (PIV window bias)
- 17.9 video, action recognition -> ml-17-17
- 17.10 ViT and multimodal -> ml-17-18 (scaling, positional interpolation, Swin); DUP ch34:ml-12-18 (ViT construction), DUP ch34:ml-19-14 (CLIP)
- 17.11 registration, geometric transformations -> ml-17-19 (phase correlation, Kabsch, DLT homography), ml-17-20 (RANSAC, mutual information), ml-17-2
- 17.12 IoU, mAP, pixel metrics -> ml-17-10 (IoU), ml-17-11 (AP/mAP), ml-17-12 (PQ), ml-17-13 (IoU/Dice/pixel accuracy)

## S18 Graph Machine Learning
- 18.1 graph fundamentals -> DUP ch35:gt-2-1, gt-2-4, gt-2-5, gt-2-6 (vertices, edges, directed, weighted, multigraphs), ch35:gt-5-1, gt-5-5 (adjacency)
- 18.2 representations (lists, matrices, incidence) -> DUP ch35:gt-5-1, ch35:gt-5-4 (data structures), ch35:gt-2-14 (incidence/hypergraph)
- 18.3 degree, paths, cycles, connectivity, components, density -> DUP ch35:gt-3-1..3-5, ch36:gt-7-1, ch36:gt-7-2
- 18.4 centralities (degree, betweenness, closeness, eigenvector, PageRank) -> DUP ch36:gt-8-1..gt-8-7
- 18.5 Laplacians and spectral graph theory -> DUP ch35:gt-28-11, gt-15-2, gt-15-3, gt-15-13; new ml-18-1 (graph Fourier, Chebyshev), ml-18-5 (Laplacian smoothing, graph Fourier vs POD)
- 18.6 community detection and modularity -> DUP ch36:gt-14-1..gt-14-7 (modularity, Louvain/Leiden, spectral), gt-14-4 (reliability)
- 18.7 embeddings and representation learning -> DUP ch36:gt-25-20, ch36:gt-25-21 (DeepWalk, node2vec, representation learning); ml-18-9 (KG embeddings)
- 18.8 node classification, link prediction, graph classification -> DUP ch36:gt-25-19, ch36:gt-22-6, gt-22-7, gt-22-9; new ml-18-1 (node classification test), ml-18-6 (link-prediction leakage), ml-18-7 (graph classification, readout, WL kernel)
- 18.9 GCN -> ml-18-1 (spectral derivation, karate training), ml-18-3 (over-smoothing and over-squashing), ml-18-12 (neighbour explosion, sampling); existing ch34:ml-12-19, ch35:gcn
- 18.10 GAT -> ml-18-2 (static attention, GATv2); existing ch34:ml-12-19 (brief), ch35:gtrans
- 18.11 message-passing neural networks -> ml-18-4 (learned stencil), ml-18-7 (expressivity); DUP ch35:gcn, ch35:wl, ch36:gt-25-18
- 18.12 temporal and dynamic graph learning -> ml-18-8
- 18.13 knowledge graph embeddings and reasoning -> ml-18-9 (TransE, RotatE, ComplEx, DistMult), ml-18-10 (evaluation, rules); existing ch33:ml-4-6 (intro)
- 18.14 graph anomaly detection -> ml-18-11
- 18.15 physical systems, scientific networks, fluids -> ml-18-4 (mesh/particle graph networks), ml-18-5 (sensor graphs); existing ch36:gt-22-5 (network reconstruction)

## S21 Causal Inference
- 21.1 association vs causation -> ml-21-1 (ladder), ml-21-2 (omitted-variable bias), existing ch33:ml-4-13 (seeing vs doing, Simpson, backdoor)
- 21.2 structural causal models -> ml-21-1
- 21.3 DAGs and causal graphs -> ml-21-3 (d-separation, Markov equivalence); existing ch36:gt-22-4
- 21.4 confounding, mediation, collider bias -> ml-21-2 (confounding), ml-21-4 (mediation), ml-21-5 (collider, Berkson, M-bias)
- 21.5 interventions and do-operator -> ml-21-1, ml-21-6 (do-calculus, front-door)
- 21.6 observational vs interventional -> ml-21-1, ml-21-2
- 21.7 potential outcomes -> ml-21-7
- 21.8 ATE and CATE -> ml-21-7 (ATE), ml-21-8 (CATE learners), ml-21-9 (variance, CUPED)
- 21.9 instrumental variables -> ml-21-10 (Wald, 2SLS), ml-21-11 (weak IV, LATE)
- 21.10 propensity scores and matching -> ml-21-12 (balancing score, IPW, overlap), ml-21-13 (matching, doubly robust)
- 21.11 causal discovery -> ml-21-14 (PC), ml-21-15 (LiNGAM), ml-21-16 (GES, NOTEARS)
- 21.12 Granger causality and limitations -> ml-21-17; DUP ch23:note-20241203-3, ch23:note-20241018-27, ch23:note-20241018-32, ch23:more-te-hidden
- 21.13 information-theoretic dependence and causality -> ml-21-18; DUP ch23:te, ch23:more-te-vs-corr, ch23:more-te-pitfalls
- 21.14 transfer entropy and conditional TE -> ml-21-18 (conditional TE in a chain); DUP ch23:te, ch23:te-gauss, ch23:note-20241113-1
- 21.15 causal representation learning -> ml-21-19
- 21.16 counterfactuals and causal prediction -> ml-21-20 (counterfactuals, PNS), ml-21-21 (invariance, causal vs predictive under shift)

## Summary
Written 53 (S17 20, S18 12, S21 21); bullets mapped to existing labels only (DUP): 18.1-18.4, 18.6, 18.7 (with extras), part of 17.10; interview-tagged: see count in final report; 4 figures.
