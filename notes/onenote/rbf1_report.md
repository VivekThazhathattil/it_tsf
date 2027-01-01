# rbf1 report (OneNote section RBF, page 2 "000 Jwala RBF PS", lines k=1..33: ids 202602151433 .. 202602151505)
Output: `notes/onenote/rbf1.tex` (33 qa blocks, all `%%CH 32`, labels `ch32:rbf-k`). Script: `scripts/fig_rbf1_all.py` (prints every quoted number; < 1 min). Figures: `figures/ch32_rbf1_{spectral,kernels,epsilon,convergence,norms,divfree,meshdef,distort,svals}.pdf`.
Note: the brief says ids 1433..1500, but the first 33 lines of rbf\2.txt end at id 202602151505 (the file has a 1500 -> 1501 minute rollover); lines were taken by order k=1..33.
Images: page 1 is empty, page 2 has no images (images=0): nothing to read, nothing unaccounted.

Format: `page | item | status`

2 | k=1 [202602151433] Why are pseudospectral solvers highly accurate for PDEs? | WRITTEN ch32:rbf-1
2 | k=2 [202602151434] Why do we have local basis functions if there is already global basis  | WRITTEN ch32:rbf-2
2 | k=3 [202602151435] What is the general expression for the unknown function (the approxima | WRITTEN ch32:rbf-3
2 | k=4 [202602151436] In the solution representation of the pseudospectral methods, how are  | WRITTEN ch32:rbf-4
2 | k=5 [202602151437] Since we are interested in spatial part of the solution, we ignore the | WRITTEN ch32:rbf-5
2 | k=6 [202602151438] How to best choose the number of points and how to scatter them for RB | WRITTEN ch32:rbf-6
2 | k=7 [202602151439] Why are radial basis functions called so? | WRITTEN ch32:rbf-7
2 | k=8 [202602151440] Are radial basis functions scalar? Are there vector radial basis funct | WRITTEN ch32:rbf-8
2 | k=9 [202602151441] But what does the basis in radial basis mean? | WRITTEN ch32:rbf-9
2 | k=10 [202602151442] Is the radius used in radial basis function arbitrary? Can it be any n | WRITTEN ch32:rbf-10
2 | k=11 [202602151443] Do we require radial basis functions to be square integrable? What all | WRITTEN ch32:rbf-11
2 | k=12 [202602151444] What all conditions does a general basis function have to follow? Isn' | WRITTEN ch32:rbf-12
2 | k=13 [202602151445] What does multiquadric and inverse multiquadric mean?  | WRITTEN ch32:rbf-13
2 | k=14 [202602151446] What are the differences between gaussian, multiquadric and inverse mu | WRITTEN ch32:rbf-14
2 | k=15 [202602151447] Why is multiquadric called so? | WRITTEN ch32:rbf-15
2 | k=16 [202602151448] What are differential operators? How do they transform scalar RBFs to  | WRITTEN ch32:rbf-16
2 | k=17 [202602151449] Explain divergence-free kernel expression to construct vector valued R | WRITTEN ch32:rbf-17
2 | k=18 [202602151450] Can RBF PS methods be used for modelling fluid structure interactions? | WRITTEN ch32:rbf-18
2 | k=19 [202602151451] Isn't the number of points required to properly approximate a function | WRITTEN ch32:rbf-19
2 | k=20 [202602151452] How is spatial order of accuracy determined for RBF PS method in fluid | WRITTEN ch32:rbf-20
2 | k=21 [202602151453] Can different radial basis functions be used for different spatial poi | WRITTEN ch32:rbf-21
2 | k=22 [202602151454] Can different norms be used for different spatial points in the same f | WRITTEN ch32:rbf-22
2 | k=23 [202602151455] Can we have orthogonal radial basis functions? Do they fare better com | WRITTEN ch32:rbf-23
2 | k=24 [202602151456] What do you mean by a trial space? Why are trial spaces not necessaril | WRITTEN ch32:rbf-24
2 | k=25 [202602151457] What does a minimal space mean? | WRITTEN ch32:rbf-25
2 | k=26 [202602151458] What does positive definiteness of an RBF mean? | WRITTEN ch32:rbf-26
2 | k=27 [202602151459] Why does positive definiteness and smoothness properties of an RBF dep | WRITTEN ch32:rbf-27
2 | k=28 [202602151500] Why is positive definitness important for the RBF? What if its not? | WRITTEN ch32:rbf-28
2 | k=29 [202602151501] What do you mean by smoothness class? | WRITTEN ch32:rbf-29
2 | k=30 [202602151502] What does isotropy changes induced by a change in two norm to \infty-n | WRITTEN ch32:rbf-30
2 | k=31 [202602151503] What does native space theory mean? | WRITTEN ch32:rbf-31
2 | k=32 [202602151504] Why does spectral accuracy degrade when we switch from 2-norm to \inft | WRITTEN ch32:rbf-32
2 | k=33 [202602151505] Is using a different norm rather than 2-norm the solution for Barba's  | WRITTEN ch32:rbf-33

No DUP found: grep of chapters/*.tex and notes/onenote/*.tex for radial basis / RBF / pseudospectral / collocation showed only Fourier collocation (ch32 20241103#14), Chebyshev collocation for stability problems (ch27) and the pseudo-spectral aliasing remark (ch13); k=1 is written as a more specific question (Runge, Bernstein ellipse, points per wavelength), k=5 as space-time collocation.
Items 1..33 all placed in ch32 (Measurement, Computation and Data-Driven Turbulence) so that they read as one block; the sister batch (k=34..66) should use the same chapter.
Unreadable: none. Caveats: variable-eps and anisotropy gains are best-of-scan; the Barba question is answered by a mechanism verified in a 1-D model, not by reproducing the paper; native-space/negative-type statements for l_inf in d>=3 deliberately not made.
