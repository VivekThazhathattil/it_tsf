from patchlib import *
def f(t):
    # ---- 8.1
    t=intro(t,r'Assignment-8.1\#367',r'''
Plain-words picture. A probe records a turbulent velocity fluctuation $u'$ whose probability density function (PDF) is $f$. The \emph{differential entropy} $h=-\E\log_2f(X)$ is the average of $-\log_2f$, i.e.\ of ``how surprising a sample is, measured by how small its density is''. It differs from the entropy of a discrete variable in one respect: $f$ has units (probability per m/s), so $h$ depends on the units. For a Gaussian of standard deviation $\sigma$, $h=\log_2(\sigma\sqrt{2\pi\mathrm e})$; for $\sigma=0.5$ m/s this is $1.047$ bit, for the same signal in cm/s ($\sigma=50$) it is $7.691$ bit (the difference $\log_250$ is just the unit change). Only differences of $h$, and the combination $2^h$ as an ``effective width'', are meaningful.
For $n$ independent samples the joint density is the product $f(x^n)=\prod f(x_i)$. The \emph{typical set} $A_\delta^{(n)}$ collects the sample vectors whose density is close to $2^{-nh}$, i.e.\ for which the per-sample surprise $-\frac1n\log f(x^n)$ is within $\delta$ of $h$. The claim is that this set (a) has probability close to $1$, (b) has volume at most $2^{n(h+\delta)}$ and (c) volume at least $(1-\epsilon)2^{n(h-\delta)}$. So $n$ samples effectively live in a region of volume about $2^{nh}$, the continuous version of ``about $2^{nH}$ typical sequences''. Strategy: (a) is the law of large numbers; (b) and (c) follow by integrating the density over the set and using the upper and lower bounds on $f$ that define it (\cref{ch09:fig-caep}).
\begin{figure}[htbp]\centering\includegraphics[width=0.62\textwidth]{ch09_caep}
\caption{Histograms over $20000$ trials of the per-sample surprise $-\frac1n\log_2f(X^n)$ for samples drawn from $N(0,1)$, for $n=1,10,100,1000$. The vertical line is $h=\frac12\log_2(2\pi\mathrm e)=2.047$ bit. As $n$ grows the histogram collapses onto $h$: almost every long sample vector is typical.}\label{ch09:fig-caep}
\end{figure}
''')
    t=rep(t,r'\textbf{Setting.} $h=h(X)',r'$h=h(X)')
    t=outro(t,r'Assignment-8.1\#367',r'''
\begin{example}[Size of the typical set]
For $N(0,\sigma^2)$ with $\sigma=1$ and $n=100$ the typical set has volume $\approx2^{100\cdot2.047}=2^{204.7}$. The cube $[-3\sigma,3\sigma]^{100}$ that contains nearly all samples coordinate by coordinate has volume $6^{100}=2^{258.5}$, so the typical set fills only a fraction $2^{-53.8}$ of it: in high dimension the probability sits in a thin shell, not spread through the cube.
\end{example}
''')
    # ---- 8.2
    t=intro(t,r'Assignment-8.2\#368',r'''
Plain-words picture. The differential entropy $h(X)=-\int f\ln f=\E[-\ln f(X)]$ of a continuous variable is the mean of $-\ln f$ and is measured in nats when $\ln$ is used (divide by $\ln2$ for bits). It plays the role of the logarithm of an ``effective width'' of the PDF: $\mathrm e^{h}$ is roughly the range over which the variable is spread. The recipe in all three parts is the same: write $-\ln f$ explicitly, which for these densities is a constant plus a multiple of $x$, $|x|$ or $(x-\mu)^2$, and take the expectation using the known mean or variance. A fluid example: $u'$ in the log-layer is approximately Gaussian, while the PDF of a passive scalar or of dissipation is closer to exponential; their widths and shapes enter $h$ differently.
''')
    t=outro(t,r'Assignment-8.2\#368',r'''
\begin{example}[Numbers]
$\lambda=1$: exponential $h=1$ nat $(1.443$ bit), Laplace $h=1+\ln2=1.693$ nat. Sum of independent $N(0,3^2)$ and $N(0,4^2)$ fluctuations: $X\sim N(0,5^2)$ since $9+16=25$, $h=\frac12\ln(2\pi\mathrm e\cdot25)=3.028$ nat, larger than either $h(X_1)=2.112$ or $h(X_2)=2.305$ nat: adding independent fluctuation makes the signal more uncertain.
\end{example}
''')
    # ---- 8.3
    t=intro(t,r'Assignment-8.3\#369',r'''
Plain-words picture. The \emph{mutual information} $I(X;Z)=h(X)+h(Z)-h(X,Z)$ is the amount of information, in bits, that observing one variable gives about the other (it is zero for independent variables and grows with how strongly they are tied together). A \emph{Markov chain} $X\to Y\to Z$ means that $Z$ depends on $X$ only through $Y$: like a velocity signal measured at three successive stations downstream, each station sees the previous one plus fresh noise. For jointly Gaussian variables, everything depends only on the correlation coefficients, so the problem reduces to (1) finding the correlation between the two ends of the chain and (2) using the closed form of $I$ for a Gaussian pair, $I=-\frac12\log_2(1-\rho^2)$. This formula is plausible: for $\rho=0$ it gives $0$, and as $\rho\to1$ the variables are copies of each other and the information diverges (a continuous variable carries unlimited information).
''')
    t=outro(t,r'Assignment-8.3\#369',r'''
\begin{figure}[htbp]\centering\includegraphics[width=0.62\textwidth]{ch09_gmarkov}
\caption{Information that a Gaussian Markov (Ornstein--Uhlenbeck) velocity signal with correlation time $T$ carries about its own future after a lag $\tau$ (logarithmic vertical axis). Solid: $-\frac12\log_2(1-\mathrm e^{-2\tau/T})$; dashed: its large-lag asymptote $\mathrm e^{-2\tau/T}/(2\ln2)$; dots: estimates from $10^6$ simulated samples binned into a $60\times60$ histogram. The information dies out like $\mathrm e^{-2\tau/T}$ at large lag and grows without bound as $\tau\to0$.}\label{ch09:fig-gmarkov}
\end{figure}
\begin{example}[Numbers]
With $\rho_1=\rho_2=0.9$: $I(X;Y)=-\frac12\log_2(1-0.81)=1.198$ bit, while $I(X;Z)=-\frac12\log_2(1-0.81^2)=0.770$ bit; with three stations the information has dropped by $36\%$. For the velocity signal of \cref{ch09:fig-gmarkov}: $\tau=T$ gives $0.105$ bit, $\tau=2T$ gives $0.013$ bit.
\end{example}
''')
    t=rep(t,r'''the information a velocity sample carries about the future decays, at large lag, like $\mathrm e^{-2\tau/T}$ (twice as fast as the correlation), and diverges logarithmically as $\tau\to0$.
\end{qa}''','''the information a velocity sample carries about the future decays, at large lag, like $\\mathrm e^{-2\\tau/T}$ (twice as fast as the correlation), and diverges logarithmically as $\\tau\\to0$ (\\cref{ch09:fig-gmarkov} below).
\\end{qa}''') if False else t
    # ---- 8.4
    t=intro(t,r'Assignment-8.4\#370',r'''
Plain-words picture. The typical set of the previous problem is a region of $\R^n$; its \emph{shape} depends on the density. For a Gaussian, $-\ln f$ is $\frac12\sum x_i^2$ plus a constant, so the condition ``$-\frac1n\ln f\approx h$'' says that the sum of squares is almost fixed: samples lie on a thin spherical shell $|x|\approx\sqrt n\,\sigma$, like the surface of a sphere of fixed turbulent kinetic energy in the space of $n$ velocity samples. Here the density is $c\,\mathrm e^{-x^4}$, so $-\ln f$ involves $\sum x_i^4$, and the shell is built from the surfaces $\sum x_i^4=\text{const}$ (rounded cubes) instead of spheres. Strategy: compute $h$ and the typical value of $x^4$, then read the shape off $-\frac1n\ln f(x^n)$.
''')
    t=outro(t,r'Assignment-8.4\#370',r'''
\begin{example}[High-dimensional surprise]
For $n=100$ the shell is $\sum_ix_i^4\approx25$, i.e.\ $\|x\|_4\approx(25)^{1/4}=2.24$; a typical sample vector has individual components of order $\E|X|\approx0.5$--$0.6$, so its $\ell_2$ length is about $\sqrt{100\,\E X^2}\approx5.5$, nowhere near the mode at the origin, yet the density is highest there. This is the same effect as the Maxwellian velocity vector of $10^{23}$ molecules: individually probable, collectively always far from zero total speed.
\end{example}
''')
    # ---- 8.5
    t=intro(t,r'Assignment-8.5\#371',r'''
Plain-words picture. For continuous variables (velocity, pressure) the mutual information $I(X;Y)$ is defined through finite-precision versions: cut the range of $X$ into cells (a partition $\mathcal P$), cut the range of $Y$ into cells ($\mathcal Q$), record only which cell each variable is in, and compute the ordinary discrete mutual information. $I(X;Y)$ is the largest value obtainable this way. The claim is the natural one that refining the cells (a finer analogue-to-digital converter) can only reveal more, never less. Strategy: show that applying any function to a variable cannot increase its mutual information with anything else, then regard ``coarser cell'' as ``function of the finer cell''. \Cref{ch09:fig-quantmi} shows the effect for a correlated Gaussian pair.
\begin{figure}[htbp]\centering\includegraphics[width=0.62\textwidth]{ch09_quantmi}
\caption{Discrete mutual information of a bivariate Gaussian pair ($\rho=0.8$) quantised into $N\times N$ equal cells on $[-6,6]^2$, as $N$ doubles from $2$ to $512$ (each step refines the previous partition). The information never decreases and converges to the continuous value $-\frac12\log_2(1-\rho^2)=0.737$ bit (dashed).}\label{ch09:fig-quantmi}
\end{figure}
''')
    t=outro(t,r'Assignment-8.5\#371',r'''
\begin{example}[Sign quantiser]
Keep only the signs of two Gaussian signals with correlation $\rho=0.8$. They agree with probability $\frac12+\frac1\pi\arcsin0.8=0.795$, so the sign pair is a binary symmetric channel with flip probability $0.205$ and $I=1-h_b(0.205)=0.269$ bit (the first point of \cref{ch09:fig-quantmi}). Keeping $4\times4$ cells raises this to $0.27$--$0.44$ bit, and so on up to $0.737$ bit: the coarse-grained signal can never exceed the full one.
\end{example}
''')
    # ---- 8.6
    t=intro(t,r'Assignment-8.6\#372',r'''
Plain-words picture. In an additive noise channel the receiver sees $Y=X+Z$: a signal $X$ of power (mean square) $P$ plus independent noise $Z$ of power $\sigma^2$, like a hot-wire signal contaminated by electronic noise. The \emph{signal-to-noise ratio} is $\mathsf{snr}=P/\sigma^2$, and when both $X$ and $Z$ are Gaussian the mutual information between input and output is $\frac12\log_2(1+\mathsf{snr})$ bits per sample. The problem asks two questions: if the noise is Gaussian, can another input law do better than a Gaussian one (first inequality, no), and if the input is Gaussian, can another noise law be more harmful than Gaussian noise (second inequality, no). The proof tool is the fact that, for a fixed variance, a Gaussian has the largest differential entropy of all densities. \Cref{ch09:fig-saddle} confirms both numerically.
\begin{figure}[htbp]\centering\includegraphics[width=0.62\textwidth]{ch09_saddle}
\caption{Mutual information $I(X;X+Z)$ against SNR (all signals and noises have the same variances). Black solid: Gaussian input, Gaussian noise, $\frac12\log_2(1+\mathsf{snr})$. Dashed red and dash-dotted blue: Gaussian input with uniform and with Laplace noise of equal variance, both above the black curve (second inequality). Dotted green: binary input $\pm\sqrt P$ with Gaussian noise, below the black curve and saturating at $1$ bit (first inequality).}\label{ch09:fig-saddle}
\end{figure}
''')
    t=outro(t,r'Assignment-8.6\#372',r'''
\begin{example}[Numbers at 10 dB]
For $P/\sigma^2=10$ the Gaussian--Gaussian value is $\frac12\log_2(11)=1.73$ bit. With the same input and uniform noise of equal variance one gets $1.98$ bit, with Laplace noise $1.83$ bit (both above $1.73$); with Gaussian noise and a binary $\pm\sqrt P$ input only $0.997$ bit (below $1.73$). At $0$ dB the Gaussian value is $0.5$ bit against $0.486$ bit for the binary input.
\end{example}
''')
    # ---- 8.7
    t=intro(t,r'Assignment-8.7\#373',r'''
Plain-words picture. A discrete memoryless channel $W$ gives, for each input letter $x$, a probability distribution $W(\cdot|x)$ over output letters. The \emph{relative entropy} (Kullback--Leibler divergence) $D(p\|q)=\sum_yp(y)\log\frac{p(y)}{q(y)}\ge0$ measures how different the distribution $p$ is from $q$, and is zero only if they agree; $D(W\|Q|P_X)$ is its average over the input law $P_X$. The capacity-achieving input $P_X^*$ produces an output distribution $P_Y^*$. The statement is a saddle-point property: against $P_Y^*$, no input letter looks ``more distinguishable'' than average, and against $P_X^*$, no other reference output law does better than $P_Y^*$. Strategy for each inequality: the right one by an exact identity (compensation identity), the left one by optimality conditions (if a letter had $D>C$, adding weight on it would increase the mutual information).
''')
    t=outro(t,r'Assignment-8.7\#373',r'''
\begin{example}[Z-channel with $\epsilon=\frac12$]
Rows of $W$: input $0\mapsto(1,0)$, input $1\mapsto(\frac12,\frac12)$. The capacity-achieving input is $P_X^*=(0.6,0.4)$ (see Assignment 7.10), giving $P_Y^*=(0.8,0.2)$ and $C=\log_21.25=0.3219$ bit. Then $D(W(\cdot|0)\|P_Y^*)=\log_2\frac1{0.8}=0.3219$ and $D(W(\cdot|1)\|P_Y^*)=\frac12\log_2\frac{0.5}{0.8}+\frac12\log_2\frac{0.5}{0.2}=0.3219$: both letters are used and both equal $C$ (the KKT conditions). If we instead compare against the wrong reference $Q=(\frac12,\frac12)$ we get $D(W(\cdot|0)\|Q)=1$ and $D(W(\cdot|1)\|Q)=0$, whose average under $P_X^*$ is $0.6\ge0.3219=C$, as the second inequality demands.
\end{example}
''')
    # ---- 8.8
    t=rep(t,r'\textbf{Answer: the Gaussian $p(v)=\dfrac1{\sqrt{2\pi\sigma^2}}\mathrm e^{-v^2/2\sigma^2}$,}',r'\textbf{The Gaussian $p(v)=\dfrac1{\sqrt{2\pi\sigma^2}}\mathrm e^{-v^2/2\sigma^2}$ maximises the entropy,}')
    t=intro(t,r'Assignment-8.8\#374',r'''
Plain-words picture. Among all velocity PDFs that are consistent with what we know (here only the mean kinetic energy per particle), which is the ``least biased'' one, the one that assumes nothing else? Information theory answers: the one with the largest differential entropy $h=-\int p\ln p\,\dd v$, because $h$ measures how spread out and non-committal the density is. Two proofs are given. The first uses the non-negativity of the relative entropy $D(p\|g)=\int p\ln(p/g)\ge0$, which measures the ``distance'' from $p$ to the Gaussian $g$. The second treats the problem like a constrained optimisation with Lagrange multipliers, as in a variational problem in mechanics, and produces the Boltzmann factor $\mathrm e^{-\text{energy}/k_BT}$ directly.
''')
    t=outro(t,r'Assignment-8.8\#374',r'''
\begin{example}[Numbers]
Nitrogen molecules ($m=4.65\times10^{-26}$ kg) at $T=300$ K have $\sigma=\sqrt{k_BT/m}=298$ m/s in each direction, with $h=\ln(\sigma\sqrt{2\pi\mathrm e})=\ln(298\cdot4.13)=7.12$ nat in these units. A unit-variance uniform law has $h=1.242$ nat and a unit-variance Laplace law $1.347$ nat, both below the Gaussian $1.419$ nat (\cref{ch09:fig-maxent}).
\end{example}
''')
    # ---- 8.9
    t=intro(t,r'Assignment-8.9\#375',r'''
Plain-words picture. A code is a list of $M$ random patterns (codewords); one is sent and the receiver, who sees only a noisy output $y$, must decide which. The function $f(x,y)$ is a ``score'' of how well pattern $x$ matches the observation $y$, normalised so that a \emph{random} pattern has average score $1$ against any $y$ (that is the condition $\E f(X,y)=1$). The event $A_i$ is that wrong pattern $i$ scores above a threshold $\beta$ by pure chance. The claim: the probability that \emph{any} of the $M-1$ wrong patterns scores above $\beta$ is at most about $M/\beta$. Two standard tools do all the work: Markov's inequality (a non-negative variable with mean $1$ exceeds $\beta$ with probability at most $1/\beta$) and the union bound (the probability that at least one of several events occurs is at most the sum of their probabilities).
''')
    t=outro(t,r'Assignment-8.9\#375',r'''
\begin{example}[Numbers]
A code with $M=1000$ codewords and threshold $\beta=10^5$: a given wrong codeword scores above $\beta$ with probability at most $10^{-5}$, and the chance that any of the $999$ does is at most $0.0099\le0.01$. For long blocks the score $f=2^{i(x;y)}$ of the right codeword is about $2^{nI}$, so choosing $\beta=M/\epsilon$ works as long as $\log_2M<nI-\log_2(1/\epsilon)$-ish: the number of messages must stay below $2^{nI}$.
\end{example}
''')
    # ---- 8.10
    t=intro(t,r'Assignment-8.10\#376',r'''
Plain-words picture. A radio link (or a telemetry channel from a probe) has three physical resources: bandwidth $W$ in Hz, average received power $\bar P$ in watts, and a background noise level $N_0/2$ per Hz (white noise). The Shannon formula for the capacity, the highest rate in bit/s at which errors can be made arbitrarily rare, is $C=W\log_2(1+\bar P/N_0W)$, where $N_0W$ is the noise power in the band. The questions concern the energy cost of a bit: $E_b=\bar P/R$ joules per bit. Writing $\eta=R/W$ for the spectral efficiency (bits per second per hertz of bandwidth), the condition $R<C$ becomes a bound on $E_b/N_0$ that depends only on $\eta$. This is like asking, for a heat exchanger, how little energy per kilogram you need if you are willing to use arbitrarily large surface area.
''')
    t=outro(t,r'Assignment-8.10\#376',r'''
\begin{example}[Numbers]
With $\bar P/N_0=10^6$ Hz the capacity is $C=1.00$ Mbit/s for $W=1$ MHz, $1.375$ Mbit/s for $W=10$ MHz, $1.436$ Mbit/s for $100$ MHz, and tends to $\bar P/(N_0\ln2)=1.443$ Mbit/s: a hundred-fold bandwidth increase from $1$ to $100$ MHz buys only $44\%$ more rate. In dB, $E_b/N_0$ must exceed $-1.58$ dB at $\eta=0.01$, $-1.44$ dB at $0.1$, $-0.82$ dB at $0.5$, $0$ dB at $1$, $1.76$ dB at $2$ and $5.74$ dB at $4$.
\end{example}
''')
    return t
edit(f)
