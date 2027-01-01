from patchlib import *
def f(t):
    t=rep(t,r'Cells of width $3\sigma_{\rm cell}$ ($N=4$)',r'Cells of width $3\sigma$ ($N=4$)')
    # 9.1
    t=intro(t,r'Assignment-9.1\#377',r'''
Plain-words picture. Two probes look at the same quantity $X$ (a signal of average power $P$) but each adds its own noise, $Y_1=X+Z_1$ and $Y_2=X+Z_2$. The noises have the same power $N$ but may be correlated with coefficient $\rho$: $\rho=1$ means the two noises are identical (for instance common vibration of the rig seen by both probes), $\rho=0$ means independent, $\rho=-1$ means exactly opposite. The \emph{capacity} is the largest mutual information $I(X;Y_1,Y_2)$ (how many bits per use the pair of readings carries about $X$, over all input laws of power at most $P$). For a single Gaussian-noise reading it is $\frac12\log_2(1+P/N)$ bits. Strategy: capacity is $h(\mathbf Y)-h(\mathbf Z)$, both entropies of Gaussian vectors, which depend on the determinants of the covariance matrices; or, more transparently, find the combination of the two readings that contains all the information about $X$ (a sufficient statistic).
''')
    t=outro(t,r'Assignment-9.1\#377',r'''
\begin{example}[Numbers for $P/N=3$]
Capacity $\frac12\log_2\big(1+\frac{6}{1+\rho}\big)$: $\rho=1$: $1.000$ bit (same as one probe); $\rho=0.5$: $1.161$; $\rho=0$: $1.404$; $\rho=-0.5$: $1.850$; $\rho\to-1$: unbounded (\cref{ch09:fig-looks}). Averaging two independent readings halves the noise power, which is exactly the $3$ dB step $\frac12\log_2(1+2\cdot3)$ versus $\frac12\log_2(1+3)$.
\end{example}
''')
    # 9.2
    t=intro(t,r'Assignment-9.2\#378',r'''
Plain-words picture. Here the noise is always positive and exponentially distributed (many small values, occasionally a large one), like the random delay of a packet in a queue or the random arrival time of a particle; the input $X\ge0$ is a quantity that the sender can choose, with an average (not peak) budget $\lambda$. A fluid-mechanics analogue is a passive scalar whose concentration can only be added. The quantity to find is the capacity $C=\max I(X;Y)$, with $I(X;Y)=h(Y)-h(Z)$ ($h$ is the differential entropy, defined as $-\int f\ln f$). Strategy: (1) bound $h(Y)$ by using the fact that among all non-negative densities with a given mean the exponential one has the largest entropy; (2) find an input law that makes $Y$ exactly exponential, so the bound is attained. To find that input we use \emph{characteristic functions} $\varphi(t)=\E\,\mathrm e^{\mathrm itX}$, the Fourier transform of the PDF, which turns the sum of independent variables into a product (like convolution turning into multiplication in the spectral domain).
''')
    t=outro(t,r'Assignment-9.2\#378',r'''
\begin{example}[Numbers]
Noise mean $\mu=1$ and input budget $\lambda=3$: $C=\log_2(1+3)=2$ bit per use. The optimal input is $X=0$ with probability $\frac14$ and otherwise an exponential variable with mean $4$ (average $\frac34\cdot4=3$, as required), and $Y=X+Z$ is then exponential with mean $4$, as the histogram in \cref{ch09:fig-expnoise} shows. For a budget $\lambda=0.1$ (noise ten times bigger than the signal) $C=\log_21.1=0.14$ bit.
\end{example}
''')
    # 9.3
    t=intro(t,r'Assignment-9.3\#379',r'''
Plain-words picture. The received signal is the transmitted $X$ multiplied by a random gain $V$ and corrupted by noise, $Y=XV+Z$: think of an optical beam whose intensity at the detector fluctuates because of atmospheric turbulence (scintillation), or an acoustic signal whose strength depends on a randomly varying path. $V$ is independent of what is sent. Mutual information $I(X;Y)$ measures how many bits the receiver learns about $X$ from $Y$, and $I(X;Y|V)$ is the same quantity when the receiver also knows $V$ (conditional mutual information, averaged over $V$). The claim is that knowing the gain can never hurt. A toy example shows why: let $X$ be a fair bit, $V\in\{0,1\}$ a fair coin and no noise, $Y=XV$. Without $V$: $H(Y)=h_b(\frac14)=0.811$, $H(Y|X)=\frac12$, so $I(X;Y)=0.311$ bit. With $V$ known, the receiver knows that $V=0$ gives a useless $Y=0$ and that $V=1$ gives $Y=X$: $I(X;Y|V)=\frac12\cdot1=0.5$ bit. The proof uses the chain rule for mutual information in two orders.
''')
    # 9.4
    t=intro(t,r'Assignment-9.4\#380',r'''
Plain-words picture. Two independent measurement channels with noise powers $\sigma_1^2\ge\sigma_2^2$ share a total power budget $2P$. Channel $i$ with power $P_i$ carries $\frac12\log_2(1+P_i/\sigma_i^2)$ bits per use, so the first watt on the quiet channel is worth more than the first watt on the noisy one. \emph{Water-filling}: picture a vessel whose floor has steps at heights $\sigma_1^2$ and $\sigma_2^2$; pour in water (power). The water goes first to the deepest section (quietest channel); only when the level reaches the step of the next section does that one start filling. The depth of the water in each section is the power given to that channel, and the final common level is $\nu$. The question asks for the budget at which the second channel switches on.
''')
    t=outro(t,r'Assignment-9.4\#380',r'''
\begin{example}[Numbers]
Take $\sigma_1^2=3$, $\sigma_2^2=1$; then $P^*=\frac12(3-1)=1$. For $P=0.5$ ($2P=1<2$): only channel 2, $C=\frac12\log_2(1+1)=0.5$ bit. For $P=2$ ($2P=4$): $\nu=\frac12(4+3+1)=4$, so $P_1=\nu-3=1$, $P_2=\nu-1=3$, and $C=\frac12\log_2\frac43+\frac12\log_24=0.2075+1=1.2075$ bit $=\log_2\frac{4}{\sqrt3}$. Putting all of $2P=4$ on channel 2 would give only $\frac12\log_25=1.161$ bit.
\end{example}
''')
    # 9.5
    t=intro(t,r'Assignment-9.5\#381',r'''
Plain-words picture. The same signal travels to the receiver along two paths (two ducts, two reflected rays); each path adds its own noise and the receiver can only measure the sum of the two path outputs. Each path carries amplitude $X$, so the summed signal has amplitude $2X$ and power $4P$, while the summed noise has power $\E(Z_1+Z_2)^2=\sigma^2+\sigma^2+2\rho\sigma^2=2\sigma^2(1+\rho)$. The channel is therefore a single scalar one with signal power $4P$ and noise power $2\sigma^2(1+\rho)$, and the capacity of such a channel is $\frac12\log_2(1+\text{signal power}/\text{noise power})$ bits per use.
''')
    t=outro(t,r'Assignment-9.5\#381',r'''
\begin{example}[Numbers for $P/\sigma^2=3$]
$\rho=0$: $\frac12\log_2(1+6)=1.404$ bit; $\rho=1$: $\frac12\log_24=1.000$ bit; $\rho=-0.5$: $\frac12\log_2(1+12)=1.850$ bit; $\rho=-1$: infinite. Compare the single-path value $1.000$: two paths with independent noise gain $0.404$ bit, i.e.\ $3$ dB of SNR.
\end{example}
''')
    # 9.6
    t=intro(t,r'Assignment-9.6\#382',r'''
Plain-words picture. This is water-filling again, but power on different channels costs different amounts: $\beta_i$ is the price per unit of power on channel $i$ (for example because the amplifier for channel 2 is half as efficient), and the total spend is limited to $\beta$. A unit of budget spent on channel $i$ buys only $1/\beta_i$ units of power there, so what matters is the \emph{cost-weighted noise level} $\beta_iN_i$: the cheapest, quietest channel is filled first, and the other joins when the common ``water level'' $\nu$ reaches its level $\beta_iN_i$.
''')
    # 9.7
    t=intro(t,r'Assignment-9.7\#383',r'''
Plain-words picture. Three signals are sent and three readings are returned with noise $Z=(Z_1,Z_2,Z_3)$ whose covariance matrix is $K$ (the table of $\E Z_iZ_j$). A zero eigenvalue of $K$ means that some linear combination of the noise components has \emph{zero variance}, i.e.\ is exactly zero. That is possible if the noise components are linearly dependent, e.g.\ if the third sensor's error is always the sum of the first two errors, like three sensors measuring quantities tied by an exact constraint. The corresponding combination of the readings is noise-free, so a real number sent through it arrives exactly, which carries infinitely many bits. The strategy is to check whether $K$ is singular, find the noise-free direction and use it.
''')
    t=outro(t,r'Assignment-9.7\#383',r'''
\begin{example}[Approaching the singular case]
If the noise-free direction is replaced by a tiny noise of variance $\varepsilon$, the capacity of that direction is $\frac12\log_2(1+P/\varepsilon)$. For $P=1$: $\varepsilon=10^{-2}$ gives $3.33$ bit, $10^{-6}$ gives $9.97$ bit, and every factor of $100$ in $\varepsilon$ adds $3.32$ bit, with no upper limit as $\varepsilon\to0$.
\end{example}
''')
    # 9.8
    t=intro(t,r'Assignment-9.8\#384',r'''
Plain-words picture. A source of sound or light moves away from the receiver, so the signal at time $i$ is attenuated by $1/i$ (power by $1/i^2$), while the noise level stays constant: the signal-to-noise ratio of symbol $i$ is $P_i/(i^2N)$. The constraint is on the average power over the block, so the sender may spend it unevenly, for instance most of it early. The \emph{capacity} $C$ is the largest rate $R$ (bits per symbol) for which the error probability can be made to vanish as the block length $n$ grows. Fano's inequality says that if the receiver decodes the message correctly with high probability then the information $I(W;Y^n)$ the outputs carry about the message $W$ must be at least about $nR$ bits. So it is enough to show that the total information the channel can ever carry, $\sum_i\frac12\log_2(1+P_i/i^2N)$, grows more slowly than $n$.
''')
    t=outro(t,r'Assignment-9.8\#384',r'''
\begin{example}[Numbers for $P=N=1$, $n=1000$]
Uniform power ($P_i=1$): the total information is $\sum_{i\le1000}\frac12\log_2(1+i^{-2})=0.938$ bit, no more than it would be for $n\to\infty$, so the rate is $0.0009$ bit per symbol. Burst strategy (all the energy $nP=1000$ in symbol 1): $\frac12\log_2(1001)=4.98$ bit in total, a rate of $0.005$ bit per symbol. Both are tiny, and the first falls like $1/n$, the second like $\log n/n$.
\end{example}
''')
    # 9.9
    t=intro(t,r'Assignment-9.9\#385',r'''
Plain-words picture. The noise is a mixture: with probability $0.1$ the reading is perfect ($Z=0$), and with probability $0.9$ it is Gaussian with variance $N$. Because the Gaussian part is a continuous variable it hits any given exact value with probability $0$, so a reading that lands exactly on one of the points the sender chose can only be a perfect reading. The receiver can therefore tell which readings are noise-free and trust those completely (\cref{ch09:fig-atom}); a noise-free real number carries unbounded information, hence unbounded capacity. This is like a sensor that sometimes returns its exact value and flags it by landing on a grid.
\begin{figure}[htbp]\centering\includegraphics[width=0.7\textwidth]{ch09_atom}
\caption{Histogram of the received value $Y=X+Z$ (bin width $0.01$, $10^6$ samples) when $X$ is uniform on five points $-1,-0.5,0,0.5,1$ (red dotted lines) and $Z$ is zero with probability $0.1$, otherwise Gaussian with standard deviation $0.3$. The Gaussian parts form a smooth, overlapping bump; the noise-free readings pile up as narrow spikes exactly at the five points, where each spike carries probability $0.1/5=0.02$ per point.}\label{ch09:fig-atom}
\end{figure}
''')
    t=outro(t,r'Assignment-9.9\#385',r'''
\begin{example}[Numbers]
With $M=1024$ points the guaranteed information is at least $0.1\log_21024=1$ bit per use, with $M=2^{20}$ it is $2$ bit, and so on without limit. With repetition, the probability that all $n$ transmissions were noisy is $0.9^n$: $0.9^{20}=0.12$, $0.9^{50}=0.0052$, $0.9^{100}=2.7\times10^{-5}$.
\end{example}
''')
    # 9.10
    t=intro(t,r'Assignment-9.10\#386',r'''
Plain-words picture. A binary input $X\in\{0,1\}$ ($1$ with probability $p$) is read through noise that is uniformly distributed over $[0,a]$ with $a>1$ (like a quantised reading with a uniform, bounded error). The output $Y=X+Z$ then lies in $[0,a+1]$. A value of $y$ below $1$ can only come from $X=0$ and a value above $a$ can only come from $X=1$; in the middle strip $[1,a]$ both inputs are possible with the same likelihood, so the observation says nothing there. We compute the mutual information in two equivalent ways, $I=H(X)-H(X|Y)$ (what is left of the input uncertainty after seeing $Y$) and $I=h(Y)-h(Y|X)$ (output spread minus noise spread), then maximise over $p$.
''')
    t=outro(t,r'Assignment-9.10\#386',r'''
\begin{example}[Numbers]
$a=2$: half of the outputs fall in the ambiguous strip $[1,2]$, so the channel acts as a binary erasure channel that erases half of the readings and $C=\frac12$ bit (at $p=\frac12$). For $a=1.5$, $C=\frac1{1.5}=0.667$ bit; for $a=4$, $C=0.25$ bit. E.g.\ with $a=2$ a reading $y=0.4$ means $X=0$, $y=2.6$ means $X=1$ and $y=1.4$ tells nothing.
\end{example}
''')
    return t
edit(f)
