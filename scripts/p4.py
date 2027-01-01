from patchlib import *
def f(t):
    # 10.1
    t=intro(t,r'Assignment-10.1\#387',r'''
Plain-words picture. Lossy compression: a source (say, a quantised velocity probe signal with a finite set of possible values) is to be described with as few bits per sample as possible, if the reconstruction $\hat X$ is allowed to differ from $X$ on average by an amount $\E d(X,\hat X)\le D$, where $d$ is a distortion measure (squared error for velocities; Hamming, i.e.\ $0$ if equal and $1$ if different, for labels). $R(D)$ is the smallest number of bits per sample that suffices; mathematically it is the smallest mutual information $I(X;\hat X)$ (the number of bits $\hat X$ carries about $X$) over all random mappings $X\to\hat X$ that meet the distortion budget. It is nonincreasing (a looser budget can only help) and convex (the curve lies below the chord joining any two of its points). The claim: it decreases \emph{strictly} until it reaches $0$, so a tolerance of extra distortion always saves bits, until no bits are needed at all. Strategy: find the distortion $D^*$ at which $R$ first reaches zero, then show that a flat piece before $D^*$ would contradict convexity.
''')
    t=outro(t,r'Assignment-10.1\#387',r'''
\begin{example}[Fair coin, Hamming distortion]
Here $R(D)=1-h_b(D)$ for $D\le\frac12$ and $D^*=\frac12$ (always guess $0$, wrong half the time). Values: $R(0)=1$, $R(0.11)=0.500$, $R(0.25)=0.189$, $R(0.5)=0$: strictly decreasing. Allowing $11\%$ of the bits to be wrong saves half of the bits.
\end{example}
''')
    # 10.2
    t=intro(t,r'Assignment-10.2\#388',r'''
Plain-words picture. A \emph{test channel} is a (possibly random) rule $P_{Y|X}$ that turns each source value $x$ into a reproduction $y$ (it is a thought device that describes the compression, not a physical channel). Each such rule has an expected distortion $\E d(X,Y)$ and costs $I(X;Y)$ bits per sample (mutual information is the number of bits $Y$ carries about $X$). $S(D)$ is the smallest cost within a distortion budget $D$. Monotonicity is obvious (a bigger budget allows more rules). Convexity means: if you can reach $(D_1,S_1)$ and $(D_2,S_2)$, then mixing the two rules (use rule 1 with probability $\lambda$, rule 2 with probability $1-\lambda$) reaches distortion $\lambda D_1+(1-\lambda)D_2$ at a cost that is no more than $\lambda S_1+(1-\lambda)S_2$. Strategy: show that the distortion is linear in the rule but the cost is convex in the rule.
''')
    t=outro(t,r'Assignment-10.2\#388',r'''
\begin{example}[Fair coin, Hamming distortion]
Points $(D,R)=(0,1)$ (describe every bit) and $(\frac12,0)$ (describe nothing) can be mixed: time-sharing at $D=0.11$ would cost $1-2(0.11)=0.78$ bit, but the best test channel reaches $D=0.11$ with only $1-h_b(0.11)=0.50$ bit. The true curve lies well below the chord, as convexity says it must.
\end{example}
''')
    # 10.3
    t=intro(t,r'Assignment-10.3\#389',r'''
Plain-words picture. A scalar quantiser stores one velocity sample at a time using $1$ bit: it only records whether $X>0$ or $X<0$, and reconstructs the value as $+a$ or $-a$. The distortion is the mean squared error $\E(X-\hat X)^2$. Two conditions fix the best quantiser: each reconstruction level should be the mean (centroid) of the values mapped to it, and the decision threshold should lie midway between levels (the nearest-level rule). By symmetry the threshold is $0$ and the levels are $\pm a$; we choose $a$ to minimise the error. For comparison, information theory gives the best possible performance of \emph{any} scheme at $R$ bits per sample, for a Gaussian source of variance $\sigma^2$ and squared error: $D(R)=\sigma^2 2^{-2R}$ (each extra bit divides the mean square error by $4$, i.e.\ gains $6.02$ dB).
''')
    t=outro(t,r'Assignment-10.3\#389',r'''
\begin{example}[Individual samples]
$\sigma=1$, levels $\pm0.798$: the sample $x=1.0$ is stored as $0.798$ (error $0.20$), $x=0.1$ as $0.798$ (error $0.70$), $x=-2.0$ as $-0.798$ (error $1.20$). The mean square error over the whole distribution is $0.3634$, against $0.25$ for the ideal vector quantiser.
\end{example}
''')
    # 10.4
    t=intro(t,r'Assignment-10.4\#390',r'''
Plain-words picture. We want $L$ representative values for a variable with PDF $f_X$ so that replacing each sample by its nearest representative gives the smallest mean square error. The algorithm alternates two simple steps, each of which cannot make the error worse: (1) with the representatives fixed, assign every $x$ to its nearest representative, which splits the line into intervals separated at midpoints; (2) with the intervals fixed, move each representative to the centre of mass of the probability in its interval (the mean of $X$ conditioned on lying in the interval, the centroid), since the mean minimises squared error. It is the same as the $k$-means clustering algorithm, with the PDF replacing a data cloud. \Cref{ch09:fig-quant} (middle) shows it converging.
''')
    t=outro(t,r'Assignment-10.4\#390',r'''
\begin{example}[Two levels, bad start]
$X\sim N(0,1)$, $L=2$, start at $\mu=(-0.5,\,2)$. Midpoint $0.75$, error $0.594$. New centroids: $E[X|X<0.75]=-0.389$, $E[X|X>0.75]=1.329$, midpoint $0.47$, error $0.439$. Next: $(-0.525,1.119)$, error $0.395$; then $0.376,0.369,0.365,\dots\to0.3634$, the symmetric solution $\pm0.798$ of Assignment 10.3. The error decreases at every step.
\end{example}
''')
    # 10.5
    t=intro(t,r'Assignment-10.5\#391',r'''
Plain-words picture. The inequality is a bookkeeping tool of random coding: if each of $m$ independent random codewords has probability $xy$ of falling inside a bad set, the probability that none of them does is $(1-xy)^m$. The bound says this ``none'' probability is at most the sum of two simple terms. The proof has two steps: first replace $(1-u)^m$ by the exponential $\mathrm e^{-mu}$, which is always larger because $1-u\le\mathrm e^{-u}$; then show the resulting exponential expression is at most $1-y+\mathrm e^{-mx}$ by a concavity argument on $[0,1]$ (\cref{ch09:fig-ineq}).
\begin{figure}[htbp]\centering\includegraphics[width=0.62\textwidth]{ch09_ineq}
\caption{Left-hand side $(1-xy)^m$ (solid) and right-hand side $1-y+\mathrm e^{-mx}$ (dashed) as functions of $y\in[0,1]$ for $m=10$ and $x=0.1$ (red), $0.3$ (blue), $0.6$ (black). The dashed curve is above the solid one everywhere; the two touch only in the limit of the ends where the inequality is tight (at $y=1$ the gap is $\mathrm e^{-mx}-(1-x)^m$).}\label{ch09:fig-ineq}
\end{figure}
''')
    t=outro(t,r'Assignment-10.5\#391',r'''
\begin{example}[Numbers]
$m=10$, $x=0.3$, $y=0.5$: left side $(1-0.15)^{10}=0.197$; right side $1-0.5+\mathrm e^{-3}=0.550$. At $y=1$: $(0.7)^{10}=0.0282\le\mathrm e^{-3}=0.0498$.
\end{example}
''')
    # 10.6
    t=intro(t,r'Assignment-10.6\#392',r'''
Plain-words picture. A fair-coin source is compressed to a reproduction, but errors are not symmetric: calling a $1$ a $0$ costs $1$ unit, calling a $0$ a $1$ is forbidden (infinite cost), like a safety sensor that may miss an alarm (a $1$ read as $0$ is a tolerated error) but is not allowed to raise a false alarm. Since the expected distortion has to be finite, a $0$ must always be reproduced as $0$, so only $1\to0$ errors with some probability $q$ can occur; this is a Z-channel (every $0$ survives, a $1$ is lost with probability $q$) and the mutual information of this \emph{test channel} (a thought-device describing a compression scheme) is the rate. Using the largest permitted $q$ (a larger $q$ means fewer bits) gives the optimum. The rate counts how many bits per sample the receiver needs to know about $X$.
''')
    # 10.7
    t=intro(t,r'Assignment-10.7\#393',r'''
Plain-words picture. Same set-up with a general asymmetric cost: reading a $0$ as $1$ costs $a$, reading a $1$ as $0$ costs $b$. A test channel is specified by the two error probabilities $p_{01},p_{10}$. We just need two formulas: the average cost (probability-weighted costs) and the mutual information $I(X;\hat X)=H(\hat X)-H(\hat X|X)$, where $H(\hat X)$ is the entropy of the reproduction and $H(\hat X|X)$ the entropy that remains once the source value is known.
''')
    t=outro(t,r'Assignment-10.7\#393',r'''
\begin{example}[Costs and rate]
$a=1$, $b=2$, $p_{01}=0.2$, $p_{10}=0.1$: $D=\frac12\cdot1\cdot0.2+\frac12\cdot2\cdot0.1=0.2$, and $I=0.397$ bit per sample; with $a=b=1$ and $p_{01}=p_{10}=0.11$ one gets the symmetric point $D=0.11$, $I=1-h_b(0.11)=0.50$ bit.
\end{example}
''')
    # 10.8
    t=intro(t,r'Assignment-10.8\#394',r'''
Plain-words picture. The source is a uniform symbol from an alphabet of $m$ equally likely letters (for DNA, $m=4$), and we only care about the fraction of letters that are wrong (Hamming distortion). Two steps: a lower bound valid for any scheme from Fano's inequality (if the fraction of errors is $D$, the leftover uncertainty about $X$ given $\hat X$ is at most the entropy $h_b(D)+D\log(m-1)$ of ``whether an error occurred and, if so, which of the other letters'') and a scheme that meets it (a backward channel that is symmetric among wrong letters). The rate is the source entropy $\log_2m$ minus this leftover uncertainty.
''')
    t=outro(t,r'Assignment-10.8\#394',r'''
\begin{example}[DNA]
$m=4$ letters: lossless coding needs $\log_24=2$ bits per base. Accepting that $10\%$ of the bases are wrong reduces this to $R=2-h_b(0.1)-0.1\log_23=2-0.469-0.158=1.373$ bit; $D=0.3$ gives $0.643$ bit; and $D=0.75$ (pure guessing) gives $0$.
\end{example}
''')
    # 10.9
    t=intro(t,r'Assignment-10.9\#395',r'''
Plain-words picture. The reproduction may say ``erased'' (symbol $\mathrm e$) at cost $1$, but a wrong $0\leftrightarrow1$ is forbidden. So each symbol is either reproduced exactly or flagged as unknown, and the distortion $D$ is simply the fraction of symbols erased; the rate is the information the receiver still receives about the unerased ones. The compressor can choose which symbols to erase depending on their value; this freedom is limited by the requirement that no more than all symbols of a given type can be erased. The result is the compression analogue of the erasure channel.
''')
    t=outro(t,r'Assignment-10.9\#395',r'''
\begin{example}[Numbers]
$p=0.5$: $R(D)=1-D$, so $D=0.25$ costs $0.75$ bit. $p=0.2$ ($h_b(0.2)=0.722$ bit, $2p_{\min}=0.4$): $R(0.4)=0.722-0.4=0.322$ bit, $R(0.7)=0.722-0.7\,h_b(0.2/0.7)=0.118$ bit, $R(1)=0$.
\end{example}
''')
    # 10.10
    t=intro(t,r'Assignment-10.10\#396',r'''
Plain-words picture. For a positive random variable $X$ one can compute its mean under the law $P$ and take the logarithm, $\log\E_PX$; the statement says that this equals the maximum, over all other probability laws $Q$, of ``the average log of $X$ under $Q$ minus a penalty for moving the probability from $P$ to $Q$'', where the penalty is the relative entropy $D(Q\|P)=\E_Q\log(q/p)\ge0$ (the information-theoretic distance from $Q$ to $P$). It is like the principle of least free energy: the system trades energy against entropy, and the winner is a tilted version of $P$. \Cref{ch09:fig-gibbs} shows the objective for a two-level system.
\begin{figure}[htbp]\centering\includegraphics[width=0.62\textwidth]{ch09_gibbs}
\caption{Gibbs variational principle for a two-level system with energies $0$ and $1$, $P$ uniform and $X=\mathrm e^{-\beta U}$: the objective $\E_Q\ln X-D(Q\|P)$ as a function of the probability $q$ of the upper level, for $\beta=0.5,1,2$. The maximum (dots) is at the Boltzmann value $q^*=\mathrm e^{-\beta}/(1+\mathrm e^{-\beta})$ and equals $\ln\E_PX=\ln\frac{1+\mathrm e^{-\beta}}{2}$.}\label{ch09:fig-gibbs}
\end{figure}
''')
    t=outro(t,r'Assignment-10.10\#396',r'''
\begin{example}[Two-level system]
$\beta=1$, energies $0$ and $1$, $P$ uniform: $\E_PX=\frac{1+\mathrm e^{-1}}2=0.684$, so $\ln\E_PX=-0.380$. The maximiser is $Q^*=(0.731,0.269)$, the Boltzmann distribution. For comparison, $Q=P$ gives $\E_Q\ln X-0=-0.5<-0.380$.
\end{example}
''')
    return t
edit(f)
