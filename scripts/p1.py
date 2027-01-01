from patchlib import *
def f(t):
    # ---- 7.3
    t=intro(t,r'Assignment-7.3\#359',r'''
Plain-words picture. A \emph{channel} is any noisy link from a sender to a receiver, for instance a turbulent pipe section that corrupts the velocity pattern you imprint at the inlet before you read it at the outlet. Two numbers decide whether a message can get through reliably. The \emph{entropy rate} $H$ of the source is the average number of bits per source symbol needed to describe it (a quantised probe signal that is nearly always in the same state has small $H$; a signal that jumps randomly between many states has large $H$). The \emph{capacity} $C$ of the channel is the largest number of bits per channel use that can be pushed through with error probability going to zero. The classical result (source--channel separation) says: reliable transmission is possible if $H<C$ and impossible if $H>C$. The question asks whether letting the sender watch the received signal and react to it (feedback, like adjusting the inlet forcing after reading the outlet) can beat this threshold. \Cref{ch09:fig-feedback} shows the set-up.
\begin{figure}[htbp]\centering
\begin{tikzpicture}[>=Latex,box/.style={draw,rounded corners,minimum height=8mm,inner sep=4pt,font=\small}]
\node[box] (enc) at (0,0) {encoder};\node[box] (ch) at (3.7,0) {channel};\node[box] (dec) at (7.4,0) {decoder};
\node at (-1.7,0) {$V^n$};\node at (9.1,0) {$\hat V^n$};
\draw[->] (-1.3,0)--(enc);\draw[->] (enc)--node[above]{$X_i$}(ch);\draw[->] (ch)--node[above]{$Y_i$}(dec);\draw[->] (dec)--(8.7,0);
\fill (5.55,0) circle (1pt);\draw[->,dashed] (5.55,0)--(5.55,-1.3)--(0,-1.3)--node[pos=.5,below,font=\small]{feedback of past outputs $Y^{i-1}$}(enc.south);
\end{tikzpicture}
\caption{Point-to-point communication with noiseless feedback: the encoder chooses the next channel input $X_i$ from the whole source block $V^n$ and from everything the receiver has already seen, $Y^{i-1}$.}\label{ch09:fig-feedback}
\end{figure}
Strategy: (1) show that feedback cannot raise the information that the channel outputs carry about the message above $nC$; (2) combine this with Fano's inequality (an error probability that is small forces the receiver's remaining uncertainty to be small) to get $H\le C$ as a necessary condition; (3) note that $H<C$ is already achievable without feedback.
''')
    t=rep(t,r'\textbf{Answer: yes, separation still holds, and no, such a source is not transmissible.}',r'\textbf{Yes, separation still holds, and no, a source with $H>C$ is not transmissible.}')
    t=outro(t,r'Assignment-7.3\#359',r'''
\begin{example}[Numbers]
Let the source be a quantised hot-wire signal that is in state 1 with probability $0.2$ and in state 0 with probability $0.8$, independently from sample to sample: $H=h_b(0.2)=0.722$ bit per sample. Send one sample per channel use over a binary symmetric channel with flip probability $\epsilon=0.11$, whose capacity is $C=1-h_b(0.11)=0.500$ bit per use. Since $0.722>0.500$, no code, even one that is told every received bit, can make the error probability go to zero. A source with $H=0.4<0.5$ would be transmissible. Feedback does help in other ways: for the binary erasure channel (each bit is lost with probability $0.25$ and the receiver knows which bit was lost), resend a bit until it arrives; the mean number of uses per bit is $1/0.75$, so the rate is exactly $0.75=C$, reached with a trivial scheme but never exceeded.
\end{example}
''')
    # ---- 7.4
    t=intro(t,r'Assignment-7.4\#360',r'''
Plain-words picture. Imagine a probe that reads one of five discrete states (labelled $0,\dots,4$ and wrapping around) but is sloppy: it reports the true state half of the time and the next state up the other half. The \emph{capacity} of such a channel is the largest average number of bits per use that can be sent through with errors vanishing, and it equals the largest value over input distributions of the \emph{mutual information} $I(X;Y)=H(Y)-H(Y|X)$, where $H$ is the entropy (average uncertainty, in bits, $H=-\sum p\log_2p$) and $H(Y|X)$ is the uncertainty about the output that remains once the input is known. In words: ``how uncertain the output is, minus the part of that uncertainty that is just the channel's own noise''. Strategy: compute the noise term $H(Y|X)$ (it is the same for every input), then make the output as unpredictable as possible.
''')
    t=outro(t,r'Assignment-7.4\#360',r'''
\begin{example}[Comparing two input strategies]
Use all five letters equally often: $H(Y)=\log_25=2.322$ bit (the output is again uniform), $H(Y|X)=1$ bit, so $I=1.322$ bit. Use only the letters $0$ and $2$ equally often: the outputs are $0,1,2,3$ with probability $\frac14$ each, $H(Y)=2$ bit, so $I=2-1=1$ bit. The uniform input is better because it makes the output as spread out as the channel allows.
\end{example}
''')
    # ---- 7.5
    t=intro(t,r'Assignment-7.5\#361',r'''
Plain-words picture. ``Zero error'' is a much stricter demand than the usual capacity (where the error probability only has to go to zero as the block gets long): the receiver must \emph{never} confuse two messages, for any realisation of the noise. For the typewriter this is a pure counting problem. Each input can produce two outputs, so two inputs can be told apart with certainty only if their output sets are disjoint. With one use there are five output letters and each input claims two of them, so at most $\lfloor5/2\rfloor=2$ inputs can be separated (rate $1$ bit). Using two letters in a row gives $5\times5=25$ possible output pairs and each input pair claims $2\times2=4$ of them, so a volume count allows at most $\lfloor25/4\rfloor=6$ codewords; the question is whether more than the $2\times2=4$ codewords of the trivial product code $\{0,2\}^2$ can be found. This is the same idea as packing non-overlapping blocks into a box, like fitting finite-volume cells into a domain without overlap.
''')
    t=outro(t,r'Assignment-7.5\#361',r'''
\begin{example}[Checking two codewords by hand]
Take $(0,0)$ and $(1,2)$. Codeword $(0,0)$ can only produce output pairs with first letter in $\{0,1\}$ and second letter in $\{0,1\}$; $(1,2)$ produces first letter in $\{1,2\}$ and second letter in $\{2,3\}$. The second-letter sets $\{0,1\}$ and $\{2,3\}$ do not intersect, so no output pair can come from both. Five such codewords carry $\log_25=2.32$ bit over two uses (1.16 bit per use), against $\log_24=2$ bit (1.00 per use) for the product of single-use codes.
\end{example}
''')
    # ---- 7.6
    t=intro(t,r'Assignment-7.6\#362',r'''
Plain-words picture. Think of seven binary sensors read together as one 7-bit word (so one channel use is one word, and there are $2^7=128$ possible words). The noise acts like a gremlin that, with probability $\frac18$ each, either leaves the word alone or flips exactly one of the seven bits. Two ideas are needed. (1) \emph{Capacity} is the mutual information $I(X;Y)=H(Y)-H(Y|X)$ maximised over input laws, where $H$ is entropy in bits; here the noise only has $8$ equally likely values, so its entropy is $\log_28=3$ bits and the output has at most $7$ bits, leaving $7-3=4$ bits per word. (2) To actually reach 4 bits with no errors we must pick $2^4=16$ words that are far enough apart that a single flip can never turn one into another. The \emph{Hamming distance} between two words is the number of positions where they differ; the $(7,4)$ Hamming code chooses 16 words with pairwise distance at least $3$, and it so happens that the 16 clouds (each word plus its 7 one-flip neighbours, $8$ words) exactly fill all $128$ words, with no gaps and no overlaps (\cref{ch09:fig-hamming}).
\begin{figure}[htbp]\centering\includegraphics[width=0.6\textwidth]{ch09_hamming_tiling}
\caption{Perfect tiling of the $2^7=128$ seven-bit words by the $16$ Hamming balls. Each row is one codeword's ball: the red cell is the codeword itself (no flip), the seven grey cells are the words reached by flipping bit $1,\dots,7$. Every one of the $16\times8=128$ words appears exactly once (checked by computer), so any received word identifies the sent codeword uniquely.}\label{ch09:fig-hamming}
\end{figure}
''')
    t=outro(t,r'Assignment-7.6\#362',r'''
\begin{example}[Encoding and decoding one word]
Four message bits $1011$ are encoded as the 7-bit word $1011010$ (three parity bits are appended). Suppose the gremlin flips bit 3, so the receiver sees $1001010$. The three parity checks $y_1\oplus y_2\oplus y_4\oplus y_5$, $y_1\oplus y_3\oplus y_4\oplus y_6$, $y_2\oplus y_3\oplus y_4\oplus y_7$ give $0,1,1$, which is the pattern produced by a flip of bit 3 alone; flipping it back recovers $1011010$. For comparison, sending the four message bits unprotected inside the word would be wrong whenever the flip hits one of the four data bits: probability $\frac78\cdot\frac47=\frac12$, against $0$ for the Hamming code at the same $4$ bits per use.
\end{example}
''')
    # ---- 7.7
    t=intro(t,r'Assignment-7.7\#363',r'''
Plain-words picture. A sequence defined by $F_n=F_{n-1}+F_{n-2}$ (each term is the sum of the two before it) grows by a roughly constant factor per step, just as a quantity governed by $\dd u/\dd t=\sigma u$ grows like $\mathrm e^{\sigma t}$. The claim $F_n\asymp\varphi^n$ means: there are two positive constants $m\le M$ with $m\varphi^n\le F_n\le M\varphi^n$ for all $n$. Taking $\log$ and dividing by $n$, the constants disappear in the limit, so the growth rate $\frac1n\log F_n$ tends to $\log\varphi$. This is the quantity that matters in information theory: if $F_n$ counts allowed messages of length $n$, then $\frac1n\log_2F_n$ is the number of bits per symbol. Strategy: find the growth factor $\lambda$ from the characteristic equation, divide the recurrence by $\lambda^n$ so that it becomes a weighted average, and use the fact that an average cannot leave the interval spanned by its inputs (\cref{ch09:fig-fib}).
\begin{figure}[htbp]\centering\includegraphics[width=0.95\textwidth]{ch09_fib}
\caption{Fibonacci numbers $F_n$ with $F_0=1,F_1=2$. Left: the ratio $F_n/\varphi^n$ stays between $m=1$ (dashed) and $M=2/\varphi=1.236$ (dotted) and settles at $\varphi^2/\sqrt5=1.171$. Right: $\frac1n\log_2F_n$ approaches $\log_2\varphi=0.6942$ bit (dashed).}\label{ch09:fig-fib}
\end{figure}
''')
    t=outro(t,r'Assignment-7.7\#363',r'''
\begin{example}[Numbers]
$F_0,\dots,F_{10}=1,2,3,5,8,13,21,34,55,89,144$. The ratio $F_n/\varphi^n$ is $1$ at $n=0$, $1.236$ at $n=1$, $1.146$ at $n=2$, and $144/\varphi^{10}=1.171$ at $n=10$, always inside $[1,1.236]$. The growth rate is $\frac1{10}\log_2144=0.717$ bit already at $n=10$ and $0.6942$ in the limit. For the recurrence $F_n=F_{n-1}+2F_{n-2}$ (two ways to extend by two steps) the characteristic equation is $\lambda^2=\lambda+2$, $\lambda=2$, so the sequence $1,1,3,5,11,21,\dots$ doubles at each step.
\end{example}
''')
    # ---- 7.8
    t=intro(t,r'Assignment-7.8\#364',r'''
Plain-words picture. A telegraph can send two kinds of signal: a short pulse (dot, one time unit) and a long pulse (dash, two time units). If we may send any sequence of them, how many distinguishable messages fit into $n$ time units, and hence how many bits per time unit can the line carry? There is no noise, so ``capacity'' simply means the exponential growth rate of the number of messages, $C=\lim\frac1n\log_2N_n$. The difficulty is that the symbols have unequal durations, so we cannot just count symbols; we count \emph{strings of total duration exactly $n$}. Strategy: set up a recurrence by looking at the last symbol, recognise it as the Fibonacci recurrence, read off the growth rate, then check it against the entropy-maximising choice of symbol probabilities.
For $n=3$ the allowed strings are dot-dot-dot, dot-dash and dash-dot, so $N_3=3$; for $n=4$ there are $5$: $\cdots\cdot$, $\cdot\cdot-$, $\cdot-\cdot$, $-\cdot\cdot$, $--$.
''')
    t=outro(t,r'Assignment-7.8\#364',r'''
\begin{example}[Numbers]
$N_1,\dots,N_{8}=1,2,3,5,8,13,21,34$. The optimal probabilities are $P(\text{dot})=\varphi^{-1}=0.618$ and $P(\text{dash})=\varphi^{-2}=0.382$. The entropy per symbol is $0.9594$ bit and the mean duration is $0.618+2\cdot0.382=1.382$ time units, so the information rate is $0.9594/1.382=0.6942$ bit per unit time. Using dots and dashes equally often would give $1\text{ bit}/1.5=0.667$, slightly worse; \cref{ch09:fig-fib} (right) shows the same limit $0.6942$ reached by counting strings.
\end{example}
''')
    # ---- 7.9
    t=intro(t,r'Assignment-7.9\#365',r'''
Plain-words picture. In a binary symmetric channel each transmitted bit is flipped independently with probability $\epsilon$ (think of a binary threshold detector that occasionally mis-triggers). The \emph{output support} of a codeword is the set of received words that have non-zero probability when that word is sent. A \emph{zero-error} code is one in which the receiver is certain, never just very likely, to decode correctly. The two questions are linked: if the supports of two codewords overlap, a received word in the overlap could have come from either, and then an error cannot be excluded. \Cref{ch09:fig-bscsupport} shows this for length $n=3$.
\begin{figure}[htbp]\centering\includegraphics[width=0.7\textwidth]{ch09_bscsupport}
\caption{Probability of every received word $y$ (horizontal axis, 8 words) for the two codewords $000$ (red) and $111$ (blue) of a length-3 repetition code over a BSC with $\epsilon=0.1$ (logarithmic vertical axis). Every bar is non-zero: the least likely events (e.g.\ $\Pr(111\mid000)=\epsilon^3=0.001$) are rare but possible, so the supports of the two codewords coincide with the entire set of $8$ words.}\label{ch09:fig-bscsupport}
\end{figure}
''')
    t=outro(t,r'Assignment-7.9\#365',r'''
\begin{example}[Repetition code]
For the length-3 repetition code with $\epsilon=0.1$, majority-vote decoding fails when two or three bits flip: $P_e=3\epsilon^2(1-\epsilon)+\epsilon^3=0.027+0.001=0.028$. Length $5$ gives $0.0086$, length $11$ gives $2.9\times10^{-4}$: the error probability goes to $0$ as the length grows (the rate, however, also goes to $0$ for repetition codes), but it is never exactly zero.
\end{example}
''')
    # ---- 7.10
    t=intro(t,r'Assignment-7.10\#366',r'''
Plain-words picture. A Z-channel is a one-sided detector: a ``0'' (no particle) is always read as $0$, while a ``1'' (particle present) is detected only with probability $\epsilon$ and is otherwise missed and read as $0$, like a sparse particle counter with poor efficiency. When $\epsilon$ is small almost every output is $0$, and the information is carried by the rare outputs ``1''. We want to show that the capacity (the largest mutual information $I(X;Y)$ between the input and the output over all input laws) is proportional to $\epsilon$ with the specific constant $1/\mathrm e$. Strategy: write the mutual information in terms of $q=\Pr\{X=1\}$ and the entropy function $h(x)=-x\ln x-(1-x)\ln(1-x)$, expand it for small $\epsilon$, and maximise over $q$.
''')
    t=outro(t,r'Assignment-7.10\#366',r'''
\begin{example}[Numbers]
Using the exact formula, $C(\epsilon)/\epsilon=0.446,\,0.380,\,0.369,\,0.368$ for $\epsilon=0.5,\,0.1,\,0.01,\,0.001$, converging to $\mathrm e^{-1}=0.3679$. For $\epsilon=0.1$ the capacity is $C=0.0380$ nat $=0.0548$ bit per use; for $\epsilon=0.5$ it is $\log_21.25=0.3219$ bit (reached with $q^*=0.4$). A useful reading: of every $1/\epsilon$ uses, about one ``1'' gets through, and that carries about $0.37$ nat.
\end{example}
''')
    return t
edit(f)
