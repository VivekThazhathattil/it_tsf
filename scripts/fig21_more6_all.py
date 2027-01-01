"""ch21 round-6 figures: standard-array decoding, BICM vs CM capacity, convolutional union bound, traceback depth, distance facts, SECDED."""
import numpy as np, figstyle as fs, itertools, time
from scipy.special import erfc
plt = fs.plt; rng = np.random.default_rng(21)
Q = lambda x: 0.5*erfc(x/np.sqrt(2))
# (A) [6,3] code
print('--- A [6,3]')
P = np.array([[1,1,0],[0,1,1],[1,0,1]]); G = np.hstack([np.eye(3,dtype=int), P]); Hm = np.hstack([P.T, np.eye(3,dtype=int)])
msgs = np.array(list(itertools.product([0,1], repeat=3))); cw = msgs@G%2; wts = cw.sum(1); print('codewords', [''.join(map(str,c)) for c in cw], 'weights', sorted(wts))
allerr = np.array(list(itertools.product([0,1], repeat=6))); syn = allerr@Hm.T%2; sidx = syn@np.array([4,2,1])
leader = {}
for e in sorted(allerr.tolist(), key=sum):
    s = int(np.array(e)@Hm.T%2@np.array([4,2,1]))
    if s not in leader: leader[s] = e
print('leaders', {s: ''.join(map(str,e)) for s, e in sorted(leader.items())}, ' weights', sorted(sum(e) for e in leader.values()))
alpha = np.bincount([sum(e) for e in leader.values()], minlength=7); print('alpha_i (leaders of weight i)', alpha)
pe = lambda p: 1-sum(alpha[i]*p**i*(1-p)**(6-i) for i in range(7))
pbdd = lambda p: 1-((1-p)**6+6*p*(1-p)**5)
p0 = 0.05; print('p=0.05: exact block error syndrome %.5f, bounded-distance %.5f, uncoded 3 bits %.5f' % (pe(p0), pbdd(p0), 1-(1-p0)**3))
N = 2000000; E = (rng.random((N, 6)) < p0).astype(int); sy = E@Hm.T%2@np.array([4,2,1]); ld = np.array([leader[s] for s in range(8)]); dec_err = (ld[sy]!=E).any(1)
print('simulated %.5f +- %.5f' % (dec_err.mean(), np.sqrt(dec_err.mean()*(1-dec_err.mean())/N)))
# bit error after decoding (info bits = first 3), per info bit
ber = ((ld[sy]^E)[:, :3]).mean(); print('info-bit error rate after decoding at p=0.05: %.5f (uncoded %.5f)' % (ber, p0))
ps = np.logspace(-3, -0.7, 60); fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.loglog(ps, [pe(p) for p in ps], 'k-', label='syndrome (full) decoding'); ax.loglog(ps, [pbdd(p) for p in ps], 'r--', label='bounded distance, $t=1$'); ax.loglog(ps, 1-(1-ps)**3, 'b-.', label='uncoded, 3 bits')
ax.set_xlabel('channel flip probability $p$'); ax.set_ylabel('block error probability'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch21_more6_stdarray')
# (E) distance facts: errors & erasures, brute force on the [6,3] code
print('--- E distance: errors e and erasures f')
def decodable(cwset, e_pos, f_pos, sent):
    # decode by nearest codeword on non-erased positions; success iff unique and correct
    keep = [i for i in range(6) if i not in f_pos]; rcv = sent.copy(); 
    for i in e_pos: rcv[i] ^= 1
    d = np.array([(c[keep]!=rcv[keep]).sum() for c in cwset]); m = d.min(); winners = np.flatnonzero(d == m)
    return len(winners) == 1 and (cwset[winners[0]] == sent).all()
res = {}
for e in range(0, 4):
    for f in range(0, 4):
        if e+f > 6: continue
        ok = True; tot = 0
        for pos in itertools.combinations(range(6), e+f):
            for ep in itertools.combinations(pos, e):
                fp = [x for x in pos if x not in ep]
                for c in cw: 
                    tot += 1
                    if not decodable(cw, ep, fp, c.copy()): ok = False
        res[(e, f)] = ok
print('all-patterns decodable (d=3): ', {k: v for k, v in res.items()})
# SECDED (8,4)
print('--- SECDED')
H7 = np.array([[1,0,1,0,1,0,1],[0,1,1,0,0,1,1],[0,0,0,1,1,1,1]]); G7 = np.array([[1,1,1,0,0,0,0],[1,0,0,1,1,0,0],[0,1,0,1,0,1,0],[1,1,0,1,0,0,1]])
cw8 = []; 
for m in itertools.product([0,1], repeat=4): c = np.array(m)@G7%2; cw8.append(np.r_[c, c.sum()%2])
cw8 = np.array(cw8); print('(8,4) weights', np.bincount(cw8.sum(1)))
Ha = np.zeros((4, 8), int); Ha[:3, :7] = H7; Ha[3, :] = 1; print('H rows check zero:', (cw8@Ha.T%2).sum())
syn2 = lambda r: tuple(Ha@r%2)
syndict = {}
for pos in [()]+[(i,) for i in range(8)]: 
    e = np.zeros(8, int); e[list(pos)] = 1; syndict[syn2(e)] = pos
outcome = {}
for w in range(0, 5):
    cnt = {'ok': 0, 'detected': 0, 'miscorrected': 0}; tot = 0
    for pos in itertools.combinations(range(8), w):
        e = np.zeros(8, int); e[list(pos)] = 1; s = syn2(e); tot += 1
        if not any(s): cnt['ok' if w == 0 else 'miscorrected'] += 1  # zero syndrome with w>0: undetected = another codeword
        elif s in syndict: 
            fix = syndict[s]; resid = e.copy(); resid[list(fix)] ^= 1
            cnt['ok' if not resid.any() else 'miscorrected'] += 1
        else: cnt['detected'] += 1
    outcome[w] = (cnt, tot)
    print('weight', w, cnt, 'of', tot)
# plain (7,4) for comparison
print('(7,4) double errors: all miscorrected (perfect code): 21 of 21')
# (B) BICM vs CM, 16-QAM
print('--- B BICM')
lev = np.array([-3, -1, 1, 3.]); gray = {0: (0, 0), 1: (0, 1), 2: (1, 1), 3: (1, 0)}  # level index -> 2 bits
def const(label):
    pts = []; bits = []
    for i in range(4):
        for j in range(4):
            pts.append(lev[i]+1j*lev[j]); bits.append(label[i]+label[j])
    pts = np.array(pts)/np.sqrt(10); return pts, np.array(bits)
nat = {0: (0, 0), 1: (0, 1), 2: (1, 0), 3: (1, 1)}
def capacities(label, snr_dB, n=60000):
    pts, bits = const(label); N0 = 1/10**(snr_dB/10); idx = rng.integers(0, 16, n); y = pts[idx]+np.sqrt(N0/2)*(rng.standard_normal(n)+1j*rng.standard_normal(n))
    L = -np.abs(y[:, None]-pts[None, :])**2/N0  # log p(y|x) up to const
    mx = L.max(1, keepdims=True); lse = lambda A: mx[:, 0]+np.log(np.exp(A-mx).sum(1))
    cm = 4-np.mean(lse(L)-L[np.arange(n), idx])/np.log(2)*(-1)*(-1) if False else None
    # I(X;Y) = log2 16 - E log2 sum_x' exp(L(x')-L(x))
    cm = 4-np.mean((lse(L)-L[np.arange(n), idx])/np.log(2))
    # careful: sum_x' p(y|x')/p(y|x) -> log sum exp(L) - L(x) ; I=log2(16) - E log2(...)? derived: I = E log2 [p(y|x)/ (1/16 sum p(y|x'))] = 4 - E log2 sum_x' p(y|x')/p(y|x)
    bi = 0
    for k in range(4):
        b = bits[idx, k]; sets = [np.flatnonzero(bits[:, k] == v) for v in (0, 1)]
        l0 = np.log(np.exp(L[:, sets[0]]-mx).sum(1))+mx[:, 0]; l1 = np.log(np.exp(L[:, sets[1]]-mx).sum(1))+mx[:, 0]
        lb = np.where(b == 0, l0, l1); tot = np.logaddexp(l0, l1)
        bi += 1-np.mean((tot-lb)/np.log(2))   # I(b;Y)=E log2 p(y|b)/p(y) with p(y|b)=mean over 8, p(y)=mean over 2 => 1 - E log2( (l0+l1)/l_b )
    return cm, bi
snrs = np.arange(0, 27, 2.); CMv = []; BG = []; BN = []
for s in snrs:
    c, bg = capacities(gray, s); _, bn = capacities(nat, s); CMv.append(c); BG.append(bg); BN.append(bn)
for i in range(0, len(snrs), 2): print('Es/N0=%2d dB: CM %.3f BICM-Gray %.3f BICM-natural %.3f  loss(Gray) %.3f  loss(nat) %.3f  ; Gaussian log2(1+snr) %.3f' % (snrs[i], CMv[i], BG[i], BN[i], CMv[i]-BG[i], CMv[i]-BN[i], np.log2(1+10**(snrs[i]/10))))
def snr_for(rate, curve): return np.interp(rate, curve, snrs)
for rt in [1.0, 2.0, 3.0]: print('rate %.1f: SNR needed CM %.2f dB, Gray-BICM %.2f dB, nat-BICM %.2f dB, Gaussian %.2f dB' % (rt, snr_for(rt, CMv), snr_for(rt, BG), snr_for(rt, BN), 10*np.log10(2**rt-1)))
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.plot(snrs, np.log2(1+10**(snrs/10)), 'k-', label='Gaussian input'); ax.plot(snrs, CMv, 'r--', label='16-QAM, coded modulation'); ax.plot(snrs, BG, 'b-.', label='BICM, Gray labelling'); ax.plot(snrs, BN, 'c:', label='BICM, natural labelling')
ax.set_ylim(0, 4.4); ax.set_xlabel('$E_s/N_0$ (dB)'); ax.set_ylabel('rate (bit per complex use)'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch21_more6_bicm', params=dict(samples=60000))
# (C,D) convolutional (7,5)
print('--- C conv')
def step(state, u):  # state=(u1,u2)
    u1, u2 = state>>1, state&1
    o1 = u^u1^u2; o2 = u^u2; ns = (u<<1)|u1; return ns, o1, o2
# transfer function by DP over paths from state 0 (first input 1) back to state 0
from collections import defaultdict
cur = defaultdict(lambda: [0, 0]); ns, o1, o2 = step(0, 1); cur[(ns, o1+o2)][0] += 1; cur[(ns, o1+o2)][1] += 1
Acount = defaultdict(int); Cinfo = defaultdict(int)
for t in range(40):
    nxt = defaultdict(lambda: [0, 0])
    for (s, w), (a, c) in cur.items():
        for u in (0, 1):
            n2, x1, x2 = step(s, u); w2 = w+x1+x2
            if w2 > 24: continue
            if n2 == 0 and s != 0 or (n2 == 0 and s == 0 and False): pass
            if n2 == 0: Acount[w2] += a; Cinfo[w2] += c+a*u
            else:
                nxt[(n2, w2)][0] += a; nxt[(n2, w2)][1] += c+a*u
    cur = nxt
print('d: A_d, C_d =', [(d, Acount[d], Cinfo[d]) for d in range(5, 13)])
dmax = 22
def ub(ebn0_dB): 
    g = 10**(ebn0_dB/10); return sum(Cinfo[d]*Q(np.sqrt(2*0.5*d*g)) for d in range(5, dmax))
def viterbi_sim(ebn0_dB, nbits, D=None, L=400):
    rng = np.random.default_rng(12345)
    R = 0.5; sig = np.sqrt(1/(2*R*10**(ebn0_dB/10))); F = nbits//L; errs = 0
    u = rng.integers(0, 2, (F, L)); u[:, -2:] = 0
    st = np.zeros(F, int); X = np.zeros((F, L, 2))
    for t in range(L):
        ns, o1, o2 = step_v(st, u[:, t]); X[:, t, 0] = 1-2*o1; X[:, t, 1] = 1-2*o2; st = ns
    Y = X+sig*rng.standard_normal(X.shape)
    # branch table
    nxt = np.zeros((4, 2), int); out = np.zeros((4, 2, 2))
    for s in range(4):
        for b in (0, 1): n2, a, c = step(s, b); nxt[s, b] = n2; out[s, b] = (1-2*a, 1-2*c)
    PM = np.full((F, 4), -1e9); PM[:, 0] = 0; dec = np.zeros((L, F, 4), int); prv = np.zeros((L, F, 4), int)
    for t in range(L):
        newPM = np.full((F, 4), -1e18); newprev = np.zeros((F, 4), int); newbit = np.zeros((F, 4), int)
        for s in range(4):
            for b in (0, 1):
                n2 = nxt[s, b]; m = PM[:, s]+Y[:, t, 0]*out[s, b, 0]+Y[:, t, 1]*out[s, b, 1]; better = m > newPM[:, n2]
                newPM[:, n2] = np.where(better, m, newPM[:, n2]); newprev[:, n2] = np.where(better, s, newprev[:, n2]); newbit[:, n2] = np.where(better, b, newbit[:, n2])
        PM = newPM; prv[t] = newprev; dec[t] = newbit
    if D is None:  # full traceback from state 0 at the end
        s = np.zeros(F, int); hat = np.zeros((F, L), int)
        for t in range(L-1, -1, -1):
            hat[:, t] = dec[t, np.arange(F), s]; s = prv[t, np.arange(F), s]
    else:  # truncated: at time t, from best state trace back D steps, decide bit t-D+1... (decision for bit t-D)
        hat = np.zeros((F, L), int)
        for t in range(L):
            s = PM_hist[t].argmax(1) if False else None
        # need PM history: recompute
        PMh = np.zeros((L, F, 4)); PM = np.full((F, 4), -1e9); PM[:, 0] = 0
        for t in range(L):
            newPM = np.full((F, 4), -1e18)
            for s_ in range(4):
                for b in (0, 1):
                    n2 = nxt[s_, b]; m = PM[:, s_]+Y[:, t, 0]*out[s_, b, 0]+Y[:, t, 1]*out[s_, b, 1]; newPM[:, n2] = np.maximum(newPM[:, n2], m)
            PM = newPM; PMh[t] = PM
        ar = np.arange(F)
        for t in range(L):
            s = PMh[t].argmax(1); tt = t
            for k in range(D):
                if tt < 0: break
                if tt == t-D+0 and False: break
                bit = dec[tt, ar, s]; s = prv[tt, ar, s]; last = bit; tt -= 1
            # after D steps traced, the decision refers to bit at index t-D+1
            if t-D+1 >= 0: hat[:, t-D+1] = last
        # remaining bits at the end: use full traceback from state 0
        s = np.zeros(F, int)
        for t in range(L-1, -1, -1):
            if t > L-D: hat[:, t] = dec[t, ar, s]
            s = prv[t, ar, s]
    return np.mean(hat[:, :L-2] != u[:, :L-2])*1.0, F*(L-2)
def step_v(st, u):
    u1, u2 = st>>1, st&1; return (u<<1)|u1, u^u1^u2, u^u2
t0 = time.time(); pts_dB = [2, 3, 4, 5, 6]; sims = []; ubs = []
for e in pts_dB:
    nb = 400000 if e < 5 else 2000000; b, n = viterbi_sim(e, nb); sims.append(b); ubs.append(ub(e)); print('Eb/N0=%d dB: sim BER %.2e (%d bits, %d errors)  union bound %.2e  uncoded %.2e  t=%.0fs' % (e, b, n, round(b*n), ubs[-1], Q(np.sqrt(2*10**(e/10))), time.time()-t0))
fig, ax = plt.subplots(figsize=(5.2, 3.3)); eg = np.linspace(1.5, 7, 100); ax.semilogy(eg, [ub(e) for e in eg], 'r--', label='union bound'); ax.semilogy(pts_dB, sims, 'ko', label='Viterbi simulation'); ax.semilogy(eg, Q(np.sqrt(2*10**(eg/10))), 'b-.', label='uncoded BPSK')
ax.set_xlabel('$E_b/N_0$ (dB)'); ax.set_ylabel('bit error rate'); ax.set_ylim(1e-6, 1); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch21_more6_union')
print('--- D traceback depth @4dB')
Ds = [1, 2, 3, 5, 8, 10, 15, 20, 30]; bers = []
for D in Ds:
    b, n = viterbi_sim(4, 1200000, D=D); bers.append(b); print('D=%d BER %.2e' % (D, b))
bf, n = viterbi_sim(4, 1200000); print('full traceback BER %.2e' % bf)
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.semilogy(Ds, bers, 'ko-', label='truncated traceback depth $D$'); ax.axhline(bf, color='r', ls='--', label='full-length traceback'); ax.axhline(Q(np.sqrt(2*10**.4)), color='b', ls='-.', label='uncoded')
ax.set_xlabel('traceback depth $D$ (trellis steps)'); ax.set_ylabel('bit error rate at $E_b/N_0=4$ dB'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch21_more6_traceback')
