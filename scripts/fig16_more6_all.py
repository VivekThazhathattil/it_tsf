import numpy as np, sys, os, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from scipy.special import erfc
from scipy.optimize import brentq
Q = lambda x: 0.5*erfc(x/np.sqrt(2)); C = lambda x: 0.5*np.log2(1+x)
t0 = time.time()
# ---------- A uplink numbers
lam = 3e8/2.4e9; K0 = (lam/(4*np.pi))**2; Pt = 10**((23-30)/10); W = 20e6; kB = 1.380649e-23; T = 290; NF = 10**0.7
N0W = kB*T*W*NF; d = np.array([50., 100., 200.]); ex = 3.5
Pr = Pt*K0*d**-ex; snr = Pr/N0W
print('A lambda=%.4f K0=%.3e (%.1f dB) Pt=%.4f W noise=%.3e W (%.1f dBm) ; Pr=%s W ; snr=%s ; snr dB=%s' % (lam, K0, 10*np.log10(K0), Pt, N0W, 10*np.log10(N0W)+30, Pr, snr, 10*np.log10(snr)))
Wm = W/1e6; Cb = lambda x: np.log2(1+x)
Csingle = Wm*Cb(snr); print('A single-user capacities Mbit/s', Csingle)
subsets = [s for r in (1, 2, 3) for s in itertools.combinations(range(3), r)]
cap = {s: Wm*Cb(snr[list(s)].sum()) for s in subsets}
print('A sum capacity %.2f Mbit/s' % cap[(0, 1, 2)])
rmm = min(cap[s]/len(s) for s in subsets); print('A MAC max-min equal rate %.3f Mbit/s each (sum %.2f); binding subsets:' % (rmm, 3*rmm), [s for s in subsets if abs(cap[s]/len(s)-rmm) < 1e-9])
tdma_eq = 1/np.sum(1/Csingle); print('A TDMA equal rate %.3f each (sum %.2f); TDMA best sum = best single user %.2f' % (tdma_eq, 3*tdma_eq, Csingle.max()))
fd_eq = Wm/3*Cb(3*snr); print('A FDMA equal bandwidth rates', fd_eq, 'sum %.2f ; min %.3f' % (fd_eq.sum(), fd_eq.min()))
q = snr/snr.sum(); fd_opt = Wm*q*Cb(snr/q); print('A FDMA bandwidth proportional to power: rates', fd_opt, 'sum %.2f' % fd_opt.sum(), 'bandwidth fractions', q)
def fd_maxmin():
    f = lambda r: np.sum([Wm*qi for qi in [bw(r, s) for s in snr]])-Wm
    def bw(r, s):  # fraction q so that q*Cb(s/q)*Wm=r
        return brentq(lambda qq: qq*Wm*Cb(s/qq)-r, 1e-12, 1.0)
    r = brentq(lambda r: sum(bw(r, s) for s in snr)-1, 1e-6, Csingle.min()*0.9999); return r, [bw(r, s) for s in snr]
r_fd, q_fd = fd_maxmin(); print('A FDMA max-min equal rate %.3f each, bandwidth fractions %s' % (r_fd, np.round(q_fd, 3)))
corners = []
for perm in itertools.permutations(range(3)):  # decode order perm[0] first (treats others as noise)
    R = np.zeros(3)
    for a, u in enumerate(perm): R[u] = Wm*np.log2(1+snr[u]/(1+snr[list(perm[a+1:])].sum()))
    corners.append((perm, R))
    print('A SIC order', perm, 'rates', np.round(R, 2), 'sum %.2f' % R.sum())
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
names = ['joint/SIC', 'FDMA\n$W_i\\propto$ power', 'FDMA\nequal $W/3$', 'TDMA']
sums = [cap[(0, 1, 2)], fd_opt.sum(), fd_eq.sum(), Csingle.max()]; ax[0].bar(range(4), sums, color=['k', 'r', 'b', 'c']); ax[0].set_xticks(range(4)); ax[0].set_xticklabels(names, fontsize=7); ax[0].set_ylabel('sum rate (Mbit/s)')
eqs = [rmm, r_fd, fd_eq.min() if False else r_fd*0+min(fd_eq), tdma_eq]; ax[1].bar(range(4), 3*np.array([rmm, r_fd, fd_eq.min(), tdma_eq]), color=['k', 'r', 'b', 'c']); ax[1].set_xticks(range(4)); ax[1].set_xticklabels(['joint/SIC', 'FDMA\noptimised', 'FDMA\nequal $W/3$', 'TDMA'], fontsize=7); ax[1].set_ylabel('sum rate at equal rates (Mbit/s)')
fig.tight_layout(); fs.save(fig, 'ch16_more6_uplink', params=dict(d=list(d), ex=ex, W=W))
# ---------- B SIC error propagation
rng = np.random.default_rng(2); M = 2000000; p2 = 10.0; p1dB = np.arange(8, 31, 2); res = []
x1 = rng.choice([-1, 1], M); x2 = rng.choice([-1, 1], M); z = rng.standard_normal(M)
for dB in p1dB:
    p1 = 10**(dB/10); y = np.sqrt(p1)*x1+np.sqrt(p2)*x2+z; h1 = np.sign(y); y2 = y-np.sqrt(p1)*h1; h2 = np.sign(y2); h2o = np.sign(np.sqrt(p2)*x2+z)
    res.append((np.mean(h1 != x1), np.mean(h2o != x2), np.mean(h2 != x2), 0.5*(Q((np.sqrt(p1)+np.sqrt(p2))) + Q(np.sqrt(p1)-np.sqrt(p2))), Q(np.sqrt(p2))))
    if dB in (8, 10, 14, 20, 30): print('B p1=%d dB p2=10 dB: BER1 sim %.4g (analytic %.4g); BER2 oracle %.4g (Q(sqrt p2)=%.4g); BER2 SIC %.4g ; P(err2|err1)=%.3f' % (dB, res[-1][0], res[-1][3], res[-1][1], res[-1][4], res[-1][2], np.mean((h2 != x2)[h1 != x1]) if np.any(h1 != x1) else np.nan))
res = np.array(res)
fig, ax = plt.subplots(figsize=(5.2, 3.4))
ax.semilogy(p1dB, res[:, 0], 'k-o', ms=3, label='user 1, stage 1'); ax.semilogy(p1dB, res[:, 1], 'r--s', ms=3, label='user 2, perfect cancellation'); ax.semilogy(p1dB, res[:, 2], 'b-.^', ms=3, label='user 2, real SIC')
ax.set_xlabel(r'$P_1/N$ (dB), with $P_2/N=10$ dB'); ax.set_ylabel('bit error probability'); ax.legend(fontsize=8, loc='lower left')
fig.tight_layout(); fs.save(fig, 'ch16_more6_sic', params=dict(p2=p2, M=M))
# ---------- C 3-user degraded BC
s1, s2, s3 = 100., 10., 1.; n2 = 1/s2; n3 = 1/s3; n1 = 1/s1
C1, C2, C3 = C(s1), C(s2), C(s3); print('C single-user', C1, C2, C3)
def eq_rate():
    def f(r):
        g = 2**(2*r)-1; a1 = g*n1; a3 = g*(n3+1)/(1+g); a2 = g*(n2+a1); return a1+a2+a3-1
    return brentq(f, 1e-6, 1.0)
r_bc = eq_rate(); r_td = 1/(1/C1+1/C2+1/C3); g = 2**(2*r_bc)-1
print('C equal-rate superposition r=%.4f (alphas %.4f %.4f %.4f); TDMA r=%.4f; ratio %.3f' % (r_bc, g*n1, g*(n2+g*n1), g*(n3+1)/(1+g), r_td, r_bc/r_td))
r3 = 0.3; g3 = 2**(2*r3)-1; a3 = g3*(n3+1)/(1+g3); print('C R3=0.3: alpha3=%.4f' % a3)
a1s = np.linspace(0, 1-a3, 300); R1 = C(a1s/n1); R2 = C((1-a1s-a3)/(n2+a1s))
t3 = r3/C3; print('C TDMA slice: t3=%.3f remaining %.3f; R1max=%.3f R2max=%.3f ; superposition at R1=1.5: R2=%.3f ; TDMA R2=%.3f' % (t3, 1-t3, (1-t3)*C1, (1-t3)*C2, np.interp(1.5, R1[::-1], R2[::-1]), (1-t3-1.5/C1)*C2))
print('C superposition slice endpoints: R1 max %.3f at R2=%.3f; R2 max %.3f at R1=%.3f' % (R1[-1], R2[-1], R2[0], R1[0]))
fig, ax = plt.subplots(figsize=(5.2, 3.4)); ax.plot(R1, R2, 'k', label='superposition coding'); ax.plot([0, (1-t3)*C1], [(1-t3)*C2, 0], 'r--', label='time sharing')
ax.set_xlabel(r'$R_1$ (bit per use)'); ax.set_ylabel(r'$R_2$ (bit per use)'); ax.legend(fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch16_more6_bc3', params=dict(snr=[s1, s2, s3], R3=r3))
# ---------- D rate splitting
p1, p2 = 15., 6.
RA = (C(p1), C(p2/(1+p1))); RB = (C(p1/(1+p2)), C(p2)); Sum = C(p1+p2); print('D corners A=%s B=%s sum %.4f check %.4f %.4f' % (RA, RB, Sum, sum(RA), sum(RB)))
P1b = np.linspace(0, p1, 200); R2s = C(p2/(1+P1b)); R1s = Sum-R2s
mid = 0.5*(RA[1]+RB[1]); pb = p2/(2**(2*mid)-1)-1; P1a = p1-pb
R1a = C(P1a/(1+p2+pb)); R1b = C(pb); R2m = C(p2/(1+pb))
print('D midpoint R2=%.4f -> P1b=%.4f P1a=%.4f ; R1a=%.4f R1b=%.4f R1=%.4f R2=%.4f sum=%.4f ; time sharing midpoint R1=%.4f' % (mid, pb, P1a, R1a, R1b, R1a+R1b, R2m, R1a+R1b+R2m, 0.5*(RA[0]+RB[0])))
print('D P1b range for the whole face: 0..%.3f (need P1b<=p1 and R2>=%.4f)' % (p2/(2**(2*RA[1])-1)-1, RA[1]))
fig, ax = plt.subplots(figsize=(5.2, 3.4)); ax.fill([0, C(p1), RA[0], RB[0], 0], [0, 0, RA[1], RB[1], C(p2)], color='0.9'); ax.plot([0, C(p1), RA[0], RB[0], 0], [0, 0, RA[1], RB[1], C(p2)], 'k')
ax.plot(R1s, R2s, 'r--', label=r'rate splitting, $P_{1b}$ from $0$ to $P_1$'); ax.plot([R1a+R1b], [R2m], 'bs', label='midpoint (one split)'); ax.plot([RA[0], RB[0]], [RA[1], RB[1]], 'ko', ms=4, label='SIC corners'); 
ax.set_xlabel(r'$R_1$ (bit per use)'); ax.set_ylabel(r'$R_2$ (bit per use)'); ax.legend(fontsize=8, loc='upper right')
fig.tight_layout(); fs.save(fig, 'ch16_more6_split', params=dict(p1=p1, p2=p2))
# ---------- E pentagon numbers & BC vs MAC
p1, p2 = 8., 3.
A = (C(p1), C(p2/(1+p1))); B = (C(p1/(1+p2)), C(p2)); print('E pentagon: R1max=%.4f R2max=%.4f sum=%.4f corners A=%s B=%s TDMA equal %.4f MAC equal %.4f best-TDMA sum %.4f' % (C(p1), C(p2), C(p1+p2), np.round(A, 4), np.round(B, 4), 1/(1/C(p1)+1/C(p2)), min(C(p2), C(p1+p2)/2), max(C(p1), C(p2))))
al = np.linspace(0, 1, 400); bc1 = C(10*al); bc2 = C(3*(1-al)/(1+3*al)); print('E BC (SNR 10,3): max sum %.4f at alpha=%.3f ; sum at alpha=0: %.4f; max of R1+R2 index: ' % ((bc1+bc2).max(), al[np.argmax(bc1+bc2)], bc2[0]), 'MAC(10,3) sum %.4f' % C(13), 'BC equal-rate point' )
fig, ax = plt.subplots(figsize=(5.2, 3.4)); ax.fill([0, C(p1), A[0], B[0], 0], [0, 0, A[1], B[1], C(p2)], color='0.9'); ax.plot([0, C(p1), A[0], B[0], 0], [0, 0, A[1], B[1], C(p2)], 'k', label='MAC pentagon')
ax.plot([0, C(p1)], [C(p2), 0], 'r--', label='time sharing (TDMA)'); ax.plot(A[0], A[1], 'ko', ms=4); ax.plot(B[0], B[1], 'ko', ms=4); ax.text(A[0]+0.03, A[1]+0.03, 'A', fontsize=8); ax.text(B[0]-0.1, B[1]+0.03, 'B', fontsize=8)
ax.set_xlabel(r'$R_1$ (bit per use)'); ax.set_ylabel(r'$R_2$ (bit per use)'); ax.legend(fontsize=8, loc='upper right'); fig.tight_layout(); fs.save(fig, 'ch16_more6_pent', params=dict(p1=p1, p2=p2))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(bc1, bc2, 'k'); ax[0].fill_between(bc1, 0, bc2, color='0.9'); ax[0].set_xlabel(r'$R_1$ (bit per use)'); ax[0].set_ylabel(r'$R_2$ (bit per use)'); ax[0].set_xlim(0, 2); ax[0].set_ylim(0, 1.3)
p1, p2 = 10., 3.; Aa = (C(p1), C(p2/(1+p1))); Bb = (C(p1/(1+p2)), C(p2)); ax[1].fill([0, C(p1), Aa[0], Bb[0], 0], [0, 0, Aa[1], Bb[1], C(p2)], color='0.9'); ax[1].plot([0, C(p1), Aa[0], Bb[0], 0], [0, 0, Aa[1], Bb[1], C(p2)], 'k'); ax[1].set_xlabel(r'$R_1$ (bit per use)'); ax[1].set_ylabel(r'$R_2$ (bit per use)'); ax[1].set_xlim(0, 2); ax[1].set_ylim(0, 1.3)
fig.tight_layout(); fs.save(fig, 'ch16_more6_macbc', params={})
print('total', time.time()-t0)
