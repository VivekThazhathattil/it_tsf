import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
C = lambda x: 0.5*np.log2(1+x)
p1, p2 = 10., 4.
# ---- A: BPSK MAC vs Gaussian MAC
y = np.linspace(-14, 14, 56001); dy = y[1]-y[0]
def ent_mix(means):
    f = sum(np.exp(-(y-m)**2/2)/np.sqrt(2*np.pi) for m in means)/len(means)
    return -np.sum(f*np.log2(np.maximum(f, 1e-300)))*dy
hZ = 0.5*np.log2(2*np.pi*np.e)
def bpsk_I(snr): return ent_mix([-np.sqrt(snr), np.sqrt(snr)]) - hZ
a, b = np.sqrt(p1), np.sqrt(p2)
I1, I2 = bpsk_I(p1), bpsk_I(p2)
Isum = ent_mix([s1*a+s2*b for s1 in (-1, 1) for s2 in (-1, 1)]) - hZ
print('A: BPSK I1,I2,Isum', I1, I2, Isum, ' gauss', C(p1), C(p2), C(p1+p2))
Isa = bpsk_I(p1/(1+p2))  # (not exact, Gaussian-noise approx)
# corner points of BPSK pentagon: R1=I(X1;Y)=Isum-I2 , etc
print('A: BPSK corners', Isum-I2, I2, I1, Isum-I1)
fig, ax = plt.subplots()
def pent(c1, c2, cs): return [(0, 0), (c1, 0), (c1, cs-c1), (cs-c2, c2), (0, c2), (0, 0)]
g = np.array(pent(C(p1), C(p2), C(p1+p2))); bq = np.array(pent(I1, I2, Isum))
ax.plot(g[:, 0], g[:, 1], 'k-', label='Gaussian inputs')
ax.plot(bq[:, 0], bq[:, 1], 'r--', label='BPSK inputs')
ax.plot([0, 1], [1, 0], 'b-.', lw=1, label=r'$R_1+R_2=1$ (one bit per use)')
ax.set_xlabel(r'$R_1$ (bit per use)'); ax.set_ylabel(r'$R_2$ (bit per use)'); ax.legend(loc='upper right'); ax.set_xlim(0, 1.9); ax.set_ylim(0, 1.3)
fs.save(fig, 'ch16_more5_bpsk', params=dict(p1=p1, p2=p2))
# ---- B: fairness on the pentagon
C1, C2, S = C(p1), C(p2), C(p1+p2)
cA = (C(p1/(1+p2)), C2); cB = (C1, C(p2/(1+p1)))
Req = S/2; Rtdma = C1*C2/(C1+C2); lam = (cB[0]-Req)/(cB[0]-cA[0]+0)  # check below
lam = (C1-0.9767)/(1) # placeholder
l = (cB[0]-Req)/((cB[0]-cA[0])) 
print('B: C1,C2,S', C1, C2, S, 'corners', cA, cB, 'Req', Req, 'Rtdma', Rtdma, 'timeshare weight on cornerA', l, 'check R2', l*cA[1]+(1-l)*cB[1])
pf = (2/3*S, S/3); print('B: PF w=(2,1)', pf)
tin = (C(p1/(1+p2)), C(p2/(1+p1))); print('B: TIN both', tin, sum(tin))
fig, ax = plt.subplots()
g = np.array(pent(C1, C2, S)); ax.plot(g[:, 0], g[:, 1], 'k-')
ax.plot([0, C1], [C2, 0], 'b-.', label='TDMA line')
ax.plot([0, 1.3], [0, 1.3], 'g:', lw=1)
ax.plot(*cA, 'ks', ms=5); ax.plot(*cB, 'ks', ms=5)
ax.plot(Req, Req, 'ro', label='equal rate, joint decoding'); ax.plot(Rtdma, Rtdma, 'bv', label='equal rate, TDMA')
ax.plot(*pf, 'm^', label=r'priority weights $(2,1)$'); ax.plot(*tin, 'c*', ms=8, label='both treat other as noise')
ax.set_xlabel(r'$R_1$ (bit per use)'); ax.set_ylabel(r'$R_2$ (bit per use)'); ax.legend(loc='upper right', fontsize=8); ax.set_xlim(0, 2.3); ax.set_ylim(0, 1.45)
fs.save(fig, 'ch16_more5_fair', params=dict(p1=p1, p2=p2))
# ---- C: imperfect SIC
eps = np.logspace(-3, 0, 200)
R2 = C(p2/(1+eps*p1)); R1 = C(p1/(1+p2))
fig, ax = plt.subplots()
ax.semilogx(eps, R2, 'k-', label=r'$R_2(\varepsilon)$ after imperfect cancellation')
ax.semilogx(eps, R1+R2, 'r--', label=r'sum rate $R_1+R_2$')
ax.axhline(C(p2/(1+p1)), color='b', ls='-.', lw=1, label=r'user 2 treating user 1 as noise')
for npil in (1, 10, 100):
    e = 1/(1+npil*p1); ax.plot(e, C(p2/(1+e*p1)), 'o', color='g'); ax.annotate(r'$N_p=%d$' % npil, (e, C(p2/(1+e*p1))), textcoords='offset points', xytext=(4, 6), fontsize=8)
    print('C: Np', npil, 'eps', e, 'R2', C(p2/(1+e*p1)), 'sum', R1+C(p2/(1+e*p1)))
ax.set_xlabel(r'residual fraction $\varepsilon$ of user 1 power after cancellation'); ax.set_ylabel('rate (bit per use)'); ax.legend(loc='lower left', fontsize=8); ax.set_ylim(0, 2.1)
fs.save(fig, 'ch16_more5_sic', params=dict(p1=p1, p2=p2))
for e in (0, 0.01, 0.1, 0.3, 1): print('C: eps', e, 'R2', C(p2/(1+e*p1)))
rng = np.random.default_rng(1); n = 4_000_000; e = 0.1
x1 = rng.choice([-1, 1], n); x2 = rng.choice([-1, 1], n); z = rng.standard_normal(n)
ee = np.sqrt(e)*rng.standard_normal(n)  # error of the estimated gain of user 1 (true gain 1, estimate 1+ee)
yy = a*x1+b*x2+z; ysic = yy - a*(1+ee)*x1
print('C: BER sim', np.mean(np.sign(ysic) != x2), 'pred', 0.5*__import__('math').erfc(np.sqrt(p2/(1+e*p1))/np.sqrt(2)))
# ---- D: BC slope
al = np.linspace(0, 1, 401); q1, q2 = 10., 2.5
R1b = C(al*q1); R2b = 0.5*np.log2((1+q2)/(1+al*q2)); sl = -(q2/q1)*(1+al*q1)/(1+al*q2)
print('D: slopes', [(x, -(q2/q1)*(1+x*q1)/(1+x*q2)) for x in (0, .2, .5, .8, 1)], 'C1,C2', C(q1), C(q2))
fig, ax = plt.subplots(); ax.plot(R1b, R2b, 'k-', label='Gaussian BC boundary')
ax.plot([0, C(q1)], [C(q2), 0], 'r:', label='time sharing')
for x, st, col in ((0.2, '--', 'b'), (0.5, '-.', 'c'), (0.8, (0, (5, 1, 1, 1, 1, 1)), 'm')):
    r1, r2 = C(x*q1), 0.5*np.log2((1+q2)/(1+x*q2)); s = -(q2/q1)*(1+x*q1)/(1+x*q2)
    xs = np.array([r1-0.45, r1+0.45]); ax.plot(xs, r2+s*(xs-r1), color=col, ls=st, lw=1, label=r'tangent at $\alpha=%.1f$, slope $%.3f$' % (x, s)); ax.plot(r1, r2, 'o', color=col)
ax.set_xlabel(r'$R_1$ strong user (bit per use)'); ax.set_ylabel(r'$R_2$ weak user (bit per use)'); ax.legend(fontsize=8, loc='upper right'); ax.set_xlim(0, 1.9); ax.set_ylim(0, 1.0)
fs.save(fig, 'ch16_more5_slope', params=dict(p1=q1, p2=q2))
