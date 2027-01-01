import numpy as np, figstyle as fs
plt = fs.plt
rng = np.random.default_rng(1)
def hb(p):
    p = np.clip(p, 1e-12, 1-1e-12); return -p*np.log2(p)-(1-p)*np.log2(1-p)
d = 0.11; C0 = 1 - hb(d); Ns = np.array([30, 100, 300, 1000, 3000, 10000]); T = 40000
m, lo, hi, th = [], [], [], []
for N in Ns:
    dh = rng.binomial(N, d, T)/N; c = 1 - hb(dh)
    m.append(c.mean()); lo.append(np.percentile(c, 2.5)); hi.append(np.percentile(c, 97.5)); th.append(C0 + 1/(2*N*np.log(2)))
    print(N, 'mean', c.mean(), 'theory mean', th[-1], 'bias', c.mean()-C0, 'sd', c.std(), 'sd1st', abs(np.log2((1-d)/d))*np.sqrt(d*(1-d)/N), '2.5-97.5', lo[-1], hi[-1])
fig, ax = plt.subplots()
ax.fill_between(Ns, lo, hi, color='0.85', label='central $95\\%$ range of $\\hat C$')
ax.semilogx(Ns, m, 'ko-', label='mean of $\\hat C$ (simulation)'); ax.semilogx(Ns, th, 'r--', label=r'$C+1/(2N\ln 2)$')
ax.axhline(C0, color='b', ls=':', label='true $C=0.5001$')
ax.set_xlabel('number of training channel uses $N$'); ax.set_ylabel(r'estimate $\hat C$ (bit per use)')
ax.legend(loc='upper right'); fs.save(fig, 'ch04_more4_estcap', params=dict(delta=d, trials=T))
N=1000; se=np.sqrt(d*(1-d)/N); u=d+1.645*se; print('upper', u, 'C lower', 1-hb(u))
for N in [100,1000]: print(N, 'se', np.sqrt(d*(1-d)/N))
