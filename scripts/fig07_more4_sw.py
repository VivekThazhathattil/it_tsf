import numpy as np, itertools, figstyle as fs
plt = fs.plt
def hb(p): return -p*np.log2(p)-(1-p)*np.log2(1-p)
d = 0.05; H = hb(d)
Hm = np.array([[1,0,1,0,1,0,1],[0,1,1,0,0,1,1],[0,0,0,1,1,1,1]])   # parity-check matrix, column j = binary(j+1)
rng = np.random.default_rng(2); n = 400000
X = rng.integers(0, 2, (n, 7)); N = (rng.random((n, 7)) < d).astype(int); Y = X ^ N
sx = (X@Hm.T) % 2; sy = (Y@Hm.T) % 2; sN = sx ^ sy
pos = sN[:, 0]+2*sN[:, 1]+4*sN[:, 2]            # 0: no error, j: error at position j (1-based)
Nhat = np.zeros_like(N); idx = np.where(pos > 0)[0]; Nhat[idx, pos[idx]-1] = 1
Xhat = Y ^ Nhat; err = (Xhat != X).any(1).mean()
print('block error sim', err, 'theory', 1-(1-d)**7-7*d*(1-d)**6, 'H(X|Y)', H, 'rate syndrome', 3/7, 'sum', 3/7+1, 'H(X,Y)', 1+H)
fig, ax = plt.subplots()
# region: R1>=H(X|Y), R2>=H(Y|X), R1+R2>=H(X,Y)
pts = np.array([[H, 1], [1, H], [1.5, H], [1.5, 1.5], [H, 1.5]]); ax.fill(pts[:, 0], pts[:, 1], color='0.88', label='achievable region')
ax.plot([H, 1], [1, H], 'k-'); ax.plot([H, H], [1, 1.5], 'k-'); ax.plot([1, 1.5], [H, H], 'k-')
ax.plot([3/7], [1], 'ro', label='Hamming syndrome scheme $(3/7,\\,1)$'); ax.plot([1], [1], 'bs', label='separate lossless coding $(1,1)$')
ax.plot([H], [1], 'k^'); ax.plot([1], [H], 'k^')
ax.set_xlim(0, 1.5); ax.set_ylim(0, 1.5); ax.set_aspect('equal'); ax.set_xlabel('rate of $X$, $R_1$ (bit per symbol)'); ax.set_ylabel('rate of $Y$, $R_2$ (bit per symbol)')
ax.legend(loc='lower right', fontsize=8); fs.save(fig, 'ch07_more4_sw', params=dict(delta=d))
