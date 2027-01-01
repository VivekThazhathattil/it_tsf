import numpy as np, itertools, figstyle as fs
plt = fs.plt
def hb(p): p = np.clip(p, 1e-15, 1-1e-15); return -p*np.log2(p)-(1-p)*np.log2(1-p)
G = np.array([[1,0,0,0,1,1,0],[0,1,0,0,1,0,1],[0,0,1,0,0,1,1],[0,0,0,1,1,1,1]])
cw = np.array([(np.array(u) @ G) % 2 for u in itertools.product([0,1], repeat=4)])
ys = np.array(list(itertools.product([0,1], repeat=7)))
d = 0.05; C = 1 - hb(d)
dist = (ys[:, None, :] != cw[None, :, :]).sum(2)           # 128 x 16
P = d**dist * (1-d)**(7-dist)                              # P(y|w)
Py = P.mean(1); Pw_y = P/(16*Py[:, None])
Hy = -(Py*np.log2(Py)).sum(); Hyw = 7*hb(d); I = Hy - Hyw
HWgY = -(Py[:, None]*Pw_y*np.log2(Pw_y)).sum()
Pe = 1 - (Py*Pw_y.max(1)).sum()
print('H(Y)', Hy, 'H(Y|W)', Hyw, 'I', I, 'H(W|Y)', HWgY, '4-I', 4-I, 'Pe', Pe, 'nC', 7*C, 'Fano rhs at Pe', hb(Pe)+Pe*np.log2(15))
pp = np.linspace(0, 1, 2000); F = hb(pp)+pp*np.log2(15)
Pmin = pp[np.argmax(F >= HWgY)]; print('Pmin Fano', Pmin)
nC = 7*C; print('weak converse Pe >=', 1 - (nC+1)/4)
fig, ax = plt.subplots()
ax.plot(pp, F, 'k-', label=r'$h_b(P_e)+P_e\log_2 15$'); ax.axhline(HWgY, color='r', ls='--', label=r'exact $H(W|Y^7)$')
ax.axvline(Pe, color='b', ls='-.', label=r'exact ML $P_e$'); ax.axvline(Pmin, color='g', ls=':', label='smallest $P_e$ allowed by Fano')
ax.set_xlim(0, 0.4); ax.set_ylim(0, 2.2); ax.set_xlabel('block-error probability $P_e$'); ax.set_ylabel('bit'); ax.legend(loc='center right', fontsize=8)
fs.save(fig, 'ch05_more4_hamfano', params=dict(delta=d))
