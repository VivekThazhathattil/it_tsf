import numpy as np, figstyle as fs
plt = fs.plt
def hb(p): p = np.clip(p, 1e-15, 1-1e-15); return -p*np.log2(p)-(1-p)*np.log2(1-p)
d1, d2 = 0.01, 0.3; p = np.linspace(0, 1, 401); db = (1-p)*d1 + p*d2
unk = 1 - hb(db); knw = (1-p)*(1-hb(d1)) + p*(1-hb(d2)); worst = np.full_like(p, 1-hb(d2)); worst[0] = np.nan
fig, ax = plt.subplots()
ax.plot(p, knw, 'k-', label='state known to receiver (per use)'); ax.plot(p, unk, 'r--', label='state unknown, i.i.d. per use')
ax.plot(p, worst, 'b-.', label='state fixed per block, unknown (guaranteed rate)')
ax.set_xlabel('probability $p$ of the bad state ($\\delta=0.3$)'); ax.set_ylabel('rate (bit per use)'); ax.legend(loc='upper right', fontsize=8)
fs.save(fig, 'ch04_more4_mixture', params=dict(d1=d1, d2=d2))
q = 0.5; dbar = (1-q)*d1+q*d2
print('1-h(d1)', 1-hb(d1), '1-h(d2)', 1-hb(d2), 'dbar', dbar, 'unk', 1-hb(dbar), 'known', (1-q)*(1-hb(d1))+q*(1-hb(d2)))
