import numpy as np, figstyle as fs
plt = fs.plt
q = np.logspace(-2, 3, 300)
fig, ax = plt.subplots()
for snr, ls, c in [(100, '-', 'k'), (10, '--', 'r'), (1, '-.', 'b')]:
    ax.semilogx(q, 0.5*np.log2(1+snr/(1+q)), ls=ls, color=c, label=f'state unknown, $P/N={snr}$')
    ax.semilogx(q, np.full_like(q, 0.5*np.log2(1+snr)), ls=ls, color=c, lw=0.8, alpha=0.6, label='informed (thin, same colour)' if snr==100 else None)
ax.set_xlabel('interference-to-noise ratio $Q/N$'); ax.set_ylabel('capacity (bit per real use)')
ax.legend(loc='upper right', fontsize=8); fs.save(fig, 'ch05_more4_states', params=dict(snr=[100, 10, 1]))
print('P/N=10,Q=10N: none', 0.5*np.log2(1+10/11), 'informed', 0.5*np.log2(11))
