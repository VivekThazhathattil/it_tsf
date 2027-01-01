import numpy as np, figstyle as fs
plt = fs.plt
S = 0.6; Rt = 1.2; k = np.arange(0, 5)
chase = np.log2(1+S*k); ir = k*np.log2(1+S)
fig, ax = plt.subplots()
ax.plot(k, ir, 'r--o', label='incremental redundancy: $k\\log_2(1+S)$')
ax.plot(k, chase, 'b-.s', label='Chase combining: $\\log_2(1+kS)$')
ax.plot(k, np.full_like(k, np.log2(1+S), dtype=float), 'k:^', label='no combining (copy discarded): $\\log_2(1+S)$')
ax.axhline(Rt, color='k', lw=0.8); ax.text(0.05, Rt+0.05, 'packet rate $1.2$ bit/use', fontsize=8)
ax.set_xlabel('number of transmissions $k$'); ax.set_ylabel('information collected (bit/use)')
ax.set_xticks(k); ax.set_yticks([0, 0.68, 1.2, 2, 2.72]); ax.set_yticklabels(['0', '0.68', '1.2', '2', '2.72']); ax.set_xlim(0, 4); ax.legend(fontsize=8, loc='upper left')
fs.save(fig, 'ch05_harq', params=dict(S=S, packet_rate=Rt))
