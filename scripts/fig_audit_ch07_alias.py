import numpy as np, figstyle as fs
plt = fs.plt
fsamp = 100.; t = np.linspace(0, 0.1, 2001); k = np.arange(0, 11); tk = k/fsamp
fig, ax = plt.subplots()
ax.plot(t*1e3, np.sin(2*np.pi*90*t), 'r-', label=r'$90$ Hz sine')
ax.plot(t*1e3, -np.sin(2*np.pi*10*t), 'b--', label=r'$-\sin(2\pi\,10\,t)$ (the $10$ Hz alias)')
ax.plot(tk*1e3, np.sin(2*np.pi*90*tk), 'ko', ms=5, label=r'samples at $f_s=100$ Hz')
ax.set_xlabel(r'time $t$ (ms)'); ax.set_ylabel('signal (arb. units)')
ax.set_xticks([0, 20, 40, 60, 80, 100]); ax.set_yticks([-1, 0, 1]); ax.set_xlim(0, 100)
ax.legend(loc='upper center', ncol=1, bbox_to_anchor=(0.5, 1.32))
fs.save(fig, 'ch07_audit_alias', params=dict(f=90, fs=100))
