from figstyle import *
t = np.linspace(0.02, 3, 600)
def fa(t, a):
    if abs(a) < 1e-9: return -np.log(t)+t-1
    if abs(a-1) < 1e-9: return t*np.log(t)-t+1
    return (t**a-1-a*(t-1))/(a*(a-1))
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.9))
sty = [(-1, 'k', '-'), (0, 'r', '--'), (0.5, 'b', '-.'), (1, 'c', ':'), (2, 'm', (0, (5, 1, 1, 1, 1, 1))), (3, 'g', (0, (1, 1)))]
for a, c, l in sty: ax[0].plot(t, fa(t, a), color=c, ls=l, label=r'$\alpha=%g$' % a)
ax[0].set_ylim(0, 2.5); ax[0].set_xlim(0, 3); ax[0].set_xlabel(r'$t=P/Q$'); ax[0].set_ylabel(r'$f_\alpha(t)$'); ax[0].legend(fontsize=7, ncol=2, loc='upper center')
ax[0].set_xticks([0, 1, 2, 3]); ax[0].set_yticks([0, 0.5, 1, 1.5, 2, 2.5])
# linear shift invariance: f and f + c(t-1) give same D_f
p = np.array([0.5, 0.3, 0.2]); q = np.array([0.2, 0.3, 0.5])
cs = np.linspace(-3, 3, 61)
f = lambda t: t*np.log(t)
Dv = [np.sum(q*(f(p/q)+c*(p/q-1))) for c in cs]
ax[1].plot(cs, Dv, 'r-', label=r'$D_{f_c}(P\|Q)$ with $f_c=t\ln t+c(t-1)$')
ax[1].plot(cs, [np.sum(q*f(p/q)+c*0*q) for c in cs], 'k--', lw=0.8, label=r'$D(P\|Q)$ (nats)')
# scaling by non-linear change: 'wrong' correction, adding c(t-1)^2
Dq = [np.sum(q*(f(p/q)+c*(p/q-1)**2)) for c in cs]
ax[1].plot(cs, Dq, 'b-.', label=r'$f=t\ln t+c(t-1)^2$ (changes $D_f$)')
ax[1].set_xlabel(r'$c$'); ax[1].set_ylabel(r'$D_f(P\|Q)$ (nats)'); ax[1].legend(fontsize=7, loc='upper left'); ax[1].set_xlim(-3, 3); ax[1].set_xticks([-3, -2, -1, 0, 1, 2, 3]); ax[1].set_ylim(0, 2.5); ax[1].set_yticks([0, 0.5, 1, 1.5, 2, 2.5])
fig.tight_layout(); save(fig, 'ch03_fgen', params=dict(P=p.tolist(), Q=q.tolist()))
print(np.sum(q*f(p/q)))
