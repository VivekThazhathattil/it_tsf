import numpy as np, figstyle as fs
from scipy.integrate import solve_ivp
plt = fs.plt
a, D, s0 = 1.0, 0.01, 0.1          # strain rate, diffusivity, initial std; s0^2 = D/a
A = np.array([[a, 0], [0, -a]])
def hbits(S): return 0.5*np.log2((2*np.pi*np.e)**2*np.linalg.det(S))
def sol(Dv, strain=True):
    Am = A if strain else np.zeros((2, 2))
    f = lambda t, y: (Am@y.reshape(2, 2)+y.reshape(2, 2)@Am.T+2*Dv*np.eye(2)).ravel()
    return solve_ivp(f, [0, 6], (s0**2*np.eye(2)).ravel(), t_eval=np.linspace(0, 6, 241), rtol=1e-10, atol=1e-14)
res = {k: sol(*v) for k, v in dict(strain_D=(D, True), strain_noD=(0.0, True), diff_only=(D, False)).items()}
fig, ax = plt.subplots()
for (k, r), (ls, c, lab) in zip(res.items(), [('-', 'k', 'strain and diffusion'), ('--', 'r', 'strain only ($D=0$)'), ('-.', 'b', 'diffusion only ($a=0$)')]):
    ax.plot(r.t, [hbits(y.reshape(2, 2)) for y in r.y.T], ls=ls, color=c, label=lab)
ax.set_xlabel('time $t$ (in units of $1/a$)'); ax.set_ylabel('differential entropy $h$ (bit)'); ax.legend(loc='center right', fontsize=8)
fs.save(fig, 'ch06_more4_strain', params=dict(a=a, D=D, s0=s0))
r = res['strain_D']; t = r.t; h = np.array([hbits(y.reshape(2, 2)) for y in r.y.T])
dh = np.gradient(h, t); J = np.array([np.trace(np.linalg.inv(y.reshape(2, 2))) for y in r.y.T])
print('h0', h[0], 'h(t=6)', h[-1], 'rate late', dh[-30:].mean(), 'a log2e', a/np.log(2))
i = 80; print('t', t[i], 'dh/dt numeric (bit)', dh[i], 'D*J*log2e', D*J[i]/np.log(2))
S = r.y[:, i].reshape(2, 2); print('Sigma at t=2', S[0, 0], S[1, 1], 'analytic', 2*D/a*np.exp(2*a*t[i])-D/a, D/a)
rng = np.random.default_rng(0); n = 200000; p = s0*rng.standard_normal((n, 2)); dt = 1e-3
for _ in range(int(t[i]/dt)): p = p + np.c_[a*p[:, 0], -a*p[:, 1]]*dt + np.sqrt(2*D*dt)*rng.standard_normal((n, 2))
print('MC var', p.var(0))
print('h at t=2, 4, 6 with D', h[80], h[160], h[240], 'diff only', hbits(res['diff_only'].y[:, 80].reshape(2, 2)), hbits(res['diff_only'].y[:, 240].reshape(2, 2)), 'no D', hbits(res['strain_noD'].y[:, 240].reshape(2, 2)))
