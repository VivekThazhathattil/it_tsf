"""1-D acoustics p_t+u_x=0, u_t+p_x=0 (c=1): reflection of a pulse at the outflow for different boundary treatments (ch15 more2)."""
from figstyle import *
import sys
L = 10.0; h = float(sys.argv[1]) if len(sys.argv)>1 else 0.02; N = int(L/h)+1; x = np.linspace(0, L, N); xp = 5.0; dt = 0.005; Tend = 16.0
def run(bc, Uc=0.1, Ls=2.0, smax=2.0):
    p = np.exp(-((x-3.0)/0.4)**2); u = p.copy()
    sig = np.where(x > L-Ls, smax*((x-(L-Ls))/Ls)**2, 0.0) if bc == 'sponge' else 0*x
    def rhs(p, u):
        dp = np.zeros_like(p); du = np.zeros_like(u)
        dp[1:-1] = -(u[2:]-u[:-2])/(2*h); du[1:-1] = -(p[2:]-p[:-2])/(2*h)
        # left: non-reflecting (incoming right-going w+=p+u set to 0 -> u=-p ), use characteristic one-sided
        dpl = -(u[1]-u[0])/h; dul = -(p[1]-p[0])/h
        # left-going wave w-=p-u obeys w-_t = w-_x ; w+_t=-w+_x with w+=0 at x=0
        wm = p-u; wmx = (wm[1]-wm[0])/h; dwm = wmx; dp[0] = dwm/2; du[0] = -dwm/2
        # right boundary
        if bc == 'dirichlet':      # p=0
            dp[-1] = 0.0; du[-1] = -(p[-1]-p[-2])/h
        elif bc == 'convective':   # q_t + Uc q_x = 0 for p and u
            dp[-1] = -Uc*(p[-1]-p[-2])/h; du[-1] = -Uc*(u[-1]-u[-2])/h
        elif bc == 'char':         # incoming w- = p-u = 0 ; outgoing w+ = p+u : w+_t = -w+_x
            wp = p+u; dwp = -(wp[-1]-wp[-2])/h; dp[-1] = dwp/2; du[-1] = dwp/2
        elif bc == 'sponge':       # wall (u=0) at the end, damping in the zone
            du[-1] = 0.0; dp[-1] = -(u[-1]-u[-2])/h*1.0
        return dp-sig*p, du-sig*u
    rec = []; ip = int(round(xp/h))
    for n in range(int(Tend/dt)):
        a = rhs(p, u); b = rhs(p+dt*a[0]/2, u+dt*a[1]/2); c = rhs(p+dt*b[0]/2, u+dt*b[1]/2); d = rhs(p+dt*c[0], u+dt*c[1])
        p = p+dt*(a[0]+2*b[0]+2*c[0]+d[0])/6; u = u+dt*(a[1]+2*b[1]+2*c[1]+d[1])/6
        if bc == 'dirichlet': p[-1] = 0.0
        if bc == 'sponge': u[-1] = 0.0
        rec.append(((n+1)*dt, p[ip]))
    return np.array(rec)
cases = [('dirichlet', 'fixed $p=0$', 'k', '-'), ('convective', r'convective, $U_c/c=0.1$', 'r', '--'), ('char', 'characteristic', 'b', '-.'), ('sponge', 'sponge, $\\sigma_{\\max}=2,\\ L_s=2$', 'g', ':')]
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.0)); out = {}
for bc, lab, c, ls in cases:
    r = run(bc); out[bc] = r; t = r[:, 0]; pp = r[:, 1]
    inc = pp[t < 7].max(); ref = pp[t > 7]; Rm = ref[np.argmax(np.abs(ref))]
    print(bc, 'incident max', inc, 'reflected (largest |p| after t=7)', Rm, 'R=', Rm/inc)
    ax[0].plot(t, pp, c, ls=ls, label=lab)
ax[0].set_xlabel('$t$'); ax[0].set_ylabel(r'$p(x=5,t)$'); ax[0].legend(fontsize=7.5, loc='lower left'); ax[0].set_ylim(-1.1, 1.3)
Ls_list = np.array([0.5, 1.0, 1.5, 2.0, 2.5, 3.0]); Rs = []
for Ls in Ls_list:
    r = run('sponge', Ls=Ls); t = r[:, 0]; pp = r[:, 1]; ref = pp[t > 7]; Rs.append(abs(ref[np.argmax(np.abs(ref))])/pp[t < 7].max())
Lf = np.linspace(0.4, 3.1, 50); ax[1].semilogy(Lf, np.exp(-2*2.0*Lf/3), 'k', label=r'$\exp(-2\sigma_{\max}L_s/3c)$'); ax[1].semilogy(Ls_list, Rs, 'go', label='simulation')
ax[1].set_xlabel(r'sponge thickness $L_s$'); ax[1].set_ylabel(r'$|R|$'); ax[1].legend(fontsize=8)
print('sponge R', dict(zip(Ls_list, np.round(Rs, 4))))
for hh in (0.02,):
    pass
fig.tight_layout(); save(fig, 'ch15_more2_outflow', params=dict(h=h, dt=dt))
