"""Ch27 more: Tollmien-Schlichting mechanism in plane Poiseuille flow: Reynolds stress and energy budget from the Orr-Sommerfeld eigenfunction."""
from figstyle import *
from fig27_lib import *
N = 100; D, D2, y, U, Upp = flows(N, 'poiseuille'); D4 = D2@D2; w8 = ccw(N)
def mode(Re, al):
    c, V = os_eig(Re, al, U, Upp, D, D2, D4); i = np.argmax(c.imag); return c[i], V[:, i]
def budget(Re, al):
    c, phi = mode(Re, al); u = D@phi; v = -1j*al*phi; vort = D@u*(-1)+0*u  # omega' = v_x - u_y = -(u_y)+ i al v ; with v=-i al phi: i al v = al^2 phi
    om = al**2*phi-D2@phi
    uv = 0.5*np.real(u*np.conj(v)); E = 0.25*np.sum(w8*(abs(u)**2+abs(v)**2)); P = -np.sum(w8*uv*(D@U)); Dis = np.sum(w8*0.5*abs(om)**2)/Re
    return c, u, v, uv, E, P, Dis
Re, al = 10000., 1.0; c, u, v, uv, E, P, Dis = budget(Re, al); wi = al*c.imag
print('c', c, 'wi', wi, '2wiE', 2*wi*E, 'P-D', P-Dis, 'P', P, 'D', Dis)
fig, ax = plt.subplots(1, 3, figsize=(8.2, 3.0))
s = abs(v).max(); ax[0].plot(abs(u)/s, y, 'k-', label=r'$|\hat u|$'); ax[0].plot(abs(v)/s, y, 'r--', label=r'$|\hat v|$'); ax[0].set_xlabel(r'amplitude (scaled by $\max|\hat v|$)'); ax[0].set_ylabel(r'$y/h$'); ax[0].legend(loc='center', fontsize=7)
ax[1].plot(uv/s**2, y, 'b-'); ax[1].axvline(0, color='gray', lw=0.6); ax[1].set_xlabel(r'$\langle u^\prime v^\prime\rangle/\max|\hat v|^2$'); ax[1].set_ylabel(r'$y/h$')
ax[1].plot(0*y, y, alpha=0)
Res = np.linspace(6000., 20000., 8); r = [budget(R, al) for R in Res]
ax[2].plot(Res, [q[5]/q[4] for q in r], 'k-o', ms=3, label=r'$P/E$'); ax[2].plot(Res, [q[6]/q[4] for q in r], 'r--s', ms=3, label=r'$D/E$')
ax[2].plot(Res, [2*al*q[0].imag for q in r], 'b-.^', ms=3, label=r'$2\omega_i$'); ax[2].axhline(0, color='gray', lw=0.6)
ax[2].set_xticks([6000, 10000, 14000, 18000]); ax[2].set_xlabel(r'$Re=U_{cl}h/\nu$'); ax[2].set_ylabel('rate per unit energy ($U_{cl}/h$)'); ax[2].legend(fontsize=7, loc='center right')
fig.tight_layout(); save(fig, 'ch27_more_ts', params=dict(N=N, Re=Re, alpha=al, c=complex(c), P=P, D=Dis, E=E))
