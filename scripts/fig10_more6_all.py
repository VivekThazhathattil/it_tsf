import numpy as np, figstyle as fs
from scipy.special import erf
from scipy.integrate import solve_ivp, cumulative_trapezoid as cumtrapz
from scipy.optimize import curve_fit
plt = fs.plt
rng = np.random.default_rng(11)
# ---- A hot-wire rectification
I = np.linspace(0.05, 1.5, 30); U = 1.0
def Eabs(U, s): return s*np.sqrt(2/np.pi)*np.exp(-U**2/(2*s**2))+U*erf(U/(s*np.sqrt(2)))
n = 2_000_000; g = rng.standard_normal(n); g2 = rng.standard_normal(n)
mean_a = Eabs(U, I); var_a = (U**2+I**2)-mean_a**2
mean_b = []; rms_b = []
for s in I:
    sp = np.sqrt((U+s*g)**2+(s*g2)**2); mean_b.append(sp.mean()); rms_b.append(sp.std())
mean_b = np.array(mean_b); rms_b = np.array(rms_b)
for s in (0.1, 0.3, 0.5, 1.0):
    k = np.argmin(abs(I-s)); print('I', I[k], 'mean |u| bias %', 100*(mean_a[k]-1), 'rms bias %', 100*(np.sqrt(var_a[k])/I[k]-1), 'speed sqrt(u^2+v^2) mean bias %', 100*(mean_b[k]-1), 'rms bias %', 100*(rms_b[k]/I[k]-1))
sMC = I[14]; print('MC check |u| mean at I', sMC, np.abs(U+sMC*g).mean(), Eabs(U, sMC), 'frac reversed', np.mean(U+sMC*g < 0), 'theory', 0.5*(1+erf(-U/(sMC*np.sqrt(2)))))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1)); ax[0].plot(I, mean_a, 'k-', label='$\\langle|u|\\rangle/U$'); ax[0].plot(I, mean_b, 'r--', label='$\\langle\\sqrt{u^2+v^2}\\rangle/U$'); ax[0].axhline(1, color='b', ls=':')
ax[0].set_xlabel('true intensity $\\sigma/U$'); ax[0].set_ylabel('measured mean / true mean'); ax[0].legend()
ax[1].plot(I, np.sqrt(var_a)/I, 'k-', label='rms, $|u|$'); ax[1].plot(I, rms_b/I, 'r--', label='rms, $\\sqrt{u^2+v^2}$'); ax[1].axhline(1, color='b', ls=':'); ax[1].set_xlabel('true intensity $\\sigma/U$'); ax[1].set_ylabel('measured rms / true rms'); ax[1].legend(); fig.tight_layout(); fs.save(fig, 'ch10_more6_hotwire')
# ---- B plume
al = 0.1; F0 = 9.81*1e4/(1.2*1005*293); beta = 6*al/5; A = (3*F0/(4*np.pi*beta**2))**(1/3); C = 4/3*A*A; print('F0', F0, 'beta', beta, 'A', A, 'C', C)
for z in (2, 5, 10): print('z', z, 'b', beta*z, 'w', A*z**(-1/3), "g'", C*z**(-5/3), 'dT K', C*z**(-5/3)*293/9.81, 'Q', np.pi*(beta*z)**2*A*z**(-1/3))
def rhs(z, s): Q, M, F = s; b = np.sqrt(Q**2/(np.pi*M)); w = M/Q; gp = F/Q; return [2*np.pi*al*b*w, np.pi*b**2*gp, 0]
z0 = 0.2; b0 = 0.1; w0 = 1.0; gp0 = F0/(np.pi*b0**2*w0); s0 = [np.pi*b0**2*w0, np.pi*b0**2*w0**2, F0]
sol = solve_ivp(rhs, [z0, 30], s0, dense_output=True, rtol=1e-10, atol=1e-12); zz = np.logspace(np.log10(z0), np.log10(30), 200); Q, M, F = sol.sol(zz); b = np.sqrt(Q**2/(np.pi*M)); w = M/Q; gp = F/Q
print('source Gamma-like: M^2 /(F Q) ratio  ', M[0]**2/(F[0]*Q[0]) if False else (s0[1]**2)/(s0[2]*s0[0]**1))
for z in (1, 5, 20): k = np.argmin(abs(zz-z)); print('ODE z', zz[k], 'b/pure', b[k]/(beta*zz[k]), 'w/pure', w[k]/(A*zz[k]**(-1/3)), "g'/pure", gp[k]/(C*zz[k]**(-5/3)))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1)); ax[0].loglog(zz, w, 'k-', label='ODE, $w$ (m/s)'); ax[0].loglog(zz, A*zz**(-1/3), 'k:', label='$z^{-1/3}$ law'); ax[0].loglog(zz, gp, 'r-', label="ODE, $g'$ (m/s$^2$)"); ax[0].loglog(zz, C*zz**(-5/3), 'r:', label='$z^{-5/3}$ law')
ax[0].set_xlabel('height $z$ (m)'); ax[0].set_ylabel('$w$ and $g^\\prime$'); ax[0].legend(fontsize=8)
ax[1].plot(zz, b, 'b-', label='ODE'); ax[1].plot(zz, beta*zz, 'b:', label='$b=6\\alpha z/5$'); ax[1].set_xlabel('height $z$ (m)'); ax[1].set_ylabel('plume radius $b$ (m)'); ax[1].legend(); fig.tight_layout(); fs.save(fig, 'ch10_more6_plume')
# ---- C plane-jet shear stress from mean profile
eta = np.linspace(0, 6, 1201)
def tau_formula(f, c): F = cumtrapz(f, eta, initial=0); return -(c/2)*F*f
c = 0.12; fG = np.exp(-eta**2); fS = 1/np.cosh(eta)**2
# direct numeric check: build U(x,y)=a x^-1/2 f(y/(c x)), compute tau = int_0^y (U U_x + V U_y) dy'
a = 1.0; x0 = 10.0; ys = eta*c*x0; 
def Ufun(x, y, prof): return a*x**-0.5*prof(y/(c*x))
for nm, prof, f in (('Gauss', lambda e: np.exp(-e**2), fG), ('sech2', lambda e: 1/np.cosh(e)**2, fS)):
    h = 1e-4*x0; Ux = (Ufun(x0+h, ys, prof)-Ufun(x0-h, ys, prof))/(2*h); Uc0 = Ufun(x0, ys, prof)
    Vv = -cumtrapz(Ux, ys, initial=0); Uy = np.gradient(Uc0, ys); adv = Uc0*Ux+Vv*Uy; tau_num = cumtrapz(adv, ys, initial=0)/(a*a/x0)
    tf = tau_formula(f, c)*1.0; print(nm, 'max |tau|/(U_c^2)', np.abs(tf).max(), 'numeric', np.abs(tau_num).max(), 'max abs diff', np.abs(tf-tau_num).max())
    if nm == 'Gauss': tauG = tf; tauGn = tau_num
    else: tauS = tf; tauSn = tau_num
Uy_G = -2*eta*fG; nuG = np.where(eta > 1e-6, tauG/np.where(abs(Uy_G) > 1e-12, Uy_G, 1)*1, 0)  # nu_t / (U_c delta)
nuS = tauS/(-2*fS*np.tanh(eta)+1e-300)
for e0 in (0.1, 0.5, 1, 1.5, 2): k = np.argmin(abs(eta-e0)); print('eta', e0, 'nu_t/(Uc delta) Gauss', nuG[k], 'sech2', nuS[k])
print('constant-nu_t value c/4 =', c/4, ' Gauss centre c/4 too; edge ratio at eta=1.5', nuG[np.argmin(abs(eta-1.5))]/(c/4))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1)); ax[0].plot(eta, -tauG, 'k-', label='Gaussian $f$'); ax[0].plot(eta[::40], -tauGn[::40], 'ko', ms=3); ax[0].plot(eta, -tauS, 'r--', label='$f=\\mathrm{sech}^2$'); ax[0].plot(eta[::40], -tauSn[::40], 'rs', ms=3)
ax[0].set_xlabel('$\\eta=y/\\delta$'); ax[0].set_ylabel("$-\\overline{u'v'}/U_c^2$ (negative of shear stress)"); ax[0].set_ylabel("$\\overline{u'v'}/U_c^2$"); ax[0].legend()
ax[1].plot(eta[1:], nuG[1:]/(c/4), 'k-', label='Gaussian $f$'); ax[1].plot(eta[1:], nuS[1:]/(c/4), 'r--', label='$f=\\mathrm{sech}^2$'); ax[1].set_xlim(0, 2.5); ax[1].set_ylim(0, 1.3); ax[1].set_xlabel('$\\eta=y/\\delta$'); ax[1].set_ylabel('$\\nu_t/(cU_c\\delta/4)$'); ax[1].legend(); fig.tight_layout(); fs.save(fig, 'ch10_more6_shear')
# ---- D Goertler
sig = np.sqrt(np.pi)/0.16; U2 = 10.0; xx = 1.0; nu = 1.5e-5
print('sigma', sig, 'nu_t/(x U)', 1/(4*sig**2), 'nu_t m2/s', xx*U2/(4*sig**2), 'ratio to nu', xx*U2/(4*sig**2)/nu, 'delta_omega', np.sqrt(np.pi)*xx/sig)
yv = np.linspace(-0.6, 0.6, 1201); et = sig*yv/xx; ug = 0.5*(1+erf(et)); dg = np.gradient(ug, yv).max(); th = 0.5*(1+np.tanh(yv*dg*2)); print('max |erf - tanh| (matched slope)', np.abs(ug-th).max(), 'tanh arg slope', dg*2)
# marching check: u_x*(U/2)= nu_t u_yy with nu_t=x U/(4 sig^2): Crank-Nicolson from x1 to x2
Ns = 2401; yg = np.linspace(-1.2, 1.2, Ns); dy = yg[1]-yg[0]; x1, x2 = 1.0, 2.0; u = 0.5*(1+erf(sig*yg/x1)); xcur = x1; nst = 400; dxs = (x2-x1)/nst
from scipy.linalg import solve_banded
for _ in range(nst):
    xm = xcur+dxs/2; r = (xm/(4*sig**2))*2/ 1.0*dxs/dy**2   # nu_t/(U/2)*dx/dy^2 with U=1 normalisation: nu_t = xm/(4 sig^2), U/2=0.5
    r = (xm/(4*sig**2))/0.5*dxs/dy**2
    ab = np.zeros((3, Ns)); ab[0, 1:] = -r/2; ab[1] = 1+r; ab[2, :-1] = -r/2
    rhs_ = u.copy(); rhs_[1:-1] += r/2*(u[2:]-2*u[1:-1]+u[:-2]); rhs_[0] = 0; rhs_[-1] = 1; ab[1, 0] = 1; ab[0, 1] = 0; ab[1, -1] = 1; ab[2, -2] = 0
    u = solve_banded((1, 1), ab, rhs_); xcur += dxs
print('CN marching max error vs erf at x=2:', np.abs(u-0.5*(1+erf(sig*yg/x2))).max())
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1)); ax[0].plot(et, ug, 'k-', label='error function'); ax[0].plot(et, th, 'r--', label='tanh, same maximum slope'); ax[0].set_xlim(-3, 3); ax[0].set_xlabel('$\\eta=\\sigma y/x$'); ax[0].set_ylabel('$(U-U_1)/\\Delta U$'); ax[0].legend()
ax[1].plot(yg, 0.5*(1+erf(sig*yg/x2)), 'k-', label='exact $x=2$ m'); ax[1].plot(yg[::60], u[::60], 'bo', ms=3, label='numerical march from $x=1$ m'); ax[1].plot(yg, 0.5*(1+erf(sig*yg/x1)), 'g:', label='start $x=1$ m'); ax[1].set_xlim(-0.6, 0.6); ax[1].set_xlabel('$y$ (m)'); ax[1].set_ylabel('$(U-U_1)/\\Delta U$'); ax[1].legend(fontsize=7, loc='upper left'); fig.tight_layout(); fs.save(fig, 'ch10_more6_gortler')
# ---- IV1 self-similarity check
x0t = 3.0; B = 6.0; cj = 0.11; xs = np.array([15, 20, 30, 40, 50, 60.]); r = np.linspace(0, 12, 60)
def prof(xd, r_): Uc = B/(xd-x0t); b = cj*(xd-x0t); return Uc*np.exp(-(r_/b)**2)
data = {}; Ucf = []; bf = []
for xd in xs:
    ru = r*(xd/20)**0.5+0*r; rr = np.linspace(0, 2.5*cj*(xd-x0t), 40); u = prof(xd, rr)*(1+0.02*rng.standard_normal(rr.size)); data[xd] = (rr, u)
    p, _ = curve_fit(lambda q, Uc, b: Uc*np.exp(-(q/b)**2), rr, u, p0=[B/(xd-x0t), cj*(xd-x0t)]); Ucf.append(p[0]); bf.append(p[1])
Ucf = np.array(Ucf); bf = np.array(bf); p1 = np.polyfit(xs, 1/Ucf, 1); p2 = np.polyfit(xs, bf, 1)
print('1/Uc slope', p1[0], 'intercept x0', -p1[1]/p1[0], ' b slope', p2[0], 'x0', -p2[1]/p2[0], ' true x0 3, slope', 1/B, cj)
def collapse_spread(x0g, expo):
    ys = []
    for xd in xs:
        rr, u = data[xd]; eta_ = rr/(cj*(xd-x0g)) if expo else rr/(cj*xd); ys.append(np.interp(np.linspace(0, 2, 40), eta_, u/(u[:3].mean())))
    ys = np.array(ys); return ys.std(0).mean()
print('collapse scatter right x0=3:', collapse_spread(3.0, True), ' wrong x0=0:', collapse_spread(0.0, False))
fig, ax = plt.subplots(1, 3, figsize=(9.6, 3.0)); cols = ['k', 'r', 'b', 'c', 'm', 'g']
for xd, cc in zip(xs, cols):
    rr, u = data[xd]; ax[0].plot(rr, u, cc+'.', ms=3, label=f'$x/d={xd:.0f}$'); ax[1].plot(rr/(cj*xd), u/(u[:3].mean()), cc+'.', ms=3); ax[2].plot(rr/(cj*(xd-x0t)), u/(u[:3].mean()), cc+'.', ms=3)
ax[0].set_xlabel('$r/d$'); ax[0].set_ylabel('$U/U_j$'); ax[0].legend(fontsize=7); ax[1].set_xlabel('$r/(0.11\\,x)$ (origin at nozzle)'); ax[1].set_ylabel('$U/U_c$'); ax[2].set_xlabel('$r/[0.11\\,(x-x_0)]$ (fitted origin)'); ax[2].set_ylabel('$U/U_c$'); fig.tight_layout(); fs.save(fig, 'ch10_more6_collapse')
# ---- IV2 entrainment
cj = 0.11; Re = np.array([100, 1000, 1e4, 1e5]); xd = np.linspace(1, 60, 60)
print('turbulent Q/Q0 = 2 sqrt2 c x/d =', 2*np.sqrt(2)*cj, '* x/d ; at x/d=50:', 2*np.sqrt(2)*cj*50, ' alpha=c/2 =', cj/2)
print('laminar Q/Q0 = 32 x/(d Re): Re=100', 32/100, 'Re=1e4', 32/1e4, ' ratio turb/lam = ', 2*np.sqrt(2)*cj*1e0/(32)*Re)
print('Re at which equal', 32/(2*np.sqrt(2)*cj))
fig, ax = plt.subplots(); ax.plot(xd, 2*np.sqrt(2)*cj*xd, 'k-', label='turbulent, $0.31\\,x/d$')
for R, st in ((100, 'r--'), (1000, 'b-.')): ax.plot(xd, 32*xd/R, st, label=f'laminar, $32\\,x/(d\\,\\mathrm{{Re}})$, Re$=${R}')
ax.set_yscale('log'); ax.set_xlabel('$x/d$'); ax.set_ylabel('volume flux $Q/Q_0$'); ax.set_ylim(0.05, 30); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch10_more6_entrain')
# check laminar Q = 8 pi nu x numerically
J = 1.0; rho = 1.0; nu_ = 0.01; xq = 5.0; rg = np.linspace(0, 400, 400001); xi = np.sqrt(3*J/(16*np.pi*rho))*rg/(nu_*xq); uL = 3*J/(8*np.pi*rho*nu_*xq)/(1+xi**2/4)**2
print('laminar Q numeric', np.trapz(2*np.pi*rg*uL, rg), '8 pi nu x', 8*np.pi*nu_*xq, ' J check', np.trapz(2*np.pi*rg*rho*uL**2, rg))
