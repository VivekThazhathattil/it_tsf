import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq, fsolve
# ---- Blasius / Hiemenz via shooting
def shoot(rhs, c0, eta_max, extra=0):
    def F(s):
        sol = solve_ivp(rhs, [0, eta_max], [0, 0, s], rtol=1e-12, atol=1e-12); return sol.y[1, -1]-1
    return F
bl = lambda e, y: [y[1], y[2], -0.5*y[0]*y[2]]
s_b = brentq(shoot(bl, 0, 10), 0.2, 0.5, xtol=1e-14)
sol = solve_ivp(bl, [0, 12], [0, 0, s_b], rtol=1e-12, atol=1e-13, dense_output=True)
print("Blasius f''(0)=%.7f" % s_b)
for eta in (6, 8, 10):
    f, fp, fpp = sol.sol(eta); C = f-eta; print("eta=%d f-eta=%.5f  B=f''exp((eta+C)^2/4)=%.5f  (1-f')(eta+C)/(2f'')=%.4f" % (eta, C, fpp*np.exp((eta+C)**2/4), (1-fp)*(eta+C)/(2*fpp)))
print("delta*: lim(eta-f)=%.5f" % -(sol.sol(12)[0]-12))
e99 = brentq(lambda e: sol.sol(e)[1]-0.99, 3, 7); print("eta99=%.4f" % e99)
from scipy.integrate import solve_bvp
def fs_bvp(beta, emax=12):
    x = np.linspace(0, emax, 400)
    r = lambda e, y: np.vstack([y[1], y[2], -y[0]*y[2]-beta*(1-y[1]**2)])
    bc = lambda a, b: np.array([a[0], a[1], b[1]-1])
    y0 = np.vstack([x-1, np.ones_like(x)*(x>1)+x*(x<=1), np.zeros_like(x)]); y0[2,0]=0.5
    return solve_bvp(r, bc, x, y0, tol=1e-10, max_nodes=100000)
sb = fs_bvp(1.0); s_h = sb.sol(0)[2]; fH = lambda e: sb.sol(e)
print("Hiemenz f''(0)=%.5f delta*=%.5f theta=%.5f eta99=%.3f" % (s_h, -(sb.sol(12)[0]-12), quad(lambda e: fH(e)[1]*(1-fH(e)[1]), 0, 12)[0], brentq(lambda e: fH(e)[1]-0.99, 1, 5)))
print("FS f''(0): b=0 %.4f b=0.5 %.4f b=2 %.4f b=-0.19 %.4f" % tuple(fs_bvp(b).sol(0)[2] for b in (0, .5, 2, -.19)))
lo, hi = -0.1988, -0.19
bs = brentq(lambda b: fs_bvp(b).sol(0)[2]-1e-6, -0.19884, -0.19); print("beta_s approx", bs, " m_s=", bs/(2-bs))
# ---- Q1713 dimensional comparison, air nu=1.5e-5, Ue=1 m/s at x=0.01 m
nu, mu, rho = 1.5e-5, 1.8e-5, 1.2; x = 0.01; U = 1.0; a = U/x
tau_B = mu*U*np.sqrt(U/(nu*x))*s_b; tau_H = mu*a*x*np.sqrt(a/nu)*s_h
print("tau_B=%.4f Pa tau_H=%.4f Pa ratio %.2f ; delta99 B=%.3f mm H=%.3f mm" % (tau_B, tau_H, tau_H/tau_B, 4.91*np.sqrt(nu*x/U)*1e3, 2.38*np.sqrt(nu/a)*1e3))
print("same at x=0.04 m, Ue=4a... hiemenz a fixed: tau_H(4x)/tau_H(x)=4, Blasius const-U tau_B(4x)/tau_B(x)=%.2f" % 4**-0.5)
# ---- Jeffery-Hamel: F'''+(2*K*F+4a^2)F'=0, K=alpha*Re, F(0)=1,F'(0)=0,F(1)=0
def jh_rhs(a):
    return lambda e, y, K: [y[1], y[2], -(2*K*y[0]+4*a*a)*y[1]]
def jh_end(a, K, s, full=False):
    f = jh_rhs(a); sol = solve_ivp(lambda e, y: f(e, y, K), [0, 1], [1, 0, s], rtol=1e-11, atol=1e-12, dense_output=full)
    return sol if full else (sol.y[0, -1], sol.y[1, -1])
def jh_s(a, K, s0): return fsolve(lambda s: jh_end(a, K, s[0])[0], [s0], xtol=1e-12)[0]
def crit(a, K0=None):
    def eqs(v):
        K, s = v; F1, Fp1 = jh_end(a, K, s); return [F1, Fp1]
    # continuation from Stokes: s0=-(2a)^2 cos-like
    K, s = fsolve(eqs, [K0, -2.0], xtol=1e-12); return K, s
print("JH 15deg Stokes F''(0)->", jh_s(np.radians(15), 0, -2.0))
def eqs(v, a):
    K, s = v; F1, Fp1 = jh_end(a, K, s); return [F1, Fp1]
a = np.radians(15); guess = None
for K0 in (6, 10, 14):
    for s0 in (-1.5, -2.5, -4):
        v, info, ier, _ = fsolve(eqs, [K0, s0], args=(a,), full_output=True, xtol=1e-12)
        if ier == 1 and v[0] > 0: guess = v; break
    if guess is not None: break
print("15deg crit", guess, guess[0]/a)
v = guess
for deg in (15, 10, 5, 2):
    a = np.radians(deg); v = fsolve(eqs, v, args=(a,), xtol=1e-12); print("alpha=%2d deg: K_c=alpha*Re_c=%.4f Re_c=%.3f F''(0)=%.4f" % (deg, v[0], v[0]/a, v[1]))
v = guess
for deg in (20, 30, 45):
    a = np.radians(deg); v = fsolve(eqs, v, args=(a,), xtol=1e-12); print("alpha=%2d deg: K_c=alpha*Re_c=%.4f Re_c=%.3f F''(0)=%.4f" % (deg, v[0], v[0]/a, v[1]))
a = np.radians(15)
for Re in (20, 100):
    K = a*Re; ss = np.linspace(-40, 3, 431); Fv = np.array([jh_end(a, K, s)[0] for s in ss]); out = []
    for i in range(len(ss)-1):
        if Fv[i]*Fv[i+1] < 0:
            s = brentq(lambda s: jh_end(a, K, s)[0], ss[i], ss[i+1], xtol=1e-12)
            sl = jh_end(a, K, s, True); xs = np.linspace(0, 1, 2001); F = sl.sol(xs)[0]
            out.append((round(s, 3), int(np.sum(F[:-20]*F[1:-19] < 0)), round(float(sl.sol(1)[1]), 3), round(float(np.trapezoid(F, xs)), 3)))
    print("Re=%.0f: (F''(0), interior zeros, F'(1), int_0^1 F) =" % Re, out, flush=True)
# flux Reynolds number R_Q=Q/(2 nu)=Re*I, I=int_0^1 F, along the symmetric branch (continuation in Re), alpha=15deg
s = -2.046; best = (0, 0); rows = []
for Re in np.arange(0, 121, 1.0):
    K = a*Re; s = jh_s(a, K, s) if Re > 0 else s
    sl = jh_end(a, K, s, True); xs = np.linspace(0, 1, 4001); I = np.trapezoid(sl.sol(xs)[0], xs); RQ = Re*I
    rows.append((Re, s, float(sl.sol(1)[1]), RQ)); best = max(best, (RQ, Re))
print("max R_Q=%.3f at Re=%.0f" % best)
for r in rows:
    if r[0] in (0, 20, 38, 40, 60, 70, 80, 100, 120): print("Re=%.0f F''(0)=%.3f F'(1)=%.3f R_Q=%.3f" % r)
