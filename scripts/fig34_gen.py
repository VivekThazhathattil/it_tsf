"""ch34 section 3: autoencoder vs PCA, ELBO, GAN, flows, diffusion."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.stats import norm
LS = fs.LS; rng = np.random.default_rng(2)
class MLP:
    def __init__(s, sizes, rng):
        s.W = [rng.normal(size=(a, b))*np.sqrt(1/a) for a, b in zip(sizes[:-1], sizes[1:])]; s.b = [np.zeros(b) for b in sizes[1:]]
        s.m = [np.zeros_like(p) for p in s.W+s.b]; s.v = [np.zeros_like(p) for p in s.W+s.b]; s.t = 0
    def fwd(s, X):
        s.h = [X]
        for i, (W, b) in enumerate(zip(s.W, s.b)):
            z = s.h[-1]@W+b; s.h.append(np.tanh(z) if i < len(s.W)-1 else z)
        return s.h[-1]
    def step(s, dy, lr=3e-3):
        gW, gb = [], []; d = dy
        for i in reversed(range(len(s.W))):
            gW.insert(0, s.h[i].T@d); gb.insert(0, d.sum(0))
            if i > 0: d = (d@s.W[i].T)*(1-s.h[i]**2)
        P = s.W+s.b; G = gW+gb; s.t += 1
        for k, (p, g) in enumerate(zip(P, G)):
            s.m[k] = 0.9*s.m[k]+0.1*g; s.v[k] = 0.999*s.v[k]+0.001*g*g
            p -= lr*(s.m[k]/(1-0.9**s.t))/(np.sqrt(s.v[k]/(1-0.999**s.t))+1e-8)
# ---- autoencoder vs PCA on a curved arc
th = rng.uniform(-2.0, 2.0, 1500); X = np.c_[np.cos(th), np.sin(th)]+0.01*rng.normal(size=(1500, 2)); Xt = np.c_[np.cos(tt := rng.uniform(-2, 2, 500)), np.sin(tt)]+0.01*rng.normal(size=(500, 2))
mu = X.mean(0); U, S, Vt = np.linalg.svd(X-mu, full_matrices=False); pc1 = lambda A: (A-mu)@Vt[0][:, None]@Vt[0][None]+mu
print('PCA energy fractions', S**2/np.sum(S**2), 'PCA1 test mse', np.mean((pc1(Xt)-Xt)**2)*2, 'noise floor (2 comps)', 2*0.01**2)
enc = MLP([2, 32, 1], rng); dec = MLP([1, 32, 2], rng)
for it in range(8000):
    z = enc.fwd(X); xh = dec.fwd(z); dxh = 2*(xh-X)/len(X);
    # backprop through decoder then encoder
    # manual: use step to update decoder but need grad wrt its input first
    Wd0 = [w.copy() for w in dec.W]; d_ = dxh
    for i in reversed(range(len(dec.W))):
        if i > 0: d_ = (d_@Wd0[i].T)*(1-dec.h[i]**2)
    dz = d_@Wd0[0].T
    dec.step(dxh); enc.step(dz)
ae = dec.fwd(enc.fwd(Xt)); mse_ae = np.mean((ae-Xt)**2)*2; print('AE1 test mse', mse_ae)
fig, ax = plt.subplots(1, 2, figsize=(7.8, 3.2))
ax[0].plot(*Xt.T, '.', color='0.7', ms=2, label='data'); o = np.argsort(tt); ax[0].plot(*pc1(Xt)[o].T, 'r--', label='1 PCA mode'); tg = np.linspace(-2, 2, 300); ag = dec.fwd(enc.fwd(np.c_[np.cos(tg), np.sin(tg)]))
ax[0].plot(*ag.T, 'k-', label='autoencoder, 1 latent'); ax[0].set_xlabel('$x_1$'); ax[0].set_ylabel('$x_2$'); ax[0].legend(fontsize=7, loc='center'); ax[0].set_aspect('equal')
zz = enc.fwd(np.c_[np.cos(tt), np.sin(tt)]); ax[1].plot(tt, zz, 'k.', ms=2); ax[1].set_xlabel('arc angle $\\theta$ of the sample'); ax[1].set_ylabel('learned latent $z$')
fig.tight_layout(); fs.save(fig, 'ch34_ae')
print('latent monotone in theta:', np.corrcoef(np.argsort(np.argsort(tt)), np.argsort(np.argsort(zz[:, 0])))[0, 1])
# ---- ELBO in a linear Gaussian model
s2 = 0.5; xo = 1.5; logpx = norm.logpdf(xo, 0, np.sqrt(1+s2)); pm = xo/(1+s2); pv = s2/(1+s2)
def elbo(m, s): return -0.5*np.log(2*np.pi*s2)-((xo-m)**2+s**2)/(2*s2)-0.5*(m**2+s**2-1-2*np.log(s))
kl_q_post = lambda m, s: np.log(np.sqrt(pv)/s)+(s**2+(m-pm)**2)/(2*pv)-0.5
print('log p(x)', logpx, 'post mean,var', pm, pv, 'ELBO at posterior', elbo(pm, np.sqrt(pv)))
mm, ss = np.meshgrid(np.linspace(0, 1.6, 200), np.linspace(0.2, 1.4, 200)); E = elbo(mm, ss)
print('identity check', elbo(0.3, 0.9), logpx-kl_q_post(0.3, 0.9), 'ELBO at q=prior N(0,1)', elbo(0, 1), 'gap', logpx-elbo(0, 1))
# gradient estimators of d/dm E_q[f(z)], f=-(x-z)^2/(2 s2), q=N(m,s^2)
m0, s0 = 0.3, 0.9; ex = (xo-m0)/s2; Ss = [1, 4, 16, 64, 256]; sd_r, sd_s = [], []
for Sn in Ss:
    R = []; Q = []
    for _ in range(4000):
        e = rng.normal(size=Sn); z = m0+s0*e; R.append(np.mean((xo-z)/s2)); Q.append(np.mean(-(xo-z)**2/(2*s2)*(z-m0)/s0**2))
    sd_r.append(np.std(R)); sd_s.append(np.std(Q)); assert abs(np.mean(R)-ex) < 0.1 and abs(np.mean(Q)-ex) < 0.2
print('exact grad', ex, 'sd reparam', np.round(sd_r, 3), 'sd score', np.round(sd_s, 3))
fig, ax = plt.subplots(1, 2, figsize=(7.8, 3.2))
cs = ax[0].contour(mm, ss, E, levels=np.linspace(E.max()-3, E.max(), 8), colors='0.5', linewidths=0.7); ax[0].plot(pm, np.sqrt(pv), 'r*', ms=10, label='exact posterior'); ax[0].plot(0, 1, 'bs', label='prior $q=p(z)$')
ax[0].set_xlabel('mean $m$ of $q(z\\mid x)$'); ax[0].set_ylabel('std $s$ of $q(z\\mid x)$'); ax[0].legend(fontsize=7, loc='upper right')
ax[1].loglog(Ss, sd_s, 'r--o', ms=3, label='score-function estimator'); ax[1].loglog(Ss, sd_r, 'k-s', ms=3, label='reparameterisation'); ax[1].set_xlabel('samples $S$ per gradient'); ax[1].set_ylabel('std of the gradient estimate'); ax[1].legend(fontsize=7)
fig.tight_layout(); fs.save(fig, 'ch34_elbo')
# ---- GAN: optimal discriminator and divergences vs shift
x = np.linspace(-6, 12, 20001); dx = x[1]-x[0]; sg = 0.5
def js(mu):
    p = norm.pdf(x, 0, sg); q = norm.pdf(x, mu, sg); mix = 0.5*(p+q); f = lambda a: np.sum(np.where(a > 1e-300, a*np.log(np.maximum(a, 1e-300)/np.maximum(mix, 1e-300)), 0))*dx
    return 0.5*f(p)+0.5*f(q)
mus = np.linspace(0, 8, 41); J = np.array([js(m) for m in mus]); print('JS at mu=0,1,2,4,8', J[[0, 5, 10, 20, 40]], 'log2', np.log(2), 'closed form check mu=1', 'n/a')
fig, ax = plt.subplots(1, 2, figsize=(7.8, 3.1)); xs = np.linspace(-3, 6, 400)
pd_, pg_ = norm.pdf(xs, 0, sg), norm.pdf(xs, 2.5, sg); ax[0].plot(xs, pd_, 'k-', label='data $p_d$'); ax[0].plot(xs, pg_, 'r--', label='generator $p_g$'); ax[0].plot(xs, pd_/(pd_+pg_+1e-300), 'b-.', label='optimal $D^*$'); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('density, $D^*$'); ax[0].legend(fontsize=7, loc='center left')
ax[1].plot(mus, J/np.log(2), 'k-', label='JS divergence $/\\ln 2$'); ax[1].plot(mus, np.minimum(mus/4, 1)*0+mus/mus.max(), 'r--', label='Wasserstein-1 $=\\mu$, scaled'); ax[1].set_xlabel('offset $\\mu$ between $p_d$ and $p_g$ (units: $\\sigma=0.5$)'); ax[1].set_ylabel('divergence'); ax[1].legend(fontsize=7, loc='lower right')
fig.tight_layout(); fs.save(fig, 'ch34_gan')
# ---- normalising flow 1D
f = lambda z: z+1.5*np.tanh(2*z); fp = lambda z: 1+3/np.cosh(2*z)**2
xg = np.linspace(-5, 5, 1001); zi = np.array([brentq(lambda z: f(z)-v, -8, 8) for v in xg]); px = norm.pdf(zi)/fp(zi)
print('flow density integral', np.trapezoid(px, xg), 'f monotone', np.all(np.diff(f(np.linspace(-5, 5, 1000))) > 0))
zs = rng.normal(size=200000); xs_ = f(zs); h_, e_ = np.histogram(xs_, bins=80, range=(-5, 5), density=True); print('mean/var of x', xs_.mean(), xs_.var(), 'bimodal? density at 0 vs at 1.3', np.interp(0, xg, px), px[np.argmax(px)], xg[np.argmax(px)])
fig, ax = plt.subplots(1, 3, figsize=(10.4, 3.0)); zg = np.linspace(-3, 3, 400)
ax[0].plot(zg, f(zg), 'k-', label='$x=f(z)$'); ax[0].plot(zg, zg, 'r:', label='$x=z$'); ax[0].set_xlabel('$z$'); ax[0].set_ylabel('$x$'); ax[0].legend(fontsize=7)
ax[1].plot(zg, 1/fp(zg), 'k-'); ax[1].set_xlabel('$z$'); ax[1].set_ylabel('$1/f\'(z)$ (density stretch factor)')
ax[2].bar(0.5*(e_[1:]+e_[:-1]), h_, width=e_[1]-e_[0], color='0.85', label='histogram of $f(z)$'); ax[2].plot(xg, px, 'r-', label='$p_z(f^{-1}(x))/f\'(f^{-1}(x))$'); ax[2].plot(xg, norm.pdf(xg), 'k:', label='$p_z$'); ax[2].set_xlabel('$x$'); ax[2].set_ylabel('density'); ax[2].set_ylim(0, 0.52); ax[2].legend(fontsize=7, loc='upper center')
fig.tight_layout(); fs.save(fig, 'ch34_flow')
# 2D coupling Jacobian demo
s_, t_ = (lambda x1: 0.5*np.tanh(x1)), (lambda x1: x1**2)
def coup(z): return np.c_[z[:, 0], z[:, 1]*np.exp(s_(z[:, 0]))+t_(z[:, 0])]
z0 = np.array([[0.7, -0.3]]); e = 1e-6; Jn = np.array([(coup(z0+e*np.eye(2)[i])-coup(z0-e*np.eye(2)[i]))[0]/(2*e) for i in range(2)]).T
print('coupling jac det numeric', np.linalg.det(Jn), 'exp(s)', np.exp(s_(0.7)))
# ---- diffusion
w, mus_, sg0 = np.array([0.5, 0.5]), np.array([-2.0, 2.0]), 0.3
ab = lambda t: np.exp(-t)
def mix_t(x, t):
    a = ab(t); m = np.sqrt(a)*mus_; v = a*sg0**2+(1-a); comp = w*norm.pdf(x[..., None], m, np.sqrt(v)); p = comp.sum(-1); sc = (comp*(-(x[..., None]-m)/v)).sum(-1)/p; return p, sc
xx = np.linspace(-5, 5, 400)
x1 = 1.0; t1 = 0.5; a = ab(t1); p, sc = mix_t(np.array([x1]), t1)
v_post = 1/(1/sg0**2+a/(1-a)); comps = w*norm.pdf(x1, np.sqrt(a)*mus_, np.sqrt(a*sg0**2+1-a)); r = comps/comps.sum()
m_post = v_post*(mus_/sg0**2+np.sqrt(a)*x1/(1-a)); E0 = (r*m_post).sum(); print('Tweedie check E[x0|xt]', E0, (x1+(1-a)*sc[0])/np.sqrt(a))
T = 8.0; nstep = 800; dt = T/nstep
def run(sde, N=40000):
    x = rng.normal(size=N)
    for k in range(nstep):
        t = T-k*dt; sc = mix_t(x, t)[1]
        if sde: x = x+(0.5*x+sc)*dt+np.sqrt(dt)*rng.normal(size=N)
        else: x = x+(0.5*x+0.5*sc)*dt
    return x
xs_sde = run(True); xs_ode = run(False)
for nm, xs in (('sde', xs_sde), ('ode', xs_ode)): print(nm, 'frac>0', (xs > 0).mean(), 'mean|x|', np.abs(xs).mean(), 'std within mode', xs[xs > 0].std(), 'target', sg0)
fig, ax = plt.subplots(1, 2, figsize=(7.8, 3.1))
for i, t in enumerate([0, 0.3, 1, 3, 8]): ax[0].plot(xx, mix_t(xx, t)[0], color='kbrcm'[i], ls=LS[i], label=f'$t={t}$')
ax[0].set_xlabel('$x$'); ax[0].set_ylabel('density $p_t(x)$'); ax[0].legend(fontsize=7)
xg = np.linspace(-3.5, 3.5, 300); ax[1].plot(xg, mix_t(xg, 0)[0], 'k-', label='target $p_0$'); ax[1].hist(xs_sde, bins=70, range=(-3.5, 3.5), density=True, histtype='step', color='r', label='reverse SDE'); ax[1].hist(xs_ode, bins=70, range=(-3.5, 3.5), density=True, histtype='step', color='b', ls='--', label='probability-flow ODE')
ax[1].set_xlabel('$x$'); ax[1].set_ylabel('density'); ax[1].legend(fontsize=7, loc='upper center'); ax[1].set_ylim(0, 0.95); fig.tight_layout(); fs.save(fig, 'ch34_diff')
