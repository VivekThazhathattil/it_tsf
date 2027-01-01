"""Local flow topology from the invariants (R,Q) of the velocity gradient: worked matrices and a Gaussian solenoidal field (ch25)."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
def QR(A):
    A = np.asarray(A); return -0.5*np.trace(A@A, axis1=-2, axis2=-1), -np.linalg.det(A)
ex = {'simple shear': [[0,1,0],[0,0,0],[0,0,0]], 'solid-body rotation': [[0,-2,0],[2,0,0],[0,0,0]], 'plane strain': np.diag([1.,-1,0]),
      'axisym. stretching': np.diag([1,-.5,-.5]), 'axisym. compression': np.diag([-1,.5,.5]), 'stretched vortex': [[-.5,-2,0],[2,-.5,0],[0,0,1]]}
for n, A in ex.items():
    q, r = QR(A); print(f'{n:22s} Q={q:7.3f} R={r:7.3f} D={q**3+27/4*r**2:8.3f} eig={np.round(np.linalg.eigvals(np.array(A,float)),3)}')
# Gaussian solenoidal field on N^3
N = 48; rng = np.random.default_rng(5); kk = np.fft.fftfreq(N, 1/N); KX, KY, KZ = np.meshgrid(kk, kk, kk, indexing='ij'); K = np.array([KX, KY, KZ]); k2 = (K**2).sum(0); k2[0,0,0] = 1
amp = np.sqrt(k2)**1*np.exp(-(np.sqrt(k2)/4)**2); amp[0,0,0] = 0
uh = np.array([np.fft.fftn(rng.standard_normal((N,N,N)))*amp for _ in range(3)])
uh = uh - K*(K*uh).sum(0)/k2; uh[:, 0,0,0] = 0
def grad(uh): return np.array([[np.fft.ifftn(1j*K[j]*uh[i]).real for j in range(3)] for i in range(3)])
A = grad(uh); print('max |trace A|', np.abs(A[0,0]+A[1,1]+A[2,2]).max(), 'max|A|', np.abs(A).max())
Af = np.moveaxis(A, (0,1), (-2,-1)).reshape(-1,3,3)
S = 0.5*(Af + Af.transpose(0,2,1)); W = 0.5*(Af - Af.transpose(0,2,1))
Q, R = QR(Af); Q2 = 0.5*((W**2).sum((1,2)) - (S**2).sum((1,2)))
SS = (S**2).sum((1,2)).mean(); D = Q**3 + 27/4*R**2
print('max|Q-0.5(WW-SS)|', np.abs(Q-Q2).max()/np.abs(Q).max(), '<Q>/<SS>', Q.mean()/SS, '<R>/<SS>^1.5', R.mean()/SS**1.5, 'fraction D>0', (D>0).mean(), 'fraction Q>0', (Q>0).mean(), 'Q>0 but D<=0', ((Q>0)&(D<=0)).sum(), 'R>0 frac', (R>0).mean())
om = np.array([A[2,1]-A[1,2], A[0,2]-A[2,0], A[1,0]-A[0,1]]); omh = 1j*np.cross(K, uh, axis=0)
print('vorticity spectral vs gradient', np.abs(np.fft.ifftn(omh, axes=(1,2,3)).real - om).max())
# single mode and two modes
x = np.arange(N)*2*np.pi/N; X, Y, Z = np.meshgrid(x, x, x, indexing='ij'); kv = np.array([1, 2, 2]); e = np.cross(kv, [0, 0, 1.])
phase = kv[0]*X + kv[1]*Y + kv[2]*Z
def modegrad(fields):
    return np.array([[np.fft.ifftn(1j*K[j]*np.fft.fftn(fields[i])).real for j in range(3)] for i in range(3)])
u1 = np.array([e[i]*np.cos(phase) for i in range(3)]); A1 = np.moveaxis(modegrad(u1), (0,1), (-2,-1)).reshape(-1,3,3); q1, r1 = QR(A1)
kv2 = np.array([2, -1, 1]); e2 = np.cross(kv2, [1., 0, 0]); ph2 = kv2[0]*X + kv2[1]*Y + kv2[2]*Z
u2 = u1 + np.array([e2[i]*np.cos(ph2 + 0.7) for i in range(3)]); A2 = np.moveaxis(modegrad(u2), (0,1), (-2,-1)).reshape(-1,3,3); q2, r2 = QR(A2)
print('one mode: max|Q|,|R|', np.abs(q1).max(), np.abs(r1).max(), ' two modes: max|Q|,|R|', np.abs(q2).max(), np.abs(r2).max(), ' max|A^2| one mode', np.abs(A1@A1).max())
fig, (p, q) = plt.subplots(1, 2, figsize=(9.2, 4.1))
r = np.linspace(-5, 5, 600); cu = -(27/4)**(1/3)*np.abs(r)**(2/3); p.plot(r, cu, 'k-', lw=1.2)
p.axhline(0, color='0.6', lw=0.6); p.axvline(0, color='0.6', lw=0.6)
mk = ['o', 's', '^', 'v', 'D', 'P']; cl = ['k', 'r', 'b', 'c', 'm', 'g']
for (n, A_), m, c in zip(ex.items(), mk, cl):
    a, b = QR(A_); p.plot(b, a, m, color=c, ms=6, ls='none', label=n)
p.text(0, -3.4, '$D<0$:\nthree real', ha='center', va='center'); p.text(3.0, 2.0, '$D>0$: one real,\ntwo complex', ha='center')
p.set_xlim(-5, 5); p.set_ylim(-5.5, 5); p.set_xlabel('$R$'); p.set_ylabel('$Q$')
p.legend(loc='upper center', ncol=3, fontsize=7.5, bbox_to_anchor=(0.5, -0.17), columnspacing=1.0, handletextpad=0.3)
sub = rng.choice(Q.size, 6000, replace=False); s2 = SS
q.plot(R[sub]/s2**1.5, Q[sub]/s2, 'r.', ms=2, rasterized=True)
rr = np.linspace(-4, 4, 600); q.plot(rr, -(27/4)**(1/3)*np.abs(rr)**(2/3), 'k-', lw=1.2)
q.set_xlim(-4, 4); q.set_ylim(-5.5, 5); q.set_xlabel('$R/\\langle S_{ij}S_{ij}\\rangle^{3/2}$'); q.set_ylabel('$Q/\\langle S_{ij}S_{ij}\\rangle$')
fs.save(fig, 'ch25_c2_topology', params=dict(N=N, seed=5, examples=list(ex)))
