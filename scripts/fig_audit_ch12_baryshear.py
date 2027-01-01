"""Barycentric map: simple-shear example state vs linear Boussinesq state (ch12 JQ12#5)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
LS = fs.LS
X1, X2, X3 = np.array([1, 0.]), np.array([0, 0.]), np.array([0.5, np.sqrt(3)/2])
def xy(C): return C[0]*X1 + C[1]*X2 + C[2]*X3
def weights(Rij):
    k = np.trace(Rij)/2; b = Rij/(2*k) - np.eye(3)/3; l = np.sort(np.linalg.eigvalsh(b))[::-1]
    return np.array([l[0]-l[1], 2*(l[1]-l[2]), 3*l[2]+1])
R = np.array([[1.0, -0.3, 0], [-0.3, 0.4, 0], [0, 0, 0.6]])
B = np.array([[2/3, -0.3, 0], [-0.3, 2/3, 0], [0, 0, 2/3]])  # Boussinesq: normal stresses 2k/3, same shear stress
wR, wB = weights(R), weights(B); print('example', wR, 'Boussinesq', wB)
fig, ax = plt.subplots(figsize=(4.6, 4.0))
T = np.array([X1, X2, X3, X1]); ax.plot(T[:, 0], T[:, 1], 'k-')
t = np.linspace(0, 1, 50); ps = np.array([xy([a, 2*a, 1-3*a]) for a in np.linspace(0, 1/3, 50)])
ax.plot(ps[:, 0], ps[:, 1], 'b', ls=LS[2]); ax.text(0.40, 0.08, 'plane strain ($\\lambda_2=0$)', color='b', fontsize=8, ha='left')
a, c = xy(wR), xy(wB); ax.plot(*a, 'ro', ms=7); ax.plot(*c, 'ms', ms=7)
ax.annotate('simple-shear example', a, (0.72, 0.16), color='r', fontsize=8, arrowprops=dict(arrowstyle='-', color='r'), ha='center')
ax.annotate('Boussinesq, same $\\overline{u^\\prime v^\\prime}$', c, (0.17, 0.50), color='m', fontsize=8, arrowprops=dict(arrowstyle='-', color='m'), ha='right')
ax.text(1.02, -0.04, '1C', ha='left'); ax.text(-0.02, -0.04, '2C', ha='right'); ax.text(0.5, 0.89, 'isotropic (3C)', ha='center')
ax.set_aspect('equal'); ax.axis('off')
fs.save(fig, 'ch12_audit_baryshear', params=dict(example_Rij='diag(1,.4,.6), uv=-0.3, k=1', weights_example=wR.tolist(), weights_boussinesq=wB.tolist()))
