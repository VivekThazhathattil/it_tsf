"""Kaman point-vortex street (stable ratio h/l=0.2805) in the frame of the vortices: saddles between rollers."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
from scipy.optimize import fsolve
l = 1.0; h = np.arcsinh(1) / np.pi * l; G = 1.0
z1 = 0.0 + 1j * h / 2; z2 = l / 2 - 1j * h / 2          # upper (clockwise, -G) and lower (counter-clockwise, +G)
def cvel(z, zc, g):  # u - i v of one row
    return g / (2j * np.pi) * (np.pi / l) / np.tan(np.pi * (z - zc) / l)
def uv(z, frame):
    w = cvel(z, z1, -G) + cvel(z, z2, G)
    return w - frame
# frame velocity = velocity induced at vortex 1 by the other row (a row does not move itself)
frame = (G / (2j * np.pi)) * (np.pi / l) / np.tan(np.pi * (z1 - z2) / l)
print('frame (u-iv) =', frame, ' expected |U|=G/(2l) tanh(pi h/l) =', G / (2 * l) * np.tanh(np.pi * h / l))
def F(p):
    w = uv(p[0] + 1j * p[1], frame); return [w.real, -w.imag]
roots = []
for x0 in np.linspace(-0.5, 1.5, 17):
    for y0 in np.linspace(-0.6, 0.6, 13):
        s, info, ier, _ = fsolve(F, [x0, y0], full_output=True)
        if ier == 1 and abs(s[0]) < 1.2 and abs(s[1]) < 1.0 and np.hypot(*(np.array([s[0] % l, s[1]]) - np.array([0, h / 2]))) > 1e-3:
            p = (round(s[0] % l, 5) % 1.0, round(s[1], 5))
            if p not in roots and all(abs(p[0] - r[0]) + abs(p[1] - r[1]) > 1e-3 for r in roots): roots.append(p)
def jac(p, e=1e-6):
    J = np.zeros((2, 2))
    for j in range(2):
        d = np.zeros(2); d[j] = e
        J[:, j] = (np.array(F(p + d)) - np.array(F(p - d))) / (2 * e)
    return J
cls = []
for p in roots:
    ev = np.linalg.eigvals(jac(np.array(p))); kind = 'saddle' if np.all(abs(ev.imag) < 1e-9) and ev[0].real * ev[1].real < 0 else 'centre'
    cls.append(kind); print(p, kind, np.round(ev, 4))
print('saddles per wavelength:', cls.count('saddle'), ' centres (excluding vortices):', cls.count('centre'))
x = np.linspace(-0.9, 1.9, 400); y = np.linspace(-0.9, 0.9, 260); X, Y = np.meshgrid(x, y); Z = X + 1j * Y
W = uv(Z, frame); U, V = W.real, -W.imag
mask = (np.abs(Z - z1 - np.round((Z - z1).real / l) * l) < 0.04) | (np.abs(Z - z2 - np.round((Z - z2).real / l) * l) < 0.04)
U = np.ma.array(U, mask=mask); V = np.ma.array(V, mask=mask)
fig, ax = plt.subplots(figsize=(6.4, 3.4))
sp = ax.streamplot(X, Y, U, V, color='0.45', density=2.2, linewidth=0.6, arrowsize=0.6)
for n in (-1, 0, 1, 2):
    ax.plot(z1.real + n * l, z1.imag, 'ro', ms=7); ax.plot(z2.real + n * l, z2.imag, 'bs', ms=7)
    for p in roots:
        if cls[roots.index(p)] == 'saddle': ax.plot(p[0] + n * l, p[1], 'k*', ms=11)
ax.set_xlim(-0.9, 1.9); ax.set_ylim(-0.9, 0.9); ax.set_aspect('equal'); ax.set_xlabel('$x/l$'); ax.set_ylabel('$y/l$')
ax.plot([], [], 'ro', label='clockwise roller'); ax.plot([], [], 'bs', label='counter-clockwise roller'); ax.plot([], [], 'k*', ms=10, label='saddle')
ax.legend(loc='upper center', ncol=3, bbox_to_anchor=(0.5, 1.2), handletextpad=0.2, columnspacing=1)
fs.save(fig, 'ch26_cy_saddle', params=dict(h_over_l=h / l, saddles=cls.count('saddle')))
