"""Elliptical streamlines, particle speed and the strain seen in the co-rotating frame (linear flow u=(-(1+e)y,(1-e)x))."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from figstyle import plt, LS
e = 0.3; Om = np.sqrt(1-e**2)
fig, ax = plt.subplots(1, 3, figsize=(10.2, 3.2)); fig.subplots_adjust(wspace=0.4)
X, Y = np.meshgrid(np.linspace(-1.6, 1.6, 200), np.linspace(-1.6, 1.6, 200))
ax[0].contour(X, Y, (1-e)*X**2+(1+e)*Y**2, levels=[0.3, 0.8, 1.5, 2.4], colors='k', linestyles='-', linewidths=0.9)
th = np.linspace(0, 2*np.pi, 400); c = np.sqrt(0.8)
x = c*np.cos(th)/np.sqrt(1-e); y = c*np.sin(th)/np.sqrt(1+e)
ax[0].plot(x, y, 'r', lw=1.8)
for p in [0, np.pi/2]:
    i = int(p/(2*np.pi)*400); ax[0].plot(x[i], y[i], 'ro', ms=5)
ax[0].annotate('', xy=(1.45, -1.45), xytext=(1.0, -1.0), arrowprops=dict(arrowstyle='->', color='b')); ax[0].annotate('', xy=(-1.45, 1.45), xytext=(-1.0, 1.0), arrowprops=dict(arrowstyle='->', color='b'))
ax[0].annotate('', xy=(0.95, 0.95), xytext=(1.4, 1.4), arrowprops=dict(arrowstyle='->', color='g')); ax[0].annotate('', xy=(-0.95, -0.95), xytext=(-1.4, -1.4), arrowprops=dict(arrowstyle='->', color='g'))
ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$y$'); ax[0].set_aspect('equal')
sp = np.hypot(-(1+e)*y, (1-e)*x)
ax[1].plot(np.degrees(th), sp/sp.mean(), 'k'); ax[1].set_xlabel('position angle $\\vartheta=\\arctan(y/x)$ (deg)'); ax[1].set_ylabel('speed / mean speed'); ax[1].set_xlim(0, 360); ax[1].set_xticks([0, 90, 180, 270, 360])
t = np.linspace(0, 2*np.pi/Om, 400); ph = np.arctan2(y, x)  # particle frame angle ~ position angle
phi = Om*t
S = np.array([[0, -e], [-e, 0.]])
s11 = []; s12 = []
for f in phi:
    R = np.array([[np.cos(f), -np.sin(f)], [np.sin(f), np.cos(f)]]); Sp = R.T@S@R; s11.append(Sp[0, 0]); s12.append(Sp[0, 1])
ax[2].plot(t*Om/(2*np.pi), np.array(s11)/e, 'k', label="$S'_{11}/\\varepsilon$"); ax[2].plot(t*Om/(2*np.pi), np.array(s12)/e, 'r--', label="$S'_{12}/\\varepsilon$")
ax[2].set_xlabel('turns around the ellipse'); ax[2].set_ylim(-1.1, 1.5); ax[2].set_ylabel("strain in rotating frame"); ax[2].legend(loc='upper right', fontsize=8)
print('speed ratio max/min', sp.max()/sp.min(), 'expected', np.sqrt((1+e)/(1-e)))
fs.save(fig, 'ch27_cy_strain', params=dict(eps=e))
