"""c2a: truncation error of forward, backward, central and second-difference operators (ch15_c2_fdorders)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
f = np.sin; x0 = 1.0; h = 2.0**-np.arange(2, 12)
fw = abs((f(x0+h)-f(x0))/h-np.cos(x0)); bw = abs((f(x0)-f(x0-h))/h-np.cos(x0))
ce = abs((f(x0+h)-f(x0-h))/(2*h)-np.cos(x0)); sd = abs((f(x0+h)-2*f(x0)+f(x0-h))/h**2+np.sin(x0))
fig, ax = plt.subplots(figsize=(5.0, 3.6))
for d, lab, ls, mk in [(fw, 'forward $\\Delta f/h$', fs.LS[0], 'o'), (bw, 'backward $\\nabla f/h$', fs.LS[1], 's'), (ce, 'central $(f_{i+1}-f_{i-1})/2h$', fs.LS[2], '^'), (sd, 'second difference $\\Delta\\nabla f/h^2$', fs.LS[3], 'd')]:
    ax.loglog(h, d, ls=ls, marker=mk, ms=3.5, label=lab)
ax.loglog(h, 0.5*h*np.sin(x0), 'k:', lw=0.6); ax.loglog(h, h**2/6*np.cos(x0), 'k:', lw=0.6)
ax.text(6e-4, 4e-3, 'slope 1', fontsize=8); ax.text(6e-4, 1e-5, 'slope 2', fontsize=8)
ax.set_xlabel('grid spacing $h$'); ax.set_ylabel('absolute error at $x_0=1$'); ax.legend(loc='lower right', fontsize=8)
sl = lambda d: np.polyfit(np.log(h[3:]), np.log(d[3:]), 1)[0]
print('slopes fw bw ce sd', sl(fw), sl(bw), sl(ce), sl(sd))
fs.save(fig, 'ch15_c2_fdorders', source_data=['analytic f=sin x'], params=dict(x0=x0, h='2^-2..2^-11'))
