"""Shear-layer (KH) frequency ratio f_SL/f_s = 0.095 Re^0.67 (Prasad & Williamson 1997) and the shedding Strouhal number."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from figstyle import plt
Re = np.logspace(3, np.log10(2e5), 100); r = 0.095*Re**0.67
fig, ax = plt.subplots(figsize=(5.6, 3.4)); ax.loglog(Re, r, 'k', label=r'$f_{SL}/f_s=0.095\,\mathrm{Re}^{0.67}$'); ax.loglog(Re, 0.2*r, 'r--', label=r'$f_{SL}D/U$ for $St_s=0.2$')
ax.axvline(7000, color='b', ls=':'); ax.set_xlabel(r'$\mathrm{Re}=UD/\nu$'); ax.set_ylabel(r'$f_{SL}/f_s$ and $f_{SL}D/U$'); ax.legend(loc='lower right')
for R in [1000, 1200, 3900, 7000, 1e5]: print(R, 0.095*R**0.67, 0.2*0.095*R**0.67)
fs.save(fig, 'ch27_cy_khfreq', params=dict(A=0.095, p=0.67))
