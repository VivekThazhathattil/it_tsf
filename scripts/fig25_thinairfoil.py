import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
x=np.linspace(0.002,0.998,500)
fig,ax=plt.subplots(figsize=(4.8,3.2))
for i,al in enumerate([2,5,8]):
    a=np.radians(al); dcp=4*a*np.sqrt((1-x)/x)
    ax.plot(x,dcp,color='krb'[i],ls=fs.LS[i],label=r'$\alpha=%d^\circ$ (Cl=%.2f)'%(al,2*np.pi*a))
    print(al,np.trapz(dcp[1:-1],x[1:-1]) if False else np.trapz(dcp,x),2*np.pi*a)
ax.set_xlabel('$x/c$'); ax.set_ylabel(r'$\Delta C_p=C_{p,\mathrm{lower}}-C_{p,\mathrm{upper}}$'); ax.set_ylim(0,6); ax.legend(fontsize=8)
fs.save(fig,'ch25_thinairfoil')
