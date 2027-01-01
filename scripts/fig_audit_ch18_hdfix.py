"""Corrected full-duplex DF (block-Markov, with fresh-power constraint) vs half-duplex DF vs direct, relay on the line, S_SD=10, exponent 3."""
import numpy as np, figstyle as fs
from figstyle import plt
C=lambda x:0.5*np.log2(1+x)
Ssd=10.; rho=np.linspace(0,1,2001); t=np.linspace(0.001,0.999,4000)
d=np.linspace(0.02,0.98,193); Ssr=Ssd/d**3; Srd=Ssd/(1-d)**3
fd=np.array([np.max(np.minimum(C((1-rho**2)*a),C(Ssd+b+2*rho*np.sqrt(Ssd*b)))) for a,b in zip(Ssr,Srd)])
hd=np.array([np.max(np.minimum(t*C(a),t*C(Ssd)+(1-t)*C((np.sqrt(Ssd)+np.sqrt(b))**2))) for a,b in zip(Ssr,Srd)])
fig,ax=plt.subplots(figsize=(5.0,3.4))
ax.plot(d,fd,'k-',label='full-duplex DF'); ax.plot(d,hd,'r--',label='half-duplex DF, optimised $t$'); ax.plot(d,np.full_like(d,C(Ssd)),'b-.',label='direct link')
ax.set_xlabel('relay position $d$ (fraction of the S--D distance)'); ax.set_ylabel('rate (bit per channel use)'); ax.set_xlim(0,1); ax.set_ylim(1.0,3.7); ax.legend(fontsize=7,loc='lower center')
fs.save(fig,'ch18_more_hd_fixed',params=dict(Ssd=Ssd,exponent=3,note='full duplex = max over rho of min{C((1-rho^2)Ssr),C(Ssd+Srd+2rho sqrt(SsdSrd))}'))
i=np.argmax(fd); print(d[i],fd[i]); j=np.argmax(hd); print(d[j],hd[j])
for x in (0.2,0.5,0.8): k=np.argmin(abs(d-x)); print(x,fd[k],hd[k])
