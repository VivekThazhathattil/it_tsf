import numpy as np
import figstyle as fs, matplotlib.pyplot as plt
def I(m,snr,c):  # snr=var_s/var_n ; noise corr c
    return .5*np.log2(1+snr*m/(1+(m-1)*c))
snr=4.0;m=np.arange(1,21)
for c in (0,.3,.7):print(c,[round(I(k,snr,c),3) for k in (1,2,3,5,10,20)],'limit',.5*np.log2(1+snr/c) if c>0 else None)
# Monte Carlo check m=3,c=0.3 through Gaussian formula MI = 0.5 log det ratio
rng=np.random.default_rng(1);k=3;c=.3;Sn=(1-c)*np.eye(k)+c*np.ones((k,k));Sy=snr*np.ones((k,k))+Sn;print('det form',.5*np.log2(np.linalg.det(Sy)/np.linalg.det(Sn)),I(3,snr,c))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
for c,col,ls in zip((0,.3,.7),'krb',['-','--','-.']):ax[0].plot(m,I(m,snr,c),color=col,ls=ls,marker='o',ms=3,label='noise correlation $c=%g$'%c)
ax[0].set_xlabel('number of sensors $m$');ax[0].set_ylabel('information (bits)');ax[0].legend(fontsize=8)
for s_,col,ls in zip((1,4,16),'krb',['-','--','-.']):ax[1].plot(m,I(m,s_,0)-I(1,s_,0),color=col,ls=ls,marker='o',ms=3,label='$\\sigma_s^2/\\sigma_n^2=%g$'%s_)
ax[1].set_xlabel('number of sensors $m$');ax[1].set_ylabel('gain over a single sensor (bits)');ax[1].legend(fontsize=8)
fig.tight_layout();fs.save(fig,'ch03_more3_sensors',params=dict(snr=snr))
