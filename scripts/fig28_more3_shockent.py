"""Entropy produced by a normal shock expressed as Shannon-type entropy per molecule (nats and bits), with velocity-space and position-space parts."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
def jumps(M,g):
    pr=1+2*g/(g+1)*(M**2-1); rr=(g+1)*M**2/((g-1)*M**2+2); return pr,rr,pr/rr
def dsR(M,g): pr,rr,Tr=jumps(M,g); return (np.log(pr)-g*np.log(rr))/(g-1)
if __name__=='__main__':
    M=np.linspace(1.0001,6,300); fig,ax=plt.subplots(1,2,figsize=(8.8,3.4))
    for g,ls,c,l in ((1.4,'-','k',r'$\gamma=1.4$ (air)'),(5/3,'--','r',r'$\gamma=5/3$ (monatomic)')): ax[0].plot(M,dsR(M,g)/np.log(2),c+ls,label=l)
    g=1.4; pr=jumps(M,g)[0]; k=dsR(1.01,g)/(jumps(1.01,g)[0]-1)**3; ax[0].plot(M,k*(pr-1)**3/np.log(2),'b:',label=r'cubic law $\propto(\Delta p/p_1)^3$'); print('cubic coeff',k,(g+1)/(12*g**2)/(g-1)*(1))
    ax[0].set_ylim(0,3); ax[0].set_xlabel(r'upstream Mach number $\mathrm{M}_1$'); ax[0].set_ylabel('entropy rise (bits per molecule)'); ax[0].legend(fontsize=8)
    g=5/3; pr,rr,Tr=jumps(M,g); vel=1.5*np.log2(Tr); pos=-np.log2(rr)
    ax[1].plot(M,vel,'k-',label=r'velocity space: $(3/2)\log_2(T_2/T_1)$'); ax[1].plot(M,pos,'r--',label=r'position space: $-\log_2(n_2/n_1)$'); ax[1].plot(M,vel+pos,'b-.',label='net'); ax[1].axhline(0,color='grey',lw=.6)
    ax[1].set_xlabel(r'upstream Mach number $\mathrm{M}_1$'); ax[1].set_ylabel('bits per molecule (monatomic gas)'); ax[1].legend(fontsize=8)
    fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch28_more3_shockent')
    for gg in (1.4,5/3):
        for m in (1.2,1.5,2,3,5): print(gg,m,'Ds/R',dsR(m,gg),'bits',dsR(m,gg)/np.log(2),'pr,rr,Tr',jumps(m,gg))
    g=5/3;m=2;pr,rr,Tr=jumps(m,g);print('mono M2 vel',1.5*np.log2(Tr),'pos',-np.log2(rr),'net',1.5*np.log2(Tr)-np.log2(rr),dsR(2,g)/np.log(2))
