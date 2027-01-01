import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.linalg import toeplitz
def acv(H,N):
    k=np.arange(N);return 0.5*(np.abs(k+1)**(2*H)-2*np.abs(k)**(2*H)+np.abs(k-1)**(2*H))
def lev(g):
    N=len(g)-1;v=g[0];phi=np.array([g[1]/g[0]]);v*=1-phi[0]**2
    for n in range(1,N):
        k=(g[n+1]-phi@g[1:n+1][::-1])/v;phi=np.r_[phi-k*phi[::-1],k];v*=1-k*k
    return v
def te(H,m=40):
    C=toeplitz(acv(H,m+1));A=np.zeros((m,m+1));A[np.arange(m),np.arange(m)]=1
    CY=A@C@A.T+np.eye(m);c=CY[-1,:-1];v1=CY[-1,-1]-c@np.linalg.solve(CY[:-1,:-1],c);return 0.5*np.log2(v1)
Hs=np.linspace(0.05,0.95,19);I1=[];Ip=[];T=[]
for H in Hs:
    g=acv(H,1501);r=g[1];I1.append(-0.5*np.log2(1-r*r));Ip.append(0.5*np.log2(1/lev(g)));T.append(te(H))
fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.plot(Hs,Ip,'k-',label=r'$I(X_t;\mathrm{whole\ past})$');ax.plot(Hs,I1,'r--',label=r'$I(X_t;X_{t-1})$');ax.plot(Hs,T,'b-.',label=r'transfer entropy $X\to Y$')
ax.axvline(0.5,color='c',ls=':',lw=1);ax.set_xlabel('Hurst exponent $H$');ax.set_ylabel('bit');ax.legend(loc='upper left')
fig.tight_layout();fs.save(fig,'ch23_ps_hurst',params=dict(N=1501,history=40))
