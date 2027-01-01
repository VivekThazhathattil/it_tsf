"""ML5: (a) probability that a random symmetric Gaussian (GOE) Hessian is positive definite vs dimension; (b) deep-linear plateau length vs initial scale."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
rng=np.random.default_rng(9)
ns=np.arange(1,8);P=[]
for n in ns:
    A=rng.standard_normal((1000000 if n<6 else 3000000,n,n));ev=np.linalg.eigvalsh((A+A.transpose(0,2,1))/2**.5);P.append(np.mean(ev[:,0]>0))
def plateau(s,eta=0.01):
    w1=w2=s;k=0
    while w1*w2<0.5:
        e=1-w1*w2;w1,w2=w1+eta*e*w2,w2+eta*e*w1;k+=1
    return k
S=np.logspace(-4,-0.3,15);K=[plateau(s) for s in S]
fig,ax=plt.subplots(1,2,figsize=(9,3.4))
P=np.array(P);ok=P>0;ax[0].semilogy(ns[ok],P[ok],'ko-');ax[0].set_xlabel('dimension $n$');ax[0].set_ylabel(r'P(all $n$ Hessian eigenvalues $>0$)');ax[0].text(0.85,0.9,'(a)',transform=ax[0].transAxes)
ax[1].semilogx(S,K,'ko',ms=4,label='simulation');ax[1].semilogx(S,np.log(1/S**2)/0.02,'r--',label=r'$\ln(1/s^2)/(2\eta)$');ax[1].set_xlabel('initial scale $s$ ($w_1=w_2=s$)');ax[1].set_ylabel('steps to $w_1w_2=0.5$');ax[1].legend(loc='upper right');ax[1].text(0.1,0.06,'(b)',transform=ax[1].transAxes)
fs.save(fig,'ch33_ml_saddle',source_data=['simulated'],params=dict(eta=0.01))
