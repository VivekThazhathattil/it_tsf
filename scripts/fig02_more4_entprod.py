import numpy as np
import figstyle as fs, matplotlib.pyplot as plt
def chain(p,q,s):
    # 3-state ring: stay s, step forward p, step backward q (s+p+q=1)
    return np.array([[s,p,q],[q,s,p],[p,q,s]])
def sigma(P):
    w,v=np.linalg.eig(P.T);pi=np.real(v[:,w.argmax().real if False else np.argmax(np.real(w))]);pi/=pi.sum()
    return sum(pi[i]*P[i,j]*np.log2(P[i,j]/P[j,i]) for i in range(3) for j in range(3) if P[i,j]>0 and i!=j),pi
rng=np.random.default_rng(6)
def simulate(P,N):
    x=np.zeros(N,int);u=rng.random(N);C=np.cumsum(P,1)
    for i in range(1,N):x[i]=np.searchsorted(C[x[i-1]],u[i])
    x=np.minimum(x,2);return x
def llr(P,x):a=x[:-1];b=x[1:];return np.log2(P[a,b]/P[b,a])
s=.4;qs=np.linspace(.01,.3,30);Sig=[];Sim=[]
for q in qs:
    p=1-s-q;P=chain(p,q,s);sg,_=sigma(P);Sig.append(sg);x=simulate(P,60000);Sim.append(llr(P,x).mean())
print('stationary',sigma(chain(.5,.1,.4))[1]);print('check formula (p-q)log2(p/q) for p=.5,q=.1',(.5-.1)*np.log2(5),'sigma',sigma(chain(.5,.1,.4))[0])
# exact finite-n path divergence by enumeration for n steps
P=chain(.5,.1,.4);pi=np.ones(3)/3
import itertools
for n in (1,2,4,8):
    D=0
    for path in itertools.product(range(3),repeat=n+1):
        pf=pi[path[0]];pb=pi[path[-1]]
        for a,b in zip(path[:-1],path[1:]):pf*=P[a,b];pb*=P[b,a]
        D+=pf*np.log2(pf/pb)
    print('n',n,'D(fwd||bwd)',D,'per step',D/n)
# detection: steps until forward vs backward are told apart with LLR threshold
x=simulate(P,4000);L=np.cumsum(llr(P,x));print('LLR mean slope',L[-1]/len(L),'steps to reach 10 bits',np.argmax(L>10))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].plot(qs,Sig,'k-',label='exact $\\sigma$');ax[0].plot(qs,Sim,'ro',mfc='none',ms=4,label='simulated, $6\\times10^4$ steps')
ax[0].set_xlabel('backward probability $q$ ($s=0.4$)');ax[0].set_ylabel('entropy production (bit/step)');ax[0].legend(fontsize=8)
for k,(pp,qq) in enumerate(((.5,.1),(.35,.25))):
    P2=chain(pp,qq,.4);x=simulate(P2,3000);ax[1].plot(np.cumsum(llr(P2,x)),color='kr'[k],ls=['-','--'][k],label='$p=%.2f$, $q=%.2f$'%(pp,qq))
ax[1].set_xlabel('step $n$');ax[1].set_ylabel('evidence for forward time (bit)');ax[1].legend(fontsize=8)
fig.tight_layout();fs.save(fig,'ch02_more4_entprod',params=dict(seed=6))
