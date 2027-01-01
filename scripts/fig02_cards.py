from figstyle import *
import math
from math import comb
from fractions import Fraction
def eul(n):
    A=[[0]*(n+1) for _ in range(n+1)];A[1][0]=1
    for i in range(2,n+1):
        for m in range(i): A[i][m]=(m+1)*A[i-1][m]+((i-m)*A[i-1][m-1] if m>0 else 0)
    return A[n]
def curves(n,K):
    E=eul(n); f=math.factorial(n); tv=[];kl=[]
    for k in map(int,K):
        t=Fraction(0);d=0.
        for r in range(1,n+1):
            P=Fraction(comb(2**k+n-r,n),2**(k*n)); t+=E[r-1]*abs(P-Fraction(1,f))
            if P>0: d+=float(E[r-1]*P)*(math.log2(P.numerator)-math.log2(P.denominator))
        tv.append(float(t/2)); kl.append(math.log2(f)+d)
    return np.array(tv),np.array(kl)
K=np.arange(1,13); fig,ax=plt.subplots(1,2,figsize=(6.6,3.0))
for n,c,l in [(13,'b','--'),(26,'c','-.'),(52,'r','-')]:
    tv,kl=curves(n,K); ax[0].plot(K,tv,color=c,ls=l,marker='o',ms=3,label='$n=%d$ cards'%n); ax[1].semilogy(K,np.maximum(kl,1e-6),color=c,ls=l,marker='o',ms=3)
    if n==52: print(np.round(tv,3),np.round(kl,3))
ax[0].set_xlabel('number of riffle shuffles $k$'); ax[0].set_ylabel(r'$\|P_k-U\|_{\mathrm{TV}}$'); ax[0].legend(); ax[0].set_ylim(0,1); ax[0].set_xlim(1,12)
ax[1].set_xlabel('number of riffle shuffles $k$'); ax[1].set_ylabel(r'$D(P_k\|U)$ [bit]'); ax[1].set_xlim(1,12)
fig.tight_layout(); save(fig,'ch02_cards',params=dict(n=[13,26,52]))
