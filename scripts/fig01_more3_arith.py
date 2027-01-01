from fractions import Fraction as F
import math, numpy as np
import figstyle as fs, matplotlib.pyplot as plt
P={'a':F(6,10),'b':F(3,10),'c':F(1,10)};cum={'a':F(0),'b':F(6,10),'c':F(9,10)}
seq='aabac';lo,hi=F(0),F(1);iv=[(lo,hi)]
for s in seq:
    w=hi-lo;lo,hi=lo+w*cum[s],lo+w*(cum[s]+P[s]);iv.append((lo,hi));print(s,float(lo),float(hi),float(hi-lo))
w=hi-lo;L=math.ceil(-math.log2(w))+1;print('width',float(w),'-log2',-math.log2(w),'bits',L)
# shortest dyadic m/2^k inside [lo,hi)
for k in range(1,20):
    m=math.ceil(lo*2**k)
    if F(m,2**k)<hi: print('shortest k',k,'m',m,bin(m),float(F(m,2**k)));break
m=math.ceil(lo*2**L);print('L-bit code value',m,format(m,'0%db'%L),float(F(m,2**L)),'in',lo<=F(m,2**L)<hi, 'also half-width rule', F(m,2**L)+F(1,2**L)<=hi)
H=-sum(float(p)*math.log2(p) for p in P.values());print('H',H,'huff',0.6+0.6+0.2)
# decode
x=F(m,2**L); lo2,hi2=F(0),F(1);out=''
for _ in range(5):
    w=hi2-lo2
    for s in 'abc':
        a,b=lo2+w*cum[s],lo2+w*(cum[s]+P[s])
        if a<=x<b: out+=s;lo2,hi2=a,b;break
print('decoded',out)
fig,ax=plt.subplots(figsize=(6.4,3.0))
for j,(a,b) in enumerate(iv):
    ax.plot([float(a),float(b)],[len(iv)-j]*2,'k-',lw=3)
    ax.plot([float(a),float(a)],[len(iv)-j-.15,len(iv)-j+.15],'k-',lw=1);ax.plot([float(b),float(b)],[len(iv)-j-.15,len(iv)-j+.15],'k-',lw=1)
for j,s in enumerate(seq):
    a,b=iv[j];w=b-a
    for t,c in zip('abc','rbg'):
        ax.plot([float(a+w*cum[t]),float(a+w*(cum[t]+P[t]))],[len(iv)-j-.45]*2,color=c,ls='--',lw=1.2)
ax.axvline(float(F(m,2**L)),color='m',ls=':',label='codeword value'); ax.set_yticks(range(1,len(iv)+1));ax.set_yticklabels(['after '+'$'+seq[:len(seq)-i+0]+'$' if False else lab for i,lab in enumerate(['aabac','aaba','aab','aa','a','start'][::-1][::-1])])
ax.set_xlabel('position in $[0,1)$; the black segment is the current interval')
fig.tight_layout();fs.save(fig,'ch01_more3_arith',params=dict(seq=seq))
