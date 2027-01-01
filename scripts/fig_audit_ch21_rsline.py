"""Reed-Solomon worked example of Q20 (ch21:rs): the codeword is a line over F_5; one symbol is corrupted, and a rival line agrees with the received word in only 2 places."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import figstyle as fs
import matplotlib.pyplot as plt
q=5; f=lambda x:(2+3*x)%q; g=lambda x:(x-1)%q       # sent line 2+3x; rival line x-1 = 4+x
xs=np.array([1,2,3,4]); r=np.array([0,3,2,4])
fig,ax=plt.subplots(figsize=(4.6,3.6))
ax.plot(range(q),[f(x) for x in range(q)],'ko',mfc='none',ms=9,label='sent line $y=2+3x$ (all values)')
ax.plot(xs,[f(x) for x in xs],'k.',ms=5)
ax.plot(range(q),[g(x) for x in range(q)],'bx',ms=8,label='rival line $y=x+4$')
ax.plot(xs,r,'rs',ms=6,label='received $(0,3,2,4)$')
ax.annotate('channel error\n(sent $1$, received $2$)',xy=(3,2),xytext=(3.35,0.25),fontsize=8,color='r',arrowprops=dict(arrowstyle='->',color='r'))
ax.set_xlabel('evaluation point $x\\in\\mathbb{F}_5$'); ax.set_ylabel('symbol value $y\\in\\mathbb{F}_5$'); ax.set_xticks(range(q)); ax.set_yticks(range(q)); ax.set_xlim(-0.4,4.6); ax.set_ylim(-0.4,4.5)
ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.2),fontsize=7.5,ncol=1)
fs.save(fig,'ch21_audit_rsline',params=dict(q=q,sent='2+3x',rival='4+x'))
print([g(x) for x in xs],r,[int(g(x)==rr) for x,rr in zip(xs,r)])
