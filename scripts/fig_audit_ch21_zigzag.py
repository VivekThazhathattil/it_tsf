"""Zig-zag scan order of an 8x8 block of DCT coefficients (JPEG, Q13 ch21:jpeg)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import figstyle as fs
import matplotlib.pyplot as plt
n=8; order=sorted(((u,v) for u in range(n) for v in range(n)),key=lambda p:(p[0]+p[1],p[1] if (p[0]+p[1])%2==0 else p[0]))
# order[i]=(row v, column u); on even diagonals walk up-right (column increases), on odd diagonals down-left
fig,ax=plt.subplots(figsize=(4.6,4.2))
for i,(v,u) in enumerate(order): ax.add_patch(plt.Rectangle((u-0.5,v-0.5),1,1,fc=plt.cm.Greys(0.05+0.3*(1-i/63)),ec='0.6',lw=0.5)); ax.text(u,v,str(i),ha='center',va='center',fontsize=6)
P=np.array([(u,v) for v,u in order]); ax.plot(P[:,0],P[:,1],'k-',lw=0.8)
ax.plot(0,0,'ro',ms=10,mfc='none',mew=1.5); ax.plot(7,7,'bs',ms=10,mfc='none',mew=1.5)
ax.annotate('DC (scan index 0)',xy=(0,0),xytext=(1.6,-1.3),fontsize=8,color='r',arrowprops=dict(arrowstyle='->',color='r'))
ax.annotate('highest frequency\n(index 63)',xy=(7,7),xytext=(3.3,8.1),fontsize=8,color='b',arrowprops=dict(arrowstyle='->',color='b'))
ax.set_xlim(-0.6,7.6); ax.set_ylim(8.9,-1.8); ax.set_aspect('equal')
ax.set_xlabel('horizontal frequency index $u$'); ax.set_ylabel('vertical frequency index $v$'); ax.set_xticks(range(8)); ax.set_yticks(range(8))
fs.save(fig,'ch21_audit_zigzag',params=dict(block=8))
print(order[:12])
