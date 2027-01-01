import numpy as np
import figstyle as fs, matplotlib.pyplot as plt
from matplotlib.patches import Circle
J=np.array([[.70,.05],[.05,.20]]);H=lambda p:-(p[p>0]*np.log2(p[p>0])).sum()
px,py=J.sum(1),J.sum(0);HX,HY,HXY=H(px),H(py),H(J.ravel());I=HX+HY-HXY
print('px',px,'py',py,'HX',HX,'HY',HY,'HXY',HXY,'HX|Y',HXY-HY,'HY|X',HXY-HX,'I',I)
q=np.outer(px,py);D=(J*np.log2(J/q)).sum();print('D(PXY||PXPY)',D,'product H',H(q.ravel()))
rho=(J[1,1]-px[1]*py[1])/np.sqrt(px[1]*px[0]*py[1]*py[0]);print('rho',rho,'gauss MI',-.5*np.log2(1-rho**2),'chi2 approx',(rho**2)/2/np.log(2)) 
print('P(Y=1|X=1)',J[1,1]/px[1],'P(Y=1|X=0)',J[0,1]/px[0],'H(Y|X=1)',H(np.array([J[1,0],J[1,1]])/px[1]),'H(Y|X=0)',H(np.array([J[0,0],J[0,1]])/px[0]))
fig,ax=plt.subplots(figsize=(5.2,2.8));ax.add_patch(Circle((-.55,0),1,fill=False,ec='k',lw=1.4));ax.add_patch(Circle((.55,0),1,fill=False,ec='r',ls='--',lw=1.4))
ax.text(-1.0,0,'$H(X|Y)$\n%.3f'%(HXY-HY),ha='center',va='center');ax.text(0,0,'$I(X;Y)$\n%.3f'%I,ha='center',va='center');ax.text(1.0,0,'$H(Y|X)$\n%.3f'%(HXY-HX),ha='center',va='center')
ax.text(-.9,1.2,'$H(X)=%.3f$'%HX,ha='center');ax.text(.9,1.2,'$H(Y)=%.3f$'%HY,ha='center',color='r');ax.text(0,-1.3,'$H(X,Y)=%.3f$ bits (whole shaded union)'%HXY,ha='center')
ax.set_xlim(-2,2);ax.set_ylim(-1.5,1.5);ax.set_aspect('equal');ax.axis('off')
fig.tight_layout();fs.save(fig,'ch03_more3_infodiag',params=dict(J=J.tolist()))
