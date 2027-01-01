import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, datetime, os
from matplotlib.patches import Circle
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
here=os.path.dirname(os.path.abspath(__file__)); out=os.path.join(os.path.dirname(here),'figures')
meta=lambda t:{'Title':t,'Subject':'script: '+os.path.abspath(__file__)+'; created '+datetime.datetime.now().isoformat()+'; params: h/a=0.281 point-vortex street','Creator':'matplotlib'}
def dim(ax,p,q,txt,off=(0,0),ha='center'):
    ax.annotate('',xy=q,xytext=p,arrowprops=dict(arrowstyle='<->',color='k',lw=0.9,shrinkA=0,shrinkB=0))
    ax.text((p[0]+q[0])/2+off[0],(p[1]+q[1])/2+off[1],txt,ha=ha,va='center',fontsize=12,bbox=dict(fc='w',ec='none',pad=1.5))
a,ha_=1.0,0.281;h=ha_*a;x0=2.2
# figure 1: geometry (schematic, h exaggerated for legibility)
hs=0.9
fig,ax=plt.subplots(figsize=(7.2,2.3))
ax.add_patch(Circle((0,0),0.55,fc='0.8',ec='k',lw=1))
ax.annotate('',xy=(-1.0,0),xytext=(-2.2,0),arrowprops=dict(arrowstyle='->',lw=1.2)); ax.text(-2.1,0.15,r'$U$',fontsize=11)
for k in range(5):
    xu=x0+1.6*k; xl=x0+0.8+1.6*k
    ax.plot(xu,hs/2,'ro',ms=9); ax.plot(xl,-hs/2,'bo',ms=9)
ax.plot([x0-0.8,x0+7.6],[hs/2]*2,'r:',lw=0.7);ax.plot([x0-0.8,x0+7.6],[-hs/2]*2,'b:',lw=0.7)
dim(ax,(x0,hs/2+0.45),(x0+1.6,hs/2+0.45),r'$a$',(0,0.2))
for xx in (x0,x0+1.6): ax.plot([xx]*2,[hs/2+0.1,hs/2+0.55],'k',lw=0.6)
dim(ax,(x0+4.0,-hs/2),(x0+4.0,hs/2),r'$h$',(0.2,0),ha='left')
ax.text(x0+6.9,hs/2+0.28,'clockwise',color='r',fontsize=9);ax.text(x0+6.9,-hs/2-0.35,'counter-clockwise',color='b',fontsize=9)
ax.set_aspect('equal');ax.set_xlim(-2.4,x0+9.2);ax.set_ylim(-1.0,1.3);ax.axis('off')
fig.tight_layout();fig.savefig(os.path.join(out,'ch42_vortex_street_geometry.pdf'),bbox_inches='tight',metadata=meta('ch42 Karman vortex street geometry (schematic)'))
# figure 2: streamlines of the street in the frame moving with the vortices, h/a=0.281
N=60;G=1.0
def psi(X,Y,Ui):
    p=Ui*Y
    for k in range(-N,N+1):
        p+=-(-G)/(2*np.pi)*0.5*np.log((X-k*a)**2+(Y-h/2)**2)   # top row, clockwise
        p+=-(G)/(2*np.pi)*0.5*np.log((X-a/2-k*a)**2+(Y+h/2)**2) # bottom row, counter-clockwise
    return p
Ui=G/(2*a)*np.tanh(np.pi*h/a)
X,Y=np.meshgrid(np.linspace(-0.2,2.7,500),np.linspace(-0.55,0.55,300))
fig,ax=plt.subplots(figsize=(7.2,3.0))
ax.contour(X,Y,psi(X,Y,Ui),levels=np.linspace(-0.6,0.6,25),colors='k',linewidths=0.6,linestyles='solid')
for k in range(0,3):
    ax.plot(k*a,h/2,'ro',ms=7);ax.plot(a/2+k*a,-h/2,'bo',ms=7)
dim(ax,(0,0.42),(a,0.42),r'$a$',(0,0.07));dim(ax,(2.25,-h/2),(2.25,h/2),r'$h$',(0.07,0),ha='left')
ax.set_aspect('equal');ax.set_xlim(-0.2,2.7);ax.set_ylim(-0.55,0.55)
ax.set_xlabel(r'$x/a$');ax.set_ylabel(r'$y/a$');fig.tight_layout()
fig.savefig(os.path.join(out,'ch42_vortex_street_streamlines.pdf'),metadata=meta('ch42 point-vortex street streamlines, frame moving with vortices'))
print('Ui',Ui)
for f in ('geometry','streamlines'): fig.savefig(os.path.join(os.environ.get('TMP','.'),'vs_%s.png'%f),dpi=80) if f=='streamlines' else None
