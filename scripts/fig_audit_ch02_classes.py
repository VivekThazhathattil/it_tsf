"""Audit figure ch02: communicating classes, transient state and absorption (example of note-20241018#25)."""
from figstyle import *
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle
fig,ax=plt.subplots(figsize=(5.6,2.9)); ax.set_xlim(-0.4,8.2); ax.set_ylim(-1.9,2.7); ax.set_aspect('equal'); ax.axis('off')
pos={1:(1.0,1.0),2:(3.2,1.0),3:(5.2,0.2),4:(7.4,0.2)}
for k,(x,y) in pos.items(): ax.add_patch(Circle((x,y),0.42,fc='w',ec='k',lw=1.2,zorder=3)); ax.text(x,y,str(k),ha='center',va='center',zorder=4,fontsize=11)
ax.add_patch(Rectangle((0.2,0.15),3.8,1.7,fc='none',ec='r',ls='--',lw=1.1)); ax.text(2.1,2.3,r'closed recurrent class $\{1,2\}$',color='r',ha='center',fontsize=8.5)
ax.add_patch(Rectangle((6.75,-0.55),1.3,1.5,fc='none',ec='b',ls='-.',lw=1.1)); ax.text(7.4,1.05,r'absorbing $\{4\}$',color='b',ha='center',fontsize=8.5)
ax.text(5.2,-1.6,r'transient state $3$',color='k',ha='center',fontsize=8.5)
def arr(a,b,rad,lab,off,col='k'):
    (x1,y1),(x2,y2)=pos[a],pos[b]; d=np.hypot(x2-x1,y2-y1); u=((x2-x1)/d,(y2-y1)/d)
    p=FancyArrowPatch((x1+0.42*u[0],y1+0.42*u[1]),(x2-0.42*u[0],y2-0.42*u[1]),connectionstyle=f'arc3,rad={rad}',arrowstyle='-|>',mutation_scale=10,color=col,lw=1.1,zorder=2); ax.add_patch(p)
    ax.text((x1+x2)/2+off[0],(y1+y2)/2+off[1],lab,fontsize=8.5,ha='center',va='center',color=col)
arr(1,2,0.25,'0.5',(0,0.42)); arr(2,1,0.25,'0.2',(0,-0.42)); arr(3,1,-0.12,'0.3',(0.7,-0.4)); arr(3,4,0,'0.3',(0,0.22))
def loop(k,lab,dy,col='k'):
    x,y=pos[k]
    ax.add_patch(FancyArrowPatch((x-0.2,y+np.sign(dy)*0.38),(x+0.2,y+np.sign(dy)*0.38),connectionstyle=f'arc3,rad={-1.9*np.sign(dy)}',arrowstyle='-|>',mutation_scale=9,color=col,lw=1.0))
    ax.text(x,y+np.sign(dy)*1.0,lab,fontsize=8.5,ha='center',va='center',color=col)
loop(2,'0.8',1); loop(3,'0.4',-1); loop(4,'1',-1,'b')
ax.text(1.0,1.0-1.0,'0.5',fontsize=8.5,ha='center',va='center'); ax.add_patch(FancyArrowPatch((0.8,0.62),(1.2,0.62),connectionstyle='arc3,rad=1.9',arrowstyle='-|>',mutation_scale=9,color='k',lw=1.0))
save(fig,'ch02_classes',params=dict(P='P11=.5,P12=.5,P21=.2,P22=.8,P33=.4,P31=.3,P34=.3,P44=1'))
