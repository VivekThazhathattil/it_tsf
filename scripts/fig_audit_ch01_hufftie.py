import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, datetime
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
# trees: node=(label,children) ; leaves labelled by probability
def tree(ax,t,x,y,dx,ec):
    lab,ch=t
    ax.text(x,y,lab,ha='center',va='center',fontsize=9,bbox=dict(boxstyle='round,pad=0.2',fc='w',ec=ec))
    n=len(ch)
    for j,c in enumerate(ch):
        cx=x+(j-(n-1)/2)*dx;cy=y-1
        ax.plot([x,cx],[y-0.15,cy+0.15],'k-',lw=0.8)
        ax.text((x+cx)/2+(0.07 if j else -0.07)*1,(y+cy)/2,str(j),fontsize=7,ha='center')
        tree(ax,c,cx,cy,dx*0.65,ec)
L=lambda s:(s,[])
A=('1',[('0.4',[L('0.2'),L('0.2')]),('0.6',[L('0.4'),('0.2',[L('0.1'),L('0.1')])])])
B=('1',[L('0.4'),('0.6',[L('0.2'),('0.4',[L('0.2'),('0.2',[L('0.1'),L('0.1')])])])])
fig,axs=plt.subplots(1,2,figsize=(7.4,3.2))
for ax,t,ttl in zip(axs,[A,B],['(a) lengths $2,2,2,3,3$','(b) lengths $1,2,3,4,4$']):
    tree(ax,t,0,0,2.4,'k')
    ax.set_xlim(-2.8,3.4);ax.set_ylim(-4.5,0.5);ax.axis('off');ax.text(0,-4.45,ttl,ha='center',fontsize=9)
fig.tight_layout()
fig.savefig('figures/ch01_huff_tiebreak.pdf',metadata={'Title':'ch01 Huffman tie-breaking trees, p=(0.4,0.2,0.2,0.1,0.1)','Subject':'script: scripts/fig_audit_ch01_hufftie.py; created '+datetime.datetime.now().isoformat()+'; params: lengths (2,2,2,3,3) and (1,2,3,4,4)','Creator':'matplotlib'})
