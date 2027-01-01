import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, datetime
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
now=datetime.datetime.now().isoformat()
def bp(M):
    k=np.arange(M)-(M-1)/2;h=(np.sin(.4*np.pi*k)-np.sin(.2*np.pi*k))/(np.pi*np.where(k==0,1,k));h[k==0]=.2;return h*np.hamming(M)
w=np.linspace(1e-4,np.pi,4000);fig,ax=plt.subplots(figsize=(6.5,3.4))
ax.plot(w/np.pi,np.where((w>=.2*np.pi)&(w<=.4*np.pi),0,-120)*0+20*np.log10(np.where((w>=.2*np.pi)&(w<=.4*np.pi),1,1e-6)),'g:',lw=1.2,label='ideal')
for M,c,ls in ((31,'r','--'),(101,'k','-')):
    h=bp(M);H=abs(np.exp(-1j*np.outer(w,np.arange(M)))@h);ax.plot(w/np.pi,20*np.log10(np.maximum(H,1e-6)),c+ls,label=f'$M={M}$')
ax.set_ylim(-100,5);ax.set_xlim(0,1);ax.set_xticks([0,.2,.4,.6,.8,1]);ax.set_yticks([-100,-80,-60,-40,-20,0])
ax.set_xlabel(r'$\omega/\pi$');ax.set_ylabel(r'$20\log_{10}|H(\omega)|$ (dB)');ax.legend(frameon=False,loc='upper right')
fig.tight_layout()
fig.savefig('figures/ch32_bandpass.pdf',metadata={'Title':'ch32 Hamming-windowed bandpass filter gain','Subject':'script: scripts/fig_audit_ch32_bandpass.py; created '+now+'; params: band [0.2pi,0.4pi], M=31 and 101, Hamming window','Creator':'matplotlib'})
fig.savefig('scripts/_v_ch32_bandpass.png',dpi=110)
