"""Viterbi trellis of the (7,5)_8 convolutional code for the received sequence of Q21 (ch21:conv): path metrics and survivor path."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import figstyle as fs
import matplotlib.pyplot as plt
rx=[(1,1),(0,0),(0,0),(0,1),(0,0),(1,1)]; msg=[1,0,1,1,0,0]
S=[(0,0),(0,1),(1,0),(1,1)]; lab=lambda s:f'{s[0]}{s[1]}'   # state (s1,s0): last two input bits (most recent first)
INF=99; M={s:INF for s in S}; M[(0,0)]=0; hist=[dict(M)]; back=[]
for r in rx:
    N={s:INF for s in S}; B={}
    for (s1,s0),v in M.items():
        if v>=INF: continue
        for b in (0,1):
            y=((b+s1+s0)%2,(b+s0)%2); d=(y[0]!=r[0])+(y[1]!=r[1]); ns=(b,s1)
            if v+d<N[ns]: N[ns]=v+d; B[ns]=((s1,s0),b)
    M=N; hist.append(dict(M)); back.append(B)
path=[(0,0)]; st=(0,0)
for b in msg: st=(b,st[0]); path.append(st)
fig,ax=plt.subplots(figsize=(7.2,3.4)); y={s:3-i for i,s in enumerate(S)}
for t in range(6):
    for (s1,s0) in S:
        if hist[t][(s1,s0)]>=INF: continue
        for b in (0,1):
            ns=(b,s1); on=(path[t]==(s1,s0) and path[t+1]==ns)
            ax.plot([t,t+1],[y[(s1,s0)],y[ns]],color='r' if on else '0.65',ls='-' if b==0 else '--',lw=2.0 if on else 0.8,zorder=1)
for t in range(7):
    for s in S:
        v=hist[t][s]
        if v>=INF: continue
        on=path[t]==s
        ax.plot(t,y[s],'o',ms=15,mfc='w',mec='r' if on else 'k',mew=1.4,zorder=2); ax.text(t,y[s],str(v),ha='center',va='center',fontsize=9,zorder=3)
for t,r in enumerate(rx): ax.text(t+0.5,3.55,f'{r[0]}{r[1]}',ha='center',fontsize=10)
ax.text(-0.5,3.55,'received',ha='right',fontsize=9)
ax.set_yticks([y[s] for s in S]); ax.set_yticklabels([lab(s) for s in S]); ax.set_xticks(range(7)); ax.set_xticklabels(['0']+[f'{t}\n(input {msg[t-1]})' for t in range(1,7)],fontsize=8)
ax.set_xlabel('trellis step (input bit)'); ax.set_ylabel('state (last two input bits)'); ax.set_xlim(-0.4,6.4); ax.set_ylim(-0.5,3.9)
ax.plot([],[],'-',color='0.65',label='input $0$'); ax.plot([],[],'--',color='0.65',label='input $1$'); ax.plot([],[],'r-',lw=2,label='survivor path (decoded)'); ax.legend(loc='lower center',ncol=3,fontsize=8,bbox_to_anchor=(0.5,-0.42))
fs.save(fig,'ch21_audit_trellis',params=dict(received=rx,message=msg))
print(hist,path)
