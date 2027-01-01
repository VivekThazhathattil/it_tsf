import os,sys,itertools,math; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt
from scipy import stats
rng=np.random.default_rng(7)
# Q1 bit flipping on 4x4 array code (3,4)-regular
n=16;H=np.zeros((12,n),int)
for a_ in range(4):
    for b_ in range(4):
        j=4*a_+b_;H[a_,j]=1;H[4+b_,j]=1;H[8+(b_-a_)%4,j]=1
def seq(r,verbose=False):
    r=r.copy()
    for it in range(30):
        s=H@r%2
        if not s.any(): return r,it,True
        cnt=(H*s[:,None]).sum(0);j=int(np.argmax(cnt))
        if verbose: print('  unsat',np.nonzero(s)[0]+1,'cnt',cnt,'flip',j+1)
        if cnt[j]<2: return r,it,False
        r[j]^=1
    return r,30,False
cws=[np.array(m)@np.zeros((0,16),int) if False else None for m in []]
words=[]
for v in range(1,2**16):
    pass
# find codewords via nullspace
M=H.copy()%2;piv=[];r=0
for c in range(n):
    p=[i for i in range(r,12) if M[i,c]]
    if not p: continue
    M[[r,p[0]]]=M[[p[0],r]]
    for i in range(12):
        if i!=r and M[i,c]: M[i]^=M[r]
    piv.append(c);r+=1
free=[c for c in range(n) if c not in piv];basis=[]
for f_ in free:
    v=np.zeros(n,int);v[f_]=1
    for i,pc in enumerate(piv): v[pc]=M[i,f_]
    basis.append(v)
cwl=[]
for m in itertools.product([0,1],repeat=len(basis)):
    cwl.append(sum(mi*b_ for mi,b_ in zip(m,basis))%2 if any(m) else np.zeros(n,int))
cwl=np.array(cwl);wts=cwl.sum(1);print('Q1 k',len(basis),'weights',np.bincount(wts))
c=cwl[wts==np.min(wts[wts>0])][0] if False else None
cands=cwl[wts==6];print('n w6',len(cands));c0=cands[0];print('codeword',''.join(map(str,c0)),np.nonzero(c0)[0]+1,(H@c0%2).sum())
for e in [[2,7],[1,6],[3,4]]:
    r=c0.copy();r[[i-1 for i in e]]^=1;print('errors',e);res,it,ok=seq(r,True);print(' ->',ok,(res==c0).all(),it)
rates={}
for w in range(1,6):
    combos=list(itertools.combinations(range(n),w));
    if len(combos)>1500: combos=[combos[i] for i in rng.choice(len(combos),1500,replace=False)]
    ok=0
    for e in combos:
        r=np.zeros(n,int);r[list(e)]=1;ok+=(seq(r)[0]==0).all()
    rates[w]=ok/len(combos)
print('rates',rates)
ps=np.logspace(-2.5,-1,12);bl=[]
for p in ps:
    ntr=4000;e=(rng.random((ntr,n))<p).astype(int);bl.append(np.mean([not (seq(x)[0]==0).all() for x in e]))
fig,ax=plt.subplots(1,2,figsize=(8,3.3))
ax[0].bar(list(rates),[100*v for v in rates.values()],color='0.7');ax[0].set_xlabel('number of flipped bits $w$');ax[0].set_ylabel('percent corrected')
ax[1].loglog(ps,bl,'ko-',ms=3,label='serial bit flipping');ax[1].loglog(ps,1-(1-ps)**16,'r--',label='uncoded 16 bits');ax[1].set_xlabel('channel flip probability $p$');ax[1].set_ylabel('block error probability');ax[1].legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch21_more3_bitflip')
print('bl',list(zip(ps.round(4),bl)))
# Q2 bounded distance Golay (24,12), d=8; BSC p, BEC e
n=24
def pfail_bsc(p,t=3): return sum(math.comb(n,i)*p**i*(1-p)**(n-i) for i in range(t+1,n+1))
def pfail_bec(e,s=7): return sum(math.comb(n,i)*e**i*(1-e)**(n-i) for i in range(s+1,n+1))
print('Q2',pfail_bsc(.02),pfail_bec(.02),pfail_bsc(.05),pfail_bec(.05),'mixed 2t+e<8: ex t=1,e<=5; t=2 e<=3')
ps=np.logspace(-3,-.7,60)
# mixed errors/erasures: erasure prob e, error prob p on non-erased; success iff 2t+s<=7
def pfail_mix(e,p):
    bad=sum(math.comb(n,s)*e**s*(1-e)**(n-s) for s in range(8,n+1))
    for s in range(0,8):
        ps_=math.comb(n,s)*e**s*(1-e)**(n-s)
        tmax=(7-s)//2
        bad+=ps_*sum(math.comb(n-s,t)*p**t*(1-p)**(n-s-t) for t in range(tmax+1,n-s+1))
    return bad
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.loglog(ps,[pfail_bsc(p) for p in ps],'k-',label='BSC, errors only ($t=3$)');ax.loglog(ps,[pfail_bec(p) for p in ps],'r--',label='BEC, erasures only ($s\\leq 7$)')
ax.loglog(ps,[pfail_mix(p,p) for p in ps],'b-.',label='errors and erasures, each prob. $p$');ax.loglog(ps,[1-(1-p)**24 for p in ps],'c:',label='uncoded, 24 bits');ax.set_xlabel('bit error or erasure probability $p$');ax.set_ylabel('block failure probability');ax.legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch21_more3_golay')
print('mix',pfail_mix(.02,.02),pfail_mix(.01,.01))
# Q3 Huffman error propagation
code={'a':'0','b':'10','c':'110','d':'111'}
dec={v:k for k,v in code.items()}
def decode(bits):
    out=[];cur=''
    for b in bits:
        cur+=b
        if cur in dec: out.append(dec[cur]);cur=''
    return out
msg='abacabad';bs=''.join(code[x] for x in msg);print('Q3',bs,len(bs))
for pos in [1,2,5]:
    b=list(bs);b[pos]='1' if b[pos]=='0' else '0';print(pos,''.join(b),''.join(decode(b)),msg)
# larger: quantised Gaussian 8 levels, Huffman
from heapq import heappush,heappop
probs=stats.norm.pdf(np.linspace(-2.8,2.8,8));probs/=probs.sum()
def huff(p):
    h=[(pi,i,(i,)) for i,pi in enumerate(p)];lens=[0]*len(p);heap=[(pi,i,[i]) for i,pi in enumerate(p)];import heapq;heapq.heapify(heap);cnt=len(p)
    while len(heap)>1:
        a=heappop(heap);b=heappop(heap)
        for s in a[2]+b[2]:lens[s]+=1
        heappush(heap,(a[0]+b[0],cnt,a[2]+b[2]));cnt+=1
    return lens
lens=huff(probs);print('lens',lens,'avg',np.dot(lens,probs),'H',-np.sum(probs*np.log2(probs)))
# canonical codewords
order=sorted(range(8),key=lambda i:(lens[i],i));cw={};cd=0;pl=lens[order[0]]
for i in order:
    cd<<=(lens[i]-pl);pl=lens[i];cw[i]=format(cd,'0%db'%lens[i]);cd+=1
dec2={v:k for k,v in cw.items()};print(cw)
def dec_stream(bits):
    out=[];cur=''
    for b in bits:
        cur+=b
        if cur in dec2: out.append(dec2[cur]);cur=''
    return out
Ns=2000;syms=rng.choice(8,size=Ns,p=probs);bs=''.join(cw[s] for s in syms);wrong=[];rec=[]
for trial in range(1500):
    pos=rng.integers(0,len(bs)//2);b=list(bs[:len(bs)]);b[pos]='1' if b[pos]=='0' else '0';o=dec_stream(''.join(b))
    # count mismatched symbols until sync (same number of symbols decoded at end?)
    L=min(len(o),len(syms));mis=[i for i in range(L) if o[i]!=syms[i]]
    tail_ok=len(o)==len(syms)
    # find resync: last mismatch index vs first
    wrong.append(len(mis) if len(mis)<400 else 400);rec.append(tail_ok)
wrong=np.array(wrong);print('mean wrong symbols',wrong.mean(),'median',np.median(wrong),'frac equal-length',np.mean(rec),'frac only 1 wrong',np.mean(wrong<=1))
fig,ax=plt.subplots(figsize=(5.2,3.3));ax.hist(wrong,bins=np.arange(0,31)-.5,density=True,color='0.7');ax.set_xlabel('number of wrongly decoded symbols after one flipped bit');ax.set_ylabel('fraction of trials');ax.set_xlim(-.5,30)
fig.tight_layout()
fs.save(fig,'ch21_more3_huffprop')
# Q4 ARQ goodput
def goodput(k,p,h=32): n=k+h;return k/n*(1-p)**n
ks=np.logspace(1,5,200);fig,ax=plt.subplots(figsize=(5.2,3.4))
for p,c,l in zip([1e-2,1e-3,1e-4,1e-5],'rbck','-:--.'.replace('.','-')):
    g=goodput(ks,p);ax.semilogx(ks,g,c+('-' if l=='-' else l),label='$p=10^{%d}$'%round(math.log10(p)));kk=ks[np.argmax(g)];ax.plot(kk,g.max(),c+'o');print('Q4 p',p,'kopt',kk,g.max(),'approx',np.sqrt(32/p))
ax.set_xlabel('payload length $k$ (bit)');ax.set_ylabel('goodput $\\eta$');ax.legend(fontsize=8,loc='lower center')
fig.tight_layout()
fs.save(fig,'ch21_more3_arq')
# Q5 Hamming (7,4): peeling vs ML on BEC
Hh=np.array([[1,0,1,0,1,0,1],[0,1,1,0,0,1,1],[0,0,0,1,1,1,1]])
def peel_ok(E):
    E=set(E)
    while True:
        prog=False
        for r in Hh:
            unk=[j for j in range(7) if r[j] and j in E]
            if len(unk)==1: E.discard(unk[0]);prog=True
        if not prog:break
    return len(E)==0
def ml_ok(E):
    E=list(E)
    if not E:return True
    sub=Hh[:,E]
    # unique solution iff columns of sub independent over GF(2)
    M=sub.copy();rank=0
    for c in range(M.shape[1]):
        piv=[r for r in range(rank,3) if M[r,c]]
        if not piv:continue
        M[[rank,piv[0]]]=M[[piv[0],rank]]
        for r in range(3):
            if r!=rank and M[r,c]:M[r]^=M[rank]
        rank+=1
    return rank==len(E)
cnt=[(0,0,0)]*8;tab={}
for w in range(8):
    pl=ml=tot=0
    for E in itertools.combinations(range(7),w):
        tot+=1;pl+=not peel_ok(E);ml+=not ml_ok(E)
    tab[w]=(tot,pl,ml);print('w',w,tab[w])
es=np.linspace(0.001,.6,100)
Pp=lambda e:sum(tab[w][1]*e**w*(1-e)**(7-w) for w in range(8));Pm=lambda e:sum(tab[w][2]*e**w*(1-e)**(7-w) for w in range(8))
print('e=.1',Pp(.1),Pm(.1),'e=.2',Pp(.2),Pm(.2))
fig,ax=plt.subplots(figsize=(5.2,3.4));ax.loglog(es,[Pp(e) for e in es],'k-',label='peeling (iterative)');ax.loglog(es,[Pm(e) for e in es],'r--',label='ML (Gaussian elimination)');ax.loglog(es,es,'b:',label='uncoded bit');ax.set_xlabel('erasure probability $\\epsilon$');ax.set_ylabel('block failure probability');ax.legend(fontsize=8)
fig.tight_layout()
fs.save(fig,'ch21_more3_stopping')
r=c0.copy();r[[2,5]]^=1;print('errors [3,6] ->');res,it,ok=seq(r,True);print(ok,(res==c0).all(),np.nonzero(res^c0)[0]+1)
print('huff stats',np.mean(wrong<=1),np.mean(wrong<=3),np.mean(wrong>30),np.mean(wrong==0))
for e in itertools.combinations(range(16),2):
    r=c0.copy();r[list(e)]^=1;res,it,ok=seq(r)
    if not (res==c0).all(): print('FAIL',[i+1 for i in e],ok,it);_=seq(r,True);break
