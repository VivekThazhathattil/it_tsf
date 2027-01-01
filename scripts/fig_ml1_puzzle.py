import numpy as np, heapq, random, collections, matplotlib.pyplot as plt, figstyle as fs
random.seed(3); GOAL=(1,2,3,4,5,6,7,8,0)
def nbrs(s):
  i=s.index(0); r,c=divmod(i,3)
  for dr,dc in ((1,0),(-1,0),(0,1),(0,-1)):
    nr,nc=r+dr,c+dc
    if 0<=nr<3 and 0<=nc<3:
      j=nr*3+nc; l=list(s); l[i],l[j]=l[j],l[i]; yield tuple(l)
dist={GOAL:0}; q=collections.deque([GOAL])
while q:
  s=q.popleft()
  for t in nbrs(s):
    if t not in dist: dist[t]=dist[s]+1; q.append(t)
pos={v:(i//3,i%3) for i,v in enumerate(GOAL)}
h1=lambda s: sum(1 for a,b in zip(s,GOAL) if a!=b and a!=0)
h2=lambda s: sum(abs(i//3-pos[v][0])+abs(i%3-pos[v][1]) for i,v in enumerate(s) if v)
def astar(s0,h):
  op=[(h(s0),0,s0)]; g={s0:0}; cl=set(); e=0
  while op:
    f,gg,s=heapq.heappop(op)
    if s in cl: continue
    cl.add(s); e+=1
    if s==GOAL: return e
    for t in nbrs(s):
      if t not in g or gg+1<g[t]: g[t]=gg+1; heapq.heappush(op,(gg+1+h(t),gg+1,t))
st=collections.defaultdict(list)
for s,d in dist.items(): st[d].append(s)
ds=[8,12,16,20,24]; R={k:[] for k in ('0','1','2')}
for d in ds:
  S=random.sample(st[d],30)
  for k,h in (('0',lambda s:0),('1',h1),('2',h2)): R[k].append(np.mean([astar(s,h) for s in S]))
fig,ax=plt.subplots()
for (k,lab),m,c in zip((('0','$h=0$ (uniform cost)'),('1','$h_1$ misplaced tiles'),('2','$h_2$ Manhattan')),'osv','krb'): ax.semilogy(ds,R[k],c+m+'-',label=lab)
ax.set_xlabel('optimal solution length $d$'); ax.set_ylabel('mean nodes expanded'); ax.legend()
fs.save(fig,'ch33_ml_puzzle',params=dict(n_states=30,seed=3)); print(R)
