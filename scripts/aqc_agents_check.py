# numerical checks for notes/onenote/aqc.tex (agents part); every number quoted in the answers comes from here
import numpy as np, math, hashlib, json, subprocess, sys, time, tempfile, os, re
rng=np.random.default_rng(0)
print("== Q1 token cost of loop")
S,a=2000,800
for n in (10,20,50):
    tot=n*S+a*n*(n+1)//2-0  # input tokens re-read, step k reads S+(k-1)a  -> use k-1
    tot=sum(S+(k-1)*a for k in range(1,n+1)); out=200*n
    pin,pout=3e-6,15e-6
    nocache=tot*pin+out*pout
    # cache: prefix re-read at 0.1 price, new tokens written at 1.25
    new=S+a*(n-1); cached=tot-new
    c=cached*0.1*pin+new*1.25*pin+out*pout
    print(n,tot,round(nocache,3),round(c,3),round(nocache/c,2))
print("== Q3 agent loop")
def fake_llm(hist):
    # scripted: first calls a flaky tool, then a bad tool name, then finishes
    k=sum(1 for h in hist if h[0]=='assistant')
    plan=[('call','search',{'q':'flow'}),('call','sarch',{'q':'x'}),('call','search',{'q':'flow'}),('final','done',None)]
    return plan[min(k,3)]
calls={'n':0}
def search(q):
    calls['n']+=1
    if calls['n']<2: raise TimeoutError('tool timeout')
    return f'results for {q}'
TOOLS={'search':search}
def run(task,max_steps=8,max_retries=2):
    hist=[('user',task)];
    for step in range(max_steps):
        kind,name,args=fake_llm(hist); hist.append(('assistant',(kind,name)))
        if kind=='final': return 'FINAL',step+1,hist
        if name not in TOOLS: hist.append(('tool',f'error: unknown tool {name}; available {list(TOOLS)}')); continue
        for t in range(max_retries+1):
            try: hist.append(('tool',TOOLS[name](**args))); break
            except TimeoutError as e: hist.append(('tool',f'retry {t+1}: {e}'))
        else: hist.append(('tool','error: giving up'))
    return 'BUDGET',max_steps,hist
r=run('q'); print(r[0],r[1]); [print(h) for h in r[2]]
print("== Q4 loop detection")
def detect(actions,w=3,rep=3):
    for L in range(1,w+1):
        if len(actions)>=L*rep and all(actions[-L*(i+1):len(actions)-L*i]==actions[-L:] for i in range(rep)): return L
    return 0
seq=[('read','a'),('edit','b'),('test','c'),('edit','b'),('test','c'),('edit','b'),('test','c')]
print(detect(seq), detect(seq[:5]))
print("== Q5 constrained decoding toy")
# vocab of tokens, grammar: {"city":"<word>","n":<digit>}
vocab=['{','}','"city"','"n"',':',',','Paris','Rome','1','2','hello','the','\n']
fsm={0:{'{':1},1:{'"city"':2},2:{':':3},3:{'Paris':4,'Rome':4},4:{',':5},5:{'"n"':6},6:{':':7},7:{'1':8,'2':8},8:{'}':9}}
def gen(constrained,temp=1.0):
    st=0;out=[];  
    for _ in range(12):
        if st==9: break
        logits=rng.normal(0,1,len(vocab))
        if constrained:
            for i,t in enumerate(vocab):
                if t not in fsm[st]: logits[i]=-1e9
        p=np.exp(logits/temp-np.max(logits/temp)); p/=p.sum(); t=vocab[rng.choice(len(vocab),p=p)]
        out.append(t)
        if constrained: st=fsm[st][t]
        else:
            if t in fsm.get(st,{}): st=fsm[st][t]
    return ''.join(out)
def valid(s):
    try: j=json.loads(s); return set(j)=={'city','n'} and j['city'] in('Paris','Rome') and j['n'] in(1,2)
    except: return False
for c in (False,True):
    print(c,np.mean([valid(gen(c)) for _ in range(2000)]))
print("== Q7 tool retrieval")
from sklearn.feature_extraction.text import TfidfVectorizer
tools={'get_weather':'current weather temperature forecast for a city','search_flights':'search flights between airports on a date','book_flight':'book a flight reservation for a passenger','cancel_booking':'cancel an existing reservation booking','send_email':'send an email message to a recipient','read_email':'read inbox email messages','create_event':'create calendar event meeting at a time','list_events':'list calendar events for a day','get_stock_price':'get stock market price quote for ticker','convert_currency':'convert amount between currencies exchange rate','translate_text':'translate text into another language','run_sql':'run a SQL query on the database','create_ticket':'open a support ticket issue','refund_order':'refund a customer order payment','track_order':'track order shipment status delivery','search_web':'search the web for pages','read_file':'read a file from disk','write_file':'write content to a file on disk','run_python':'execute python code and return output','calc':'evaluate arithmetic expression'}
queries=[('will it rain in Pune tomorrow','get_weather'),('i want my money back for order 55','refund_order'),('where is my parcel','track_order'),('move my 3pm meeting calendar','create_event'),('how many euros is 50 dollars','convert_currency'),('what did the contract email say in my inbox','read_email'),('find me a flight to Delhi on friday','search_flights'),('run this code and show output','run_python')]
names=list(tools); v=TfidfVectorizer(stop_words='english').fit(list(tools.values())+[q for q,_ in queries]); M=v.transform(tools.values())
for k in (1,3,5):
    hit=0
    for q,t in queries:
        s=(M@v.transform([q]).T).toarray().ravel(); top=[names[i] for i in np.argsort(-s)[:k]]; hit+=t in top
    print('top',k,hit,'/',len(queries))
print('schema tokens: 100 tools x 150 =',100*150,' vs top5 =',5*150)
print("== Q8 call-or-answer threshold")
# call tool if p_wrong*L_wrong > c_call ; with confidence calibrated
Lw,cc=10,1.0; print('threshold p_wrong >',cc/Lw,' i.e. confidence <',1-cc/Lw)
print("== Q10 multi-agent")
for k in (2,4,8): 
    f=0.8; print(k,'amdahl',round(1/((1-f)+f/k),2), 'pairs',k*(k-1)//2)
# tokens: single agent 50k; k subagents each reread shared context C=20k + own work 10k + merge 
C,w,k=20_000,10_000,4; print('multi tokens',k*(C+w)+ k*2_000+ (C+k*2_000), 'single',C+k*w)
print("== Q11 memory scoring")
now=100.; items=[('prefers metric units',2,0.9,10.),('flight booked for Friday',90,0.8,3.),('typo fixed in README',99,0.1,1.),('user is allergic to peanuts',5,1.0,10.)]
q_rel={'prefers metric units':0.2,'flight booked for Friday':0.9,'typo fixed in README':0.1,'user is allergic to peanuts':0.1}
lam=0.99
for name,t,imp,_ in items:
    rec=lam**(now-t); rel=q_rel[name]; print(name,round(rec,3),imp,rel,'score',round(rec+imp+rel,3))
print("== Q12 compaction retention")
for p in (0.95,0.9,0.8):
    print(p,[round(p**c,3) for c in (1,3,5,10)])
print("== Q13 conflicting tools")
def post(pa,pb,prior=0.5):
    lo=math.log(prior/(1-prior))+math.log(pa/(1-pa))-math.log(pb/(1-pb)); return 1/(1+math.exp(-lo))
print(post(0.9,0.7), post(0.9,0.9), post(0.7,0.9))
# correlated sources: both read same upstream: 2 votes -> 1
print("== Q14 approval threshold")
for pe,L,cr in ((0.01,1000,5),(0.001,1000,5),(0.01,100000,5),(0.05,50,5)):
    print(pe,L,cr,'review' if pe*L>cr else 'auto', pe*L)
print("== Q15 taint")
class Policy:
    def __init__(s): s.tainted=False
    def call(s,tool,args):
        if tool in('read_web','read_email'): s.tainted=True; return 'ok'
        if tool in('send_email','http_post') and s.tainted and not args.get('approved'): return 'BLOCK'
        return 'ok'
p=Policy(); print([p.call('send_email',{}),p.call('read_email',{}),p.call('send_email',{}),p.call('send_email',{'approved':True})])
print("== Q16 sandbox timeout")
code="while True: pass"
t=time.time()
try: subprocess.run([sys.executable,'-I','-c',code],timeout=2,capture_output=True)
except subprocess.TimeoutExpired: print('killed after',round(time.time()-t,1),'s')
code2="x=[0]*10**9"; 
print("== Q17 pass^k")
for p in (0.9,0.8,0.6):
    print(p,[round(1-(1-p)**k,3) for k in (1,3,8)],[round(p**k,3) for k in (1,3,8)])
# CI
for n,s in((50,40),(200,160),(500,400)):
    ph=s/n; h=1.96*math.sqrt(ph*(1-ph)/n); print(n,ph,round(h,3))
print("== Q18 drift dilution")
G=100 # goal tokens; context grows; each noise token has logit lower by d
for d in (0,1,2):
    print(d,[round(G/(G+N*math.exp(-d)),3) for N in (1000,10000,100000)])
print("== Q19 latency")
L_llm,L_tool=3.0,1.0; n=8
print('serial',n*(L_llm+L_tool),'parallel 3 tool calls per round -> rounds',math.ceil(n/3), math.ceil(n/3)*(L_llm+L_tool))
print("== Q20 escalation")
# calibrated confidence c ~ Beta(4,1.5); correct w.p. c. cost wrong action 20, escalate 3
from scipy.stats import beta
c=beta(4,1.5).rvs(200000,random_state=1); ok=rng.random(c.size)<c
for th in (0,0.3,0.5,0.7,0.8,0.9):
    esc=c<th; cost=np.where(esc,3,np.where(ok,0,20)).mean(); print(th,round(esc.mean(),3),round(cost,3))
print('analytic th=3/20=0.85 -> escalate if 1-c>',3/20)
print("== Q21 merkle")
import tempfile
d=tempfile.mkdtemp(); 
for dd in('a','b','c'):
    os.makedirs(f'{d}/{dd}'); 
    for i in range(4): open(f'{d}/{dd}/f{i}.py','w').write(f'{dd}{i}')
def h(path):
    if os.path.isfile(path): return hashlib.sha256(open(path,'rb').read()).hexdigest()
    return hashlib.sha256(''.join(h(os.path.join(path,x)) for x in sorted(os.listdir(path))).encode()).hexdigest()
def diff(p1,p2,hs1,hs2,cnt):
    pass
def tree(path):
    t={'h':h(path)}
    if os.path.isdir(path): t['c']={x:tree(os.path.join(path,x)) for x in sorted(os.listdir(path))}
    return t
t0=tree(d); open(f'{d}/b/f2.py','w').write('changed'); t1=tree(d)
visited=[0]
def changed(a,b):
    visited[0]+=1
    if a['h']==b['h']: return []
    if 'c' not in a: return ['leaf']
    out=[]
    for k in a['c']: out+=changed(a['c'][k],b['c'][k])
    return out
print(len(changed(t0,t1)),'changed leaf; nodes visited',visited[0],'of',1+3+12)
print("== Q22 click hit")
from scipy.stats import norm
for sigma in (5,10,20):
    w,hh=80,30  # button px
    print(sigma, round((2*norm.cdf(w/2/sigma)-1)*(2*norm.cdf(hh/2/sigma)-1),3))
print("== Q26 reflection")
for b,c in((0.1,0.3),(0.2,0.1),(0.05,0.5)):
    p=0.5; tr=[]
    for t in range(6): tr.append(round(p,3)); p=p*(1-b)+(1-p)*c
    print(b,c,tr,'fixed',round(c/(b+c),3))
print("== Q27 guardrail base rate")
for tpr,fpr,base in((0.99,0.01,0.001),(0.99,0.001,0.001),(0.95,0.01,0.01)):
    print(tpr,fpr,base,round(tpr*base/(tpr*base+fpr*(1-base)),3))
print('two filters in sequence each fpr .02: fpr',1-(0.98**2),'(OR) ; both must agree (AND)',0.02**2)
