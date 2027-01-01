# aqg verify 2: SQL, KV transactions, in-memory DB, bank, scheduler, crawler, stack traces, heavy hitters
import sqlite3, heapq, collections, asyncio, random, math, itertools, time
import numpy as np
print(sqlite3.sqlite_version)
db = sqlite3.connect(":memory:")
db.executescript("""
create table orders(order_id int, product_id int);
insert into orders values (1,1),(1,2),(1,3),(2,1),(2,2),(3,2),(3,3),(4,1),(4,2),(4,3),(5,1),(5,2),(5,2);
create table subs(user_id int, plan text, start_date text, end_date text);
insert into subs values (1,'a','2024-01-01','2024-03-01'),(1,'b','2024-03-01','2024-06-01'),(1,'c','2024-05-15','2024-07-01'),
 (2,'a','2024-01-01','2024-02-01'),(2,'b','2024-02-01',NULL),(3,'a','2024-01-01',NULL),(3,'b','2024-04-01','2024-05-01'),(4,'a','2024-01-01','2024-02-01');
create table salary(emp int, amount int, effective_date text);
insert into salary values (1,100,'2020-01-01'),(1,110,'2021-01-01'),(1,120,'2022-01-01'),(2,90,'2020-06-01'),(2,95,'2021-06-01'),(3,80,'2022-01-01');
""")
q1 = """select a.product_id p1, b.product_id p2, count(*) n from orders a join orders b
 on a.order_id=b.order_id and a.product_id<b.product_id group by 1,2 order by n desc, p1, p2 limit 5"""
print("pairs (naive, duplicates in order 5 present):", db.execute(q1).fetchall())
q1b = """with o as (select distinct order_id, product_id from orders)
 select a.product_id p1, b.product_id p2, count(*) n from o a join o b on a.order_id=b.order_id and a.product_id<b.product_id
 group by 1,2 order by n desc, p1, p2 limit 5"""
print("pairs (distinct):", db.execute(q1b).fetchall())
q2 = """select distinct a.user_id from subs a join subs b on a.user_id=b.user_id and a.rowid<b.rowid
 and a.start_date < coalesce(b.end_date,'9999-12-31') and b.start_date < coalesce(a.end_date,'9999-12-31')"""
print("overlapping users:", db.execute(q2).fetchall())
q2b = """select user_id, plan, start_date, end_date from (select *, max(coalesce(end_date,'9999-12-31')) over (partition by user_id order by start_date, rowid
 rows between unbounded preceding and 1 preceding) as prev_max from subs) where prev_max > start_date"""
print("window version (rows starting before an earlier one ended):", db.execute(q2b).fetchall())
q3 = """select s.emp, s.amount from salary s where s.effective_date=(select max(effective_date) from salary t where t.emp=s.emp and t.effective_date<='2022-06-30')"""
print("current salary asof 2022-06-30:", db.execute(q3).fetchall())
q3b = """select emp, amount from (select *, row_number() over (partition by emp order by effective_date desc) rn from salary) where rn=1"""
print("window version:", db.execute(q3b).fetchall())
q4 = """select o.order_id, count(distinct o.product_id) k from orders o group by 1 having k>=3"""
print("join-aggregate sample:", db.execute(q4).fetchall())
# ---- KV with nested transactions
class KV:
    _DEL = object()
    def __init__(s): s.base = {}; s.tx = []
    def begin(s): s.tx.append({})
    def set(s, k, v): (s.tx[-1] if s.tx else s.base)[k] = v
    def delete(s, k): (s.tx[-1] if s.tx else s.base).__setitem__(k, s._DEL) if s.tx else s.base.pop(k, None)
    def get(s, k):
        for lay in reversed(s.tx):
            if k in lay: return None if lay[k] is s._DEL else lay[k]
        return s.base.get(k)
    def commit(s):
        if not s.tx: raise RuntimeError("no tx")
        top = s.tx.pop(); tgt = s.tx[-1] if s.tx else s.base
        for k, v in top.items():
            if not s.tx and v is s._DEL: s.base.pop(k, None)
            else: tgt[k] = v
    def abort(s):
        if not s.tx: raise RuntimeError("no tx")
        s.tx.pop()
kv = KV(); kv.set("a", 1); kv.begin(); kv.set("a", 2); kv.begin(); kv.delete("a"); kv.set("b", 5)
print("KV nested:", kv.get("a"), kv.get("b")); kv.abort(); print("after inner abort:", kv.get("a"), kv.get("b")); kv.commit(); print("after commit:", kv.base)
kv.begin(); kv.delete("a"); kv.commit(); print("delete committed:", kv.base)
# randomized comparison against model of copying dict
rng = random.Random(1); ok = True
for trial in range(300):
    kv = KV(); stack = [{}]
    for _ in range(60):
        op = rng.choice(["set","del","begin","commit","abort","get"]); k = rng.choice("abc"); v = rng.randint(0, 9)
        if op == "set": kv.set(k, v); stack[-1][k] = v
        elif op == "del": kv.delete(k); stack[-1].pop(k, None)
        elif op == "begin": kv.begin(); stack.append(dict(stack[-1]))
        elif op == "commit" and len(stack) > 1: kv.commit(); top = stack.pop(); stack[-1] = top
        elif op == "abort" and len(stack) > 1: kv.abort(); stack.pop()
        ok &= all(kv.get(x) == stack[-1].get(x) for x in "abc")
print("KV random test vs copy-on-begin model:", ok)
# ---- in-memory DB: set/get/delete, scan with prefix/filter, TTL timestamps, compaction (append-only log)
import json, os, tempfile
class MemDB:
    def __init__(s, path=None): s.d = {}; s.exp = {}; s.log = path; s.n = 0
    def _w(s, rec):
        if s.log: open(s.log, "a").write(json.dumps(rec) + "\n"); s.n += 1
    def set(s, f, k, v, ts, ttl=None):
        s.d.setdefault(k, {})[f] = v; s.exp[(k, f)] = None if ttl is None else ts + ttl; s._w(["set", k, f, v, ts, ttl])
    def get(s, k, f, ts):
        e = s.exp.get((k, f))
        if e is not None and ts >= e: return None
        return s.d.get(k, {}).get(f)
    def delete(s, k, f, ts):
        ok = f in s.d.get(k, {}); s.d.get(k, {}).pop(f, None); s.exp.pop((k, f), None); s._w(["del", k, f, ts]); return ok
    def scan(s, k, ts, prefix=""):
        return sorted((f, v) for f, v in s.d.get(k, {}).items() if f.startswith(prefix) and not (s.exp[(k, f)] is not None and ts >= s.exp[(k, f)]))
    def compact(s, ts):
        live = [["set", k, f, v, ts, None if s.exp[(k, f)] is None else s.exp[(k, f)] - ts] for k, fs in s.d.items() for f, v in fs.items() if not (s.exp[(k, f)] is not None and ts >= s.exp[(k, f)])]
        tmp = s.log + ".tmp"
        with open(tmp, "w") as fh:
            for r in live: fh.write(json.dumps(r) + "\n")
            fh.flush(); os.fsync(fh.fileno())
        os.replace(tmp, s.log); s.n = len(live); return len(live)
# note set(f,k,...) signature mismatch avoided: use set(field,key) order consistently
d = tempfile.mkdtemp(); p = os.path.join(d, "log")
db1 = MemDB(p)
for t in range(1000): db1.set("f", f"k{t%10}", t, t, ttl=500 if t % 2 else None)
print("log lines before compaction", db1.n, "live", sum(len(v) for v in db1.d.values()))
print("scan k3 at t=2000:", db1.scan("k3", 2000), "get f at t=100 vs 2000 for k1:", db1.get("k1","f",100), db1.get("k1","f",2000))
print("compact ->", db1.compact(1000), "lines")
# ---- bank in levels
class Bank:
    def __init__(s): s.bal = {}; s.spent = collections.Counter(); s.sched = []; s.hist = {}; s.merged = {}
    def create(s, a, ts): 
        if a in s.bal: return False
        s.bal[a] = 0; s.hist[a] = [(ts, 0)]; return True
    def deposit(s, a, x, ts): s.bal[a] += x; s.hist[a].append((ts, s.bal[a])); return s.bal[a]
    def pay(s, a, x, ts):
        if s.bal.get(a, 0) < x: return None
        s.bal[a] -= x; s.spent[a] += x; s.hist[a].append((ts, s.bal[a])); return s.bal[a]
    def transfer(s, a, b, x, ts):
        if a == b or a not in s.bal or b not in s.bal or s.bal[a] < x: return False
        s.bal[a] -= x; s.bal[b] += x; s.spent[a] += x; s.hist[a].append((ts, s.bal[a])); s.hist[b].append((ts, s.bal[b])); return True
    def top_spenders(s, n): return sorted(s.spent.items(), key=lambda kv: (-kv[1], kv[0]))[:n]
    def balance_at(s, a, ts):
        h = [b for t, b in s.hist[a] if t <= ts]; return h[-1] if h else None
    def merge(s, a, b, ts):  # level 4: merge b into a, keep history
        s.bal[a] += s.bal.pop(b); s.spent[a] += s.spent.pop(b, 0); s.merged[b] = a; s.hist[a].append((ts, s.bal[a])); s.hist[a] += [(t, v) for t, v in s.hist.pop(b)]; s.hist[a].sort()
b = Bank(); [b.create(x, 0) for x in "xyz"]; b.deposit("x", 100, 1); b.transfer("x", "y", 30, 2); b.pay("y", 10, 3); b.pay("x", 80, 4)
print("bank:", b.bal, b.top_spenders(2), "balance_at x t=1,2:", b.balance_at("x", 1), b.balance_at("x", 2))
b.merge("x", "y", 5); print("after merge", b.bal)
# ---- scheduler with delays, priorities, dependencies, cancel
class Scheduler:
    def __init__(s): s.h = []; s.seq = itertools.count(); s.deps = {}; s.done = set(); s.waiting = {}; s.cancel = set(); s.log = []
    def add(s, name, run_at, prio=0, after=()):
        pending = [d for d in after if d not in s.done]
        if pending: s.waiting[name] = (run_at, prio, set(pending)); [s.deps.setdefault(d, []).append(name) for d in pending]
        else: heapq.heappush(s.h, (run_at, -prio, next(s.seq), name))
    def run_until(s, now):
        while s.h and s.h[0][0] <= now:
            t, _, _, n = heapq.heappop(s.h)
            if n in s.cancel: continue
            s.log.append((t, n)); s.done.add(n)
            for w in s.deps.pop(n, []):
                ra, pr, pend = s.waiting[w]; pend.discard(n)
                if not pend: del s.waiting[w]; heapq.heappush(s.h, (max(ra, t), -pr, next(s.seq), w))
s = Scheduler(); s.add("c", 0, after=["a", "b"]); s.add("a", 5); s.add("b", 2, prio=3); s.add("d", 2, prio=1); s.add("e", 2, prio=1); s.run_until(10)
print("scheduler order:", s.log)
# ---- crawler
web = {f"/p{i}": [f"/p{(3*i+1)%40}", f"/p{(i+7)%40}", "http://other.com/x"] for i in range(40)}
async def fetch(u, delay=0.005): await asyncio.sleep(delay); return web.get(u, [])
async def crawl(start, conc=8, limit=1000):
    seen = {start}; q = asyncio.Queue(); q.put_nowait(start); order = []; maxin = 0; inflight = 0
    async def worker():
        nonlocal inflight, maxin
        while True:
            u = await q.get()
            try:
                inflight += 1; maxin = max(maxin, inflight); links = await fetch(u); order.append(u)
                for l in links:
                    if l.startswith("/") and l not in seen and len(seen) < limit: seen.add(l); q.put_nowait(l)
            finally: inflight -= 1; q.task_done()
    ws = [asyncio.create_task(worker()) for _ in range(conc)]; await q.join()
    for w in ws: w.cancel()
    return order, maxin
t0 = time.time(); order, maxin = asyncio.run(crawl("/p0")); t1 = time.time() - t0
print("crawler: pages", len(order), "unique", len(set(order)), "max inflight", maxin, "time", round(t1, 3), "serial would be", round(0.005*len(order), 3))
# ---- stack traces to events
def stacks_to_events(samples):
    ev = []; cur = []
    for ts, stack in samples:
        i = 0
        while i < len(cur) and i < len(stack) and cur[i] == stack[i]: i += 1
        for f in reversed(cur[i:]): ev.append((ts, "end", f))
        for f in stack[i:]: ev.append((ts, "start", f))
        cur = list(stack)
    return ev, cur
samples = [(0, ["main"]), (1, ["main", "f"]), (2, ["main", "f", "g"]), (3, ["main", "f"]), (4, ["main", "h"]), (5, ["main", "h", "g"]), (7, [])]
ev, rest = stacks_to_events(samples)
print("events:", ev)
# recursion: same name repeated: f,f -> compare by position (works); f frame vs new call of f same position ambiguity:
ev2, _ = stacks_to_events([(0, ["f"]), (1, ["f"]), (2, ["f", "f"])]); print("ambiguity f calls:", ev2)
# ---- heavy hitters: Misra-Gries / Space-Saving
def space_saving(stream, m):
    cnt = {}; err = {}
    for x in stream:
        if x in cnt: cnt[x] += 1
        elif len(cnt) < m: cnt[x] = 1; err[x] = 0
        else:
            y = min(cnt, key=cnt.get); c = cnt.pop(y); err.pop(y); cnt[x] = c + 1; err[x] = c
    return cnt, err
class SpaceSaving:   # heap with lazy deletion -> O(log m)
    def __init__(s, m): s.m = m; s.c = {}; s.e = {}; s.h = []
    def add(s, x):
        if x in s.c: s.c[x] += 1; heapq.heappush(s.h, (s.c[x], x))
        elif len(s.c) < s.m: s.c[x] = 1; s.e[x] = 0; heapq.heappush(s.h, (1, x))
        else:
            while True:
                c, y = heapq.heappop(s.h)
                if s.c.get(y) == c: break
            del s.c[y]; s.e.pop(y); s.c[x] = c + 1; s.e[x] = c; heapq.heappush(s.h, (c + 1, x))
rng = np.random.default_rng(0); N = 10**6; K = 10**5
w = 1 / np.arange(1, K + 1)**1.1; w /= w.sum(); stream = rng.choice(K, N, p=w)
true = collections.Counter(stream.tolist()); topk = [k for k, _ in true.most_common(10)]
for m in (100, 1000):
    ss = SpaceSaving(m); [ss.add(int(x)) for x in stream]
    est = sorted(ss.c.items(), key=lambda kv: -kv[1])[:10]
    print("m", m, "top10 found", len(set(k for k, _ in est) & set(topk)), "max over-count in top10", max(ss.c[k] - true[k] for k, _ in est), "bound N/m", N // m, "min counter", min(ss.c.values()))
