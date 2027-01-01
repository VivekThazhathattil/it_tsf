# aqg verify 4: ORM, tool layer, dedup, logger, failover, disconnect, pagination, infection, hashmap bug, skew, exactly-once
import sqlite3, threading, time, asyncio, random, collections, hashlib, itertools, math, abc, json, re
import numpy as np
# ---- mini ORM
class Field:
    def __init__(s, sqltype, pk=False): s.t, s.pk = sqltype, pk
class Model:
    db = None
    @classmethod
    def fields(c): return {k: v for k, v in vars(c).items() if isinstance(v, Field)}
    @classmethod
    def create_table(c):
        cols = ", ".join(f"{k} {f.t}{' PRIMARY KEY' if f.pk else ''}" for k, f in c.fields().items())
        c.db.execute(f"create table if not exists {c.__name__.lower()} ({cols})")
    def __init__(s, **kw):
        for k in s.fields():
            setattr(s, k, kw.get(k))
        extra = set(kw) - set(s.fields())
        if extra: raise TypeError(f"unknown fields {extra}")
    def save(s):
        ks = list(s.fields()); sql = f"insert or replace into {type(s).__name__.lower()} ({','.join(ks)}) values ({','.join('?'*len(ks))})"
        cur = s.db.execute(sql, [getattr(s, k) for k in ks]); pk = [k for k, f in s.fields().items() if f.pk]
        if pk and getattr(s, pk[0]) is None: setattr(s, pk[0], cur.lastrowid)
        return s
    @classmethod
    def filter(c, **kw):
        bad = set(kw) - set(c.fields())
        if bad: raise AttributeError(bad)         # identifiers are whitelisted; values are parameters
        w = " and ".join(f"{k}=?" for k in kw) or "1"
        rows = c.db.execute(f"select * from {c.__name__.lower()} where {w}", list(kw.values())).fetchall()
        return [c(**dict(zip(c.fields(), r))) for r in rows]
class User(Model):
    id = Field("integer", pk=True); name = Field("text"); age = Field("integer")
Model.db = sqlite3.connect(":memory:"); User.create_table()
User(name="ann", age=30).save(); User(name="bob'; drop table user;--", age=40).save()
print("ORM:", [(u.id, u.name) for u in User.filter(age=40)], [u.name for u in User.filter(name="ann")], "table still exists:", len(User.filter()))
# ---- tool-calling layer with multiple sources
class ToolSource(abc.ABC):
    @abc.abstractmethod
    def list_tools(self): ...
    @abc.abstractmethod
    def call(self, name, args): ...
class LocalSource(ToolSource):
    def __init__(s, fns): s.fns = fns
    def list_tools(s): return {n: {"required": f.__code__.co_varnames[:f.__code__.co_argcount]} for n, f in s.fns.items()}
    def call(s, n, a): return s.fns[n](**a)
class RemoteSource(ToolSource):   # stand-in for HTTP/MCP
    def __init__(s, tools): s.tools = tools
    def list_tools(s): return {n: {"required": r} for n, (r, _) in s.tools.items()}
    def call(s, n, a): return s.tools[n][1](a)
class Registry:
    def __init__(s): s.idx = {}
    def register(s, prefix, src):
        for n, sch in src.list_tools().items():
            q = f"{prefix}.{n}"
            if q in s.idx: raise ValueError(f"collision {q}")
            s.idx[q] = (src, n, sch)
    def dispatch(s, q, args):
        if q not in s.idx: return {"error": f"unknown tool {q}", "known": sorted(s.idx)}
        src, n, sch = s.idx[q]; miss = [r for r in sch["required"] if r not in args]
        if miss: return {"error": f"missing {miss}"}
        try: return {"ok": src.call(n, args)}
        except Exception as e: return {"error": repr(e)}
reg = Registry(); reg.register("calc", LocalSource({"add": lambda a, b: a + b, "div": lambda a, b: a / b})); reg.register("web", RemoteSource({"get": (("url",), lambda a: "page:" + a["url"])}))
print("TOOLS:", reg.dispatch("calc.add", {"a": 1, "b": 2}), reg.dispatch("calc.div", {"a": 1, "b": 0}), reg.dispatch("calc.add", {"a": 1}), reg.dispatch("web.get", {"url": "x"})["ok"], reg.dispatch("nope", {})["error"])
# ---- shapes / OCP
class Shape(abc.ABC):
    @abc.abstractmethod
    def area(self): ...
class Circle(Shape):
    def __init__(s, r): s.r = r
    def area(s): return math.pi * s.r**2
class Rect(Shape):
    def __init__(s, w, h): s.w, s.h = w, h
    def area(s): return s.w * s.h
class Triangle(Shape):
    def __init__(s, a, b, c): s.a, s.b, s.c = a, b, c
    def area(s): p = (s.a + s.b + s.c) / 2; return math.sqrt(p * (p - s.a) * (p - s.b) * (p - s.c))
print("SHAPES total area", round(sum(x.area() for x in (Circle(1), Rect(2, 3), Triangle(3, 4, 5))), 4), "expected", round(math.pi + 6 + 6, 4))
# ---- courses/grades
class Course:
    def __init__(s, code, credits): s.code, s.credits, s.enrolled, s.grades = code, credits, set(), {}
class Student:
    def __init__(s, sid): s.sid, s.courses = sid, {}
class Registrar:
    def __init__(s): s.students = {}; s.courses = {}
    def enroll(s, sid, code):
        st = s.students.setdefault(sid, Student(sid)); c = s.courses[code]
        if sid in c.enrolled: return False
        c.enrolled.add(sid); st.courses[code] = c; return True
    def grade(s, sid, code, g):
        if sid not in s.courses[code].enrolled: raise KeyError("not enrolled")
        s.courses[code].grades[sid] = g
    def gpa(s, sid):
        gs = [(c.credits, c.grades[sid]) for c in s.students[sid].courses.values() if sid in c.grades]
        return sum(cr * g for cr, g in gs) / sum(cr for cr, _ in gs) if gs else None
r = Registrar(); r.courses = {"M1": Course("M1", 4), "P1": Course("P1", 2)}; r.enroll(1, "M1"); r.enroll(1, "P1"); r.grade(1, "M1", 3.0); r.grade(1, "P1", 4.0); print("GPA", r.gpa(1), "expected", (4*3+2*4)/6, "dup enroll", r.enroll(1, "M1"))
# ---- thread-safe batching logger
class BatchLogger:
    def __init__(s, sink, max_n=100, max_wait=0.05):
        s.sink, s.max_n, s.max_wait = sink, max_n, max_wait; s.buf = []; s.cv = threading.Condition(); s.closed = False; s.t = threading.Thread(target=s._run); s.t.start()
    def log(s, m):
        with s.cv:
            if s.closed: raise RuntimeError("closed")
            s.buf.append(m)
            if len(s.buf) >= s.max_n: s.cv.notify()
    def _run(s):
        deadline = time.monotonic() + s.max_wait
        while True:
            with s.cv:
                while not s.closed and len(s.buf) < s.max_n and time.monotonic() < deadline: s.cv.wait(max(0, deadline - time.monotonic()))
                batch, s.buf = s.buf[:s.max_n], s.buf[s.max_n:]; stop = s.closed and not batch
            if batch: s.sink(batch)       # I/O outside the lock
            deadline = time.monotonic() + s.max_wait
            if stop: return
    def close(s):
        with s.cv: s.closed = True; s.cv.notify()
        s.t.join()
out = []; lg = BatchLogger(lambda b: out.append(len(b))); 
def prod(k):
    for i in range(5000): lg.log((k, i))
ths = [threading.Thread(target=prod, args=(k,)) for k in range(8)]; [t.start() for t in ths]; [t.join() for t in ths]; lg.close()
print("LOGGER delivered", sum(out), "of 40000 in", len(out), "batches, max batch", max(out))
# ---- failover pool with circuit breaker
class Provider:
    def __init__(s, name, fail_p, lat): s.name, s.fail_p, s.lat, s.calls, s.rng = name, fail_p, lat, 0, random.Random(hash(name) % 1000)
    async def call(s, req):
        s.calls += 1; await asyncio.sleep(s.lat)
        if s.rng.random() < s.fail_p: raise RuntimeError(f"{s.name} failed")
        return f"{s.name}:{req}"
class Breaker:
    def __init__(s, thr=5, cool=1.0): s.fails, s.thr, s.cool, s.open_until = 0, thr, cool, 0
    def available(s, now): return now >= s.open_until
    def ok(s): s.fails = 0
    def bad(s, now):
        s.fails += 1
        if s.fails >= s.thr: s.open_until = now + s.cool; s.fails = 0
async def pool_call(provs, brs, req, timeout=0.2):
    last = None
    for p in provs:
        b = brs[p.name]; now = time.monotonic()
        if not b.available(now): continue
        try: r = await asyncio.wait_for(p.call(req), timeout); b.ok(); return r
        except (RuntimeError, asyncio.TimeoutError) as e: b.bad(time.monotonic()); last = e
    raise RuntimeError(f"all providers failed: {last!r}")
async def pool_demo():
    provs = [Provider("A", 0.9, 0.001), Provider("B", 0.05, 0.002), Provider("C", 0.0, 0.003)]; brs = {p.name: Breaker() for p in provs}; ok = 0
    for i in range(500):
        try: await pool_call(provs, brs, i); ok += 1
        except RuntimeError: pass
    return ok, [p.calls for p in provs]
print("POOL (A 90% failing, B 5%, C fine): success", asyncio.run(pool_demo()))
async def pool_demo2():
    provs = [Provider("A", 0.9, 0.001), Provider("B", 0.05, 0.002), Provider("C", 0.0, 0.003)]; brs = {p.name: Breaker(10**9) for p in provs}; ok = 0
    for i in range(500):
        try: await pool_call(provs, brs, i); ok += 1
        except RuntimeError: pass
    return ok, [p.calls for p in provs]
print("   same without breaker (calls to A,B,C):", asyncio.run(pool_demo2()))
# ---- streaming handler with disconnect
async def generate(cancelled_log):
    try:
        for i in range(1000): await asyncio.sleep(0.001); yield f"tok{i}"
    finally: cancelled_log.append("generator closed")     # release KV cache slot here
async def handler(client_gone, log):
    sent = 0; gen = generate(log)
    try:
        async for tok in gen:
            if client_gone.is_set(): raise ConnectionResetError
            sent += 1
    except (ConnectionResetError, asyncio.CancelledError): log.append(f"stopped after {sent}"); raise
    finally: await gen.aclose()
async def disc():
    log = []; ev = asyncio.Event(); t = asyncio.create_task(handler(ev, log)); await asyncio.sleep(0.05); t.cancel()
    try: await t
    except asyncio.CancelledError: pass
    return log
print("DISCONNECT", asyncio.run(disc()))
# ---- paginated REST
class FakeServer:
    def __init__(s, n, ps_default=10): s.items = list(range(n)); s.ps = ps_default; s.calls = 0
    def get(s, page, size=None):
        s.calls += 1; size = min(size or s.ps, 50); a = page * size; return {"items": s.items[a:a + size], "total": len(s.items), "page_size": size}
def fetch_all(sv, size=50):
    out = []; p = 0
    while True:
        r = sv.get(p, size); out += r["items"]; p += 1
        if len(r["items"]) < r["page_size"] or len(out) >= r["total"]: return out
for n in (0, 1, 49, 50, 51, 100, 1234):
    sv = FakeServer(n); assert fetch_all(sv) == list(range(n)), n
print("PAGINATION ok for n=0,1,49,50,51,100,1234; calls for n=100:", (lambda s: (fetch_all(s), s.calls)[1])(FakeServer(100)), " pages ceil(n/size) =", math.ceil(100/50))
# naive "total_pages = total // size" bug
def buggy(sv, size=50):
    r = sv.get(0, size); pages = r["total"] // size; out = r["items"]
    for p in range(1, pages): out += sv.get(p, size)["items"]
    return out
print("   floor-division bug returns", len(buggy(FakeServer(1234))), "of 1234;", "page_size silently capped at 50 when asking 200:", len(FakeServer(1234).get(0, 200)["items"]))
# ---- infection spread simulation
def sir(adj, p, seed, rng, live=False):
    # one-step infectious period; frontier = currently infectious nodes. live=True is the bug: new cases are appended to the list being iterated
    state = {u: "S" for u in adj}; state[seed] = "I"; frontier = [seed]; hist = []
    while frontier:
        new = []; todo = frontier
        for u in todo:
            for v in adj[u]:
                if state[v] == "S" and rng.random() < p:
                    state[v] = "I"
                    (todo if live else new).append(v)
        for u in frontier: state[u] = "R"
        frontier = new if not live else [u for u in state if state[u] == "I"]
        hist.append(sum(1 for x in state.values() if x != "S"))
        if live: frontier = []
    return hist
import networkx as nx
G = nx.erdos_renyi_graph(2000, 4 / 2000, seed=1); adj = {u: list(G[u]) for u in G}
for live in (False, True):
    runs = [sir(adj, 0.3, 0, random.Random(sd), live=live) for sd in range(300)]
    big = [r for r in runs if r[-1] > 100]
    print("SIR", "BUGGY live-loop" if live else "synchronous", "mean final size", round(np.mean([r[-1] for r in runs]), 1), "outbreaks>100:", len(big), "mean duration (steps) of outbreaks", round(np.mean([len(r) for r in big]), 1))
# also: attack rate on a complete graph vs formula
Gk = {u: [v for v in range(60) if v != u] for u in range(60)}
# ---- HashMap tally double counting
words = "a b a c b a".split()
def tally_bug(ws):
    d = collections.defaultdict(int)
    for w in ws:
        d[w] += 1
        if w in d: d[w] += 1       # bug: counts again
    return dict(d)
print("TALLY bug", tally_bug(words), "correct", dict(collections.Counter(words)))
def tally_bug2(batches):             # double counting when batches overlap / retried
    d = collections.Counter()
    for b in batches: d.update(b)
    return d
print("   retried batch double counts:", dict(tally_bug2([["a", "b"], ["a", "b"], ["c"]])), "-> dedupe by batch id")
# ---- Spark skew: simulate partition sizes
rng = np.random.default_rng(0); N = 10**6; K = 1000; w = 1 / np.arange(1, K + 1)**1.3; w /= w.sum()
keys = rng.choice(K, N, p=w); P = 32
part = np.array([hash(int(k)) % P for k in range(K)])[keys]
loads = np.bincount(part, minlength=P); print("SKEW: hash partition rows max/mean", round(loads.max() / loads.mean(), 2), "hot key share", round((keys == 0).mean(), 3))
S = 16; salt = rng.integers(0, S, N); part2 = np.array([(hash((int(k)), s)) % P for k, s in zip(keys[:0], salt[:0])] or [0])
pairs = (keys.astype(np.int64) * S + salt); part2 = (pairs * 2654435761 % (2**32)) % P
loads2 = np.bincount(part2, minlength=P); print("   after salting hot keys into", S, "sub-keys: max/mean", round(loads2.max() / loads2.mean(), 2), "(dimension table row for a hot key replicated", S, "times)")
# ---- Kafka -> Delta duplicates: at-least-once + idempotent commit
class Sink:
    def __init__(s): s.rows = []; s.committed = {}      # batch_id -> offsets
    def write_naive(s, offsets, crash_after=None):
        for i, o in enumerate(offsets):
            if crash_after is not None and i == crash_after: raise RuntimeError("crash")
            s.rows.append(o)
    def write_txn(s, batch_id, offsets):
        if batch_id in s.committed: return            # idempotent: same batch_id already committed
        s.committed[batch_id] = list(offsets); s.rows += offsets   # atomic in a real table commit
def run(naive):
    sk = Sink(); offs = list(range(0, 10)); ck = 0
    for attempt in range(2):
        try:
            if naive: sk.write_naive(offs, crash_after=6 if attempt == 0 else None)
            else:
                if attempt == 0: raise RuntimeError("crash before commit")   # all-or-nothing: nothing written
                sk.write_txn(0, offs)
            break
        except RuntimeError: continue
    return sorted(sk.rows)
print("EXACTLY-ONCE: naive replay rows", run(True), "\n   txn+batch id rows", run(False))
