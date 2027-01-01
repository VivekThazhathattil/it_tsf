# aqg verify 1: rate limiters, LRU+TTL, retry jitter, async batch processor, SSE parser, token batcher
import time, random, asyncio, collections, heapq, threading, math, json
import numpy as np
# ---- token bucket with cost, per-tenant, burst
class TokenBucket:
    def __init__(s, rate, burst, now=0.0):
        s.rate, s.burst, s.tokens, s.t = rate, burst, burst, now
    def allow(s, cost, now):
        s.tokens = min(s.burst, s.tokens + (now - s.t) * s.rate); s.t = now
        if cost <= s.tokens: s.tokens -= cost; return True
        return False
    def wait_time(s, cost, now):
        s.allow(0, now); return max(0.0, (cost - s.tokens) / s.rate)
tb = TokenBucket(rate=10, burst=20)
print("TB burst:", [tb.allow(1, 0.0) for _ in range(25)].count(True), "of 25 at t=0")
# long-run: offered 20/s for 100 s, rate 10 -> accepted ~ 10*100+burst
tb = TokenBucket(10, 20); acc = sum(tb.allow(1, i/20) for i in range(2000)); print("TB offered 2000 in 100s accepted", acc, "bound", 10*100+20)
tb = TokenBucket(rate=1000, burst=4000); print("cost 3000 request ok:", tb.allow(3000,0), "then 3000 immediately:", tb.allow(3000,0), "wait", tb.wait_time(3000,0))
# fixed window boundary burst vs sliding window counter
def fixed_window(times, limit, W):
    cnt = collections.Counter(); out = []
    for t in times:
        w = int(t // W)
        if cnt[w] < limit: cnt[w] += 1; out.append(t)
    return out
def sliding_log(times, limit, W):
    dq = collections.deque(); out = []
    for t in times:
        while dq and dq[0] <= t - W: dq.popleft()
        if len(dq) < limit: dq.append(t); out.append(t)
    return out
def sliding_counter(times, limit, W):
    cur = {}; out = []
    for t in times:
        w = int(t // W); prev = cur.get(w-1, 0); c = cur.get(w, 0)
        est = prev * (1 - (t / W - w)) + c
        if est < limit: cur[w] = c + 1; out.append(t)
    return out
times = sorted([9.9 + 0.001*i for i in range(100)] + [10.0 + 0.001*i for i in range(100)])
for f in (fixed_window, sliding_log, sliding_counter):
    out = f(times, 100, 10.0)
    mx = max(sum(1 for u in out if t - 10 < u <= t) for t in out)
    print(f.__name__, "accepted", len(out), "max in any 10s window", mx)
# distributed: atomic update emulated by lock; without lock lost updates
class SharedStore:
    def __init__(s, lock): s.v = 100; s.lock = lock
    def take(s):
        if s.lock:
            with s.lock:
                if s.v > 0: s.v -= 1; return True
                return False
        else:
            v = s.v
            if v > 0: time.sleep(0.0001); s.v = v - 1; return True
            return False
for lock in (None, threading.Lock()):
    st = SharedStore(lock); res = []
    def worker():
        for _ in range(100): res.append(st.take())
    ths = [threading.Thread(target=worker) for _ in range(8)]
    [t.start() for t in ths]; [t.join() for t in ths]
    print("distributed check-then-act", "locked" if lock else "unlocked", "granted", sum(res), "of limit 100")
# ---- LRU with TTL
from collections import OrderedDict
class TTLCache:
    def __init__(s, cap, ttl, clock=time.monotonic): s.cap, s.ttl, s.clock, s.d = cap, ttl, clock, OrderedDict()
    def get(s, k):
        it = s.d.get(k)
        if it is None: return None
        v, exp = it
        if s.clock() >= exp: del s.d[k]; return None
        s.d.move_to_end(k); return v
    def put(s, k, v):
        s.d[k] = (v, s.clock() + s.ttl); s.d.move_to_end(k)
        if len(s.d) > s.cap: s.d.popitem(last=False)
now = [0.0]; c = TTLCache(2, 10, lambda: now[0])
c.put("a",1); now[0]=5; c.put("b",2); c.get("a"); c.put("c",3)
print("TTL: b evicted (LRU)", c.get("b"), "a", c.get("a")); now[0]=10.5; print("a expired:", c.get("a"), "c still", c.get("c"))
# lazy expiry leaves dead entries: expired entries occupy slots; heap-based sweep
c = TTLCache(1000, 1, lambda: now[0]); now[0]=0
for i in range(1000): c.put(i,i)
now[0]=5; print("expired but resident entries without sweep:", len(c.d))
# ---- retry with jitter: thundering herd
def herd(strategy, n=1000, cap_rps=1000, base=0.1, maxretry=30, seed=1):
    rng = np.random.default_rng(seed); events = []; done = 0; attempts = 0
    heap = [(0.0, i, 0) for i in range(n)]; heapq.heapify(heap); slots = collections.Counter()
    peak = collections.Counter()
    while heap:
        t, i, a = heapq.heappop(heap); attempts += 1
        w = int(t / 0.1)   # capacity per 0.1 s slot
        peak[w] += 1
        if slots[w] < cap_rps * 0.1: slots[w] += 1; done += 1
        elif a < maxretry:
            d = base * 2**a
            if strategy == "none": nt = t + base
            elif strategy == "exp": nt = t + d
            elif strategy == "full": nt = t + rng.uniform(0, d)
            elif strategy == "equal": nt = t + d/2 + rng.uniform(0, d/2)
            heapq.heappush(heap, (nt, i, a + 1))
    return done, attempts, max(peak.values()), max(w for w in peak)*0.1
for s in ("none", "exp", "full", "equal"):
    print("retry", s, "done/attempts/peak-per-slot/last slot time", herd(s))
# ---- async batch processor
class Api:
    def __init__(s, seed=0, p429=0.1, ptimeout=0.05, pbad=0.002, limit=100):
        s.rng = random.Random(seed); s.p429, s.pt, s.pbad, s.limit = p429, ptimeout, pbad, limit; s.inflight = 0; s.maxin = 0; s.calls = 0
    async def call(s, doc):
        s.calls += 1; s.inflight += 1; s.maxin = max(s.maxin, s.inflight)
        try:
            await asyncio.sleep(0.01 + s.rng.random()*0.01)
            if s.inflight > s.limit: raise RuntimeError("429 concurrency")
            r = s.rng.random()
            if doc % 997 == 13: raise ValueError("permanent 400")
            if r < s.p429: raise RuntimeError("429")
            if r < s.p429 + s.pt: raise asyncio.TimeoutError()
            return f"ok{doc}"
        finally: s.inflight -= 1
class Retryable(Exception): pass
async def run_all(docs, api, conc=100, max_retries=6, seed=0):
    rng = random.Random(seed); sem = asyncio.Semaphore(conc); results = {}; errors = {}
    async def one(d):
        for a in range(max_retries + 1):
            try:
                async with sem:
                    results[d] = await asyncio.wait_for(api.call(d), 1.0)
                return
            except (RuntimeError, asyncio.TimeoutError) as e:
                if a == max_retries: errors[d] = f"gave up: {e!r}"; return
                await asyncio.sleep(rng.uniform(0, 0.02 * 2**a))   # full jitter, sleep outside semaphore
            except ValueError as e: errors[d] = f"permanent: {e}"; return
    async with asyncio.TaskGroup() as tg:
        # bounded task creation: workers pull from a queue so 50k tasks need not exist at once
        q = asyncio.Queue()
        for d in docs: q.put_nowait(d)
        async def worker():
            while not q.empty(): await one(q.get_nowait())
        for _ in range(conc * 2): tg.create_task(worker())
    return results, errors
api = Api(); t0 = time.time(); res, err = asyncio.run(run_all(range(5000), api, conc=90))
print("batch: ok", len(res), "errors", len(err), "calls", api.calls, "max inflight", api.maxin, "time", round(time.time()-t0, 2), "s; sample error", list(err.items())[:1])
print("   extra calls ratio", api.calls/5000)
# naive gather of all coroutines peak memory-ish: number of live tasks
# ---- SSE parser
class SSEParser:
    def __init__(s): s.buf = b""; s.ev = {"data": [], "event": None, "id": None}
    def feed(s, chunk: bytes):
        s.buf += chunk; out = []
        while True:
            # find next line end (CRLF, LF, or CR; a trailing CR may be half of CRLF -> wait)
            i = -1
            for j, b in enumerate(s.buf):
                if b == 10: i = j; ll = 1; break
                if b == 13:
                    if j + 1 == len(s.buf): break
                    i = j; ll = 2 if s.buf[j+1] == 10 else 1; break
            if i < 0: break
            line = s.buf[:i].decode("utf-8"); s.buf = s.buf[i+ll:]
            if line == "":
                if s.ev["data"] or s.ev["event"]: out.append({"event": s.ev["event"] or "message", "data": "\n".join(s.ev["data"]), "id": s.ev["id"]})
                s.ev = {"data": [], "event": None, "id": s.ev["id"]}
            elif line.startswith(":"): pass
            else:
                f, _, v = line.partition(":"); v = v[1:] if v.startswith(" ") else v
                if f == "data": s.ev["data"].append(v)
                elif f == "event": s.ev["event"] = v
                elif f == "id": s.ev["id"] = v
        return out
stream = ("event: tok\ndata: {\"t\":\"h\u00e9llo\"}\n\n: keepalive\n\ndata: line1\ndata: line2\n\r\ndata: [DONE]\r\n\r\n").encode()
ref = SSEParser().feed(stream)
ok = True
rng = random.Random(3)
for trial in range(2000):
    cuts = sorted(rng.sample(range(1, len(stream)), rng.randint(1, 8))); parts = [stream[a:b] for a, b in zip([0]+cuts, cuts+[len(stream)])]
    p = SSEParser(); got = []
    for x in parts: got += p.feed(x)
    ok &= got == ref
print("SSE parser: events", len(ref), [e["data"] for e in ref], "all 2000 random splits equal:", ok)
# byte-level splits cut inside a multi-byte char: decode per line, not per chunk -> fine. naive per-chunk decode:
try: stream[:stream.index("\u00e9".encode())+1].decode()
except UnicodeDecodeError as e: print("naive per-chunk decode fails:", e.reason)
# ---- token/size-limited batcher
def batches(items, max_items, max_tokens, count):
    cur, tok = [], 0
    for it in items:
        n = count(it)
        if n > max_tokens: yield [it], "oversize"; continue
        if cur and (len(cur) == max_items or tok + n > max_tokens): yield cur, "ok"; cur, tok = [], 0
        cur.append(it); tok += n
    if cur: yield cur, "ok"
rng = np.random.default_rng(0); lens = rng.integers(5, 600, 1000); lens[10] = 9000
items = list(range(1000)); bs = list(batches(items, 64, 8000, lambda i: int(lens[i])))
print("batcher: batches", len(bs), "oversize", sum(1 for _, s in bs if s == "oversize"), "max tokens ok-batch", max(sum(lens[i] for i in b) for b, s in bs if s == "ok"), "max items", max(len(b) for b, _ in bs), "all covered", sorted(i for b,_ in bs for i in b) == items)
srt = sorted(items, key=lambda i: lens[i]); bs2 = list(batches(srt, 64, 8000, lambda i: int(lens[i])))
print("sorted-by-length batches", len(bs2), "(fewer batches, less padding)")
pad = lambda bs: sum(max(lens[i] for i in b)*len(b) - sum(lens[i] for i in b) for b, s in bs if s=="ok")
print("padding tokens unsorted", pad(bs), "sorted", pad(bs2))
