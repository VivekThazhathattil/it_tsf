# aqg verify 3: classic algorithms (Meta, Amazon, Cursor, xAI, OpenAI)
import heapq, collections, random, itertools, re, sys, functools, hashlib, os, tempfile, math, time
import numpy as np
# product except self without division
def product_except_self(a):
    n = len(a); out = [1] * n; p = 1
    for i in range(n): out[i] = p; p *= a[i]
    s = 1
    for i in range(n - 1, -1, -1): out[i] *= s; s *= a[i]
    return out
def brute_pes(a): return [math.prod(a[:i] + a[i+1:]) for i in range(len(a))]
rng = random.Random(0); print("PES", all(product_except_self(a) == brute_pes(a) for a in ([rng.randint(-3, 3) for _ in range(rng.randint(1, 7))] for _ in range(2000))), product_except_self([1, 2, 0, 4]), product_except_self([0, 0, 3]))
# minimum window substring
def min_window(s, t):
    need = collections.Counter(t); missing = len(t); best = (0, 10**9); l = 0
    for r, ch in enumerate(s):
        if need[ch] > 0: missing -= 1
        need[ch] -= 1
        if missing == 0:
            while need[s[l]] < 0: need[s[l]] += 1; l += 1
            if r - l < best[1] - best[0]: best = (l, r)
            need[s[l]] += 1; missing += 1; l += 1
    return "" if best[1] == 10**9 else s[best[0]:best[1] + 1]
def brute_mw(s, t):
    ct = collections.Counter(t); best = ""
    for i in range(len(s)):
        for j in range(i + 1, len(s) + 1):
            if not ct - collections.Counter(s[i:j]) and (not best or j - i < len(best)): best = s[i:j]
    return best
print("MW", min_window("ADOBECODEBANC", "ABC"), all(len(min_window(s, t)) == len(brute_mw(s, t)) for s, t in ((''.join(rng.choice("abc") for _ in range(rng.randint(0, 10))), ''.join(rng.choice("abc") for _ in range(rng.randint(1, 4)))) for _ in range(1500))))
# serialize / deserialize
class Node:
    def __init__(s, v, l=None, r=None): s.v, s.l, s.r = v, l, r
def ser(root):
    out = []; st = [root]
    while st:
        n = st.pop()
        if n is None: out.append("#"); continue
        out.append(str(n.v)); st.append(n.r); st.append(n.l)
    return ",".join(out)
def deser(s):
    it = iter(s.split(","))
    def build():
        x = next(it)
        if x == "#": return None
        n = Node(int(x)); n.l = build(); n.r = build(); return n
    return build()
def tup(n): return None if n is None else (n.v, tup(n.l), tup(n.r))
def rand_tree(d):
    if d == 0 or rng.random() < 0.25: return None
    return Node(rng.randint(-5, 99), rand_tree(d - 1), rand_tree(d - 1))
ts = [rand_tree(6) for _ in range(500)]; print("SER roundtrip", all(tup(deser(ser(t))) == tup(t) for t in ts), ser(Node(1, Node(2), Node(3, Node(4), None))))
# deep tree recursion limit
d = None
for i in range(5000): d = Node(i, d, None)
try: ser(d); print("iterative ser ok on depth 5000")
except RecursionError: print("ser recursion error")
try: deser(ser(d)); print("recursive deser depth 5000 ok")
except RecursionError: print("recursive deser RecursionError at depth 5000 (limit", sys.getrecursionlimit(), ")")
# BST -> circular doubly linked list (in-order)
def tree_to_dll(root):
    if root is None: return None
    first = last = None; st = []; n = root
    while st or n:
        while n: st.append(n); n = n.l
        n = st.pop()
        if last is None: first = n
        else: last.r = n; n.l = last
        last = n; n = n.r
    last.r = first; first.l = last; return first
def bst(vals):
    root = None
    def ins(r, v):
        if r is None: return Node(v)
        if v < r.v: r.l = ins(r.l, v)
        else: r.r = ins(r.r, v)
        return r
    for v in vals: root = ins(root, v)
    return root
vals = rng.sample(range(100), 15); h = tree_to_dll(bst(vals)); seq = []; n = h
for _ in range(15): seq.append(n.v); n = n.r
back = []; n = h.l
for _ in range(15): back.append(n.v); n = n.l
print("DLL", seq == sorted(vals), back == sorted(vals)[::-1], n is h.l)
# alien dictionary (Kahn)
def alien(words):
    adj = {c: set() for w in words for c in w}; indeg = {c: 0 for c in adj}
    for a, b in zip(words, words[1:]):
        for x, y in zip(a, b):
            if x != y:
                if y not in adj[x]: adj[x].add(y); indeg[y] += 1
                break
        else:
            if len(a) > len(b): return ""   # prefix violation
    q = collections.deque(c for c in indeg if indeg[c] == 0); out = []
    while q:
        c = q.popleft(); out.append(c)
        for d in adj[c]:
            indeg[d] -= 1
            if indeg[d] == 0: q.append(d)
    return "".join(out) if len(out) == len(adj) else ""
print("ALIEN", alien(["wrt", "wrf", "er", "ett", "rftt"]), repr(alien(["abc", "ab"])), repr(alien(["z", "x", "z"])))
# heap trio
def k_closest(pts, k): return heapq.nsmallest(k, pts, key=lambda p: p[0]**2 + p[1]**2)
def meeting_rooms(iv):
    h = []; best = 0
    for s, e in sorted(iv):
        while h and h[0] <= s: heapq.heappop(h)
        heapq.heappush(h, e); best = max(best, len(h))
    return best
def rooms_sweep(iv):
    ev = sorted([(s, 1) for s, e in iv] + [(e, -1) for s, e in iv]); c = m = 0   # -1 before +1 at ties
    for t, d in ev: c += d; m = max(m, c)
    return m
def brute_rooms(iv): return max((sum(1 for s, e in iv if s <= t < e) for t, _ in iv), default=0)
tests = [[(rng.randint(0, 20), 0) for _ in range(rng.randint(0, 8))] for _ in range(1000)]
tests = [[(s, s + rng.randint(1, 6)) for s, _ in t] for t in tests]
print("ROOMS", all(meeting_rooms(t) == rooms_sweep(t) == brute_rooms(t) for t in tests), meeting_rooms([(0, 30), (5, 10), (15, 20)]), meeting_rooms([(1, 5), (5, 8)]))
pts = [(rng.randint(-50, 50), rng.randint(-50, 50)) for _ in range(1000)]
print("KCLOSEST", sorted(k_closest(pts, 5), key=lambda p: (p[0]**2 + p[1]**2, p)) == sorted(pts, key=lambda p: (p[0]**2 + p[1]**2, p))[:5] or "ties")
def top_k_freq(a, k): return [x for x, _ in collections.Counter(a).most_common(k)]
def top_k_bucket(a, k):
    c = collections.Counter(a); b = [[] for _ in range(len(a) + 1)]
    for x, n in c.items(): b[n].append(x)
    return [x for lst in reversed(b) for x in lst][:k]
a = [rng.randint(0, 30) for _ in range(500)]; print("TOPK freq counts equal", sorted(collections.Counter(a)[x] for x in top_k_freq(a, 5)) == sorted(collections.Counter(a)[x] for x in top_k_bucket(a, 5)))
t0 = time.time(); a = np.random.default_rng(0).integers(0, 10**6, 10**6).tolist(); c = collections.Counter(a); heapq.nlargest(10, c.items(), key=lambda kv: kv[1]); t1 = time.time() - t0
t0 = time.time(); sorted(c.items(), key=lambda kv: -kv[1])[:10]; t2 = time.time() - t0
print("nlargest(10) of", len(c), "distinct: counter+heap", round(t1, 2), "s; sort part only", round(t2, 2), "s")
# regex match . and *
def is_match(s, p):
    m, n = len(s), len(p); dp = [[False] * (n + 1) for _ in range(m + 1)]; dp[0][0] = True
    for j in range(2, n + 1):
        if p[j - 1] == "*": dp[0][j] = dp[0][j - 2]
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if p[j - 1] == "*":
                dp[i][j] = dp[i][j - 2] or (p[j - 2] in (s[i - 1], ".") and dp[i - 1][j])
            else: dp[i][j] = p[j - 1] in (s[i - 1], ".") and dp[i - 1][j - 1]
    return dp[m][n]
def rand_pat():
    out = ""
    for _ in range(rng.randint(0, 5)):
        ch = rng.choice("ab."); out += ch + (rng.choice(["", "*"]))
    return out
ok = all(is_match(s, p) == bool(re.fullmatch(p, s)) for s, p in ((''.join(rng.choice("ab") for _ in range(rng.randint(0, 7))), rand_pat()) for _ in range(4000)))
print("REGEX vs re.fullmatch:", ok, is_match("aa", "a"), is_match("ab", ".*"), is_match("mississippi", "mis*is*p*."))
t0 = time.time(); re.fullmatch("(a*)*b", "a" * 26); print("backtracking re on (a*)*b, n=26:", round(time.time() - t0, 2), "s; DP on a*a*a*..:", end=" "); t0 = time.time(); is_match("a" * 2000, "a*" * 20 + "b"); print(round(time.time() - t0, 2), "s")
# divide without * / %
def divide(a, b):
    if b == 0: raise ZeroDivisionError
    INT_MIN, INT_MAX = -2**31, 2**31 - 1
    if a == INT_MIN and b == -1: return INT_MAX
    neg = (a < 0) != (b < 0); a, b = abs(a), abs(b); q = 0
    for sh in range(31, -1, -1):
        if (a >> sh) >= b: a -= b << sh; q += 1 << sh
    return -q if neg else q
cases = [(rng.randint(-2**31, 2**31 - 1), rng.choice([x for x in (rng.randint(-2**31, 2**31 - 1), rng.randint(-100, 100)) if x])) for _ in range(20000)]
trunc = lambda a, b: int(a / b) if abs(a) < 2**52 else None
print("DIVIDE", all(divide(a, b) == (lambda q: max(min(q, 2**31 - 1), -2**31))(abs(a) // abs(b) * (-1 if (a < 0) != (b < 0) else 1)) for a, b in cases), divide(7, -3), divide(-2**31, -1), -7 // 2, divide(-7, 2))
# connected components union-find vs BFS
class DSU:
    def __init__(s, n): s.p = list(range(n)); s.r = [0] * n; s.c = n
    def find(s, x):
        while s.p[x] != x: s.p[x] = s.p[s.p[x]]; x = s.p[x]
        return x
    def union(s, a, b):
        a, b = s.find(a), s.find(b)
        if a == b: return False
        if s.r[a] < s.r[b]: a, b = b, a
        s.p[b] = a; s.r[a] += s.r[a] == s.r[b]; s.c -= 1; return True
def cc_bfs(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges: adj[a].append(b); adj[b].append(a)
    seen = [False] * n; c = 0
    for s in range(n):
        if not seen[s]:
            c += 1; seen[s] = True; q = [s]
            while q:
                u = q.pop()
                for v in adj[u]:
                    if not seen[v]: seen[v] = True; q.append(v)
    return c
ok = True
for _ in range(500):
    n = rng.randint(1, 30); E = [(rng.randrange(n), rng.randrange(n)) for _ in range(rng.randint(0, 30))]; d = DSU(n); [d.union(a, b) for a, b in E]; ok &= d.c == cc_bfs(n, E)
print("CC union-find==BFS", ok)
# balanced parentheses
def balanced(s):
    pair = {")": "(", "]": "[", "}": "{"}; st = []
    for ch in s:
        if ch in "([{": st.append(ch)
        elif ch in pair:
            if not st or st.pop() != pair[ch]: return False
    return not st
def reduce_bal(s):
    prev = None
    while prev != s: prev = s; s = s.replace("()", "").replace("[]", "").replace("{}", "")
    return s == ""
tests = [''.join(rng.choice("()[]{}") for _ in range(rng.randint(0, 10))) for _ in range(5000)]
print("PAREN", all(balanced(t) == reduce_bal(t) for t in tests), sum(balanced(t) for t in tests), "balanced of 5000", balanced("([)]"), balanced("{[]}"))
# lazy flatten iterator without generators
class Flatten:
    def __init__(s, x): s.st = [iter(x)]
    def __iter__(s): return s
    def __next__(s):
        while s.st:
            try: v = next(s.st[-1])
            except StopIteration: s.st.pop(); continue
            if isinstance(v, (list, tuple)): s.st.append(iter(v))
            else: return v
        raise StopIteration
x = [1, [2, [3, [], [4]], 5], [[6]], (7, [8])]; print("FLATTEN", list(Flatten(x)))
deep = []; 
for _ in range(100000): deep = [deep, 1]
t0 = time.time(); r = sum(1 for _ in Flatten(deep)); print("flatten depth 1e5 ok", r, round(time.time() - t0, 2), "s (recursive version would hit RecursionError)")
# Fibonacci: iter, fast doubling
def fib_iter(n):
    a, b = 0, 1
    for _ in range(n): a, b = b, a + b
    return a
def fib_fd(n):
    if n == 0: return (0, 1)
    a, b = fib_fd(n >> 1); c = a * (2 * b - a); d = a * a + b * b
    return (d, c + d) if n & 1 else (c, d)
print("FIB", [fib_iter(i) for i in range(10)], fib_iter(1000) == fib_fd(1000)[0])
def fib_rec(n): return n if n < 2 else fib_rec(n - 1) + fib_rec(n - 2)
t0 = time.time(); fib_rec(27); t1 = time.time() - t0; t0 = time.time(); fib_iter(10**5); t2 = time.time() - t0; t0 = time.time(); fib_fd(10**5)[0]; t3 = time.time() - t0
print("fib(27) naive recursion", round(t1, 2), "s; n=1e5 loop", round(t2, 3), "s; doubling", round(t3, 4), "s; calls fib_rec(27) =", 2 * fib_iter(28) - 1)
# CIDR allow/deny: longest-prefix wins; trie
import ipaddress
class Trie:
    def __init__(s): s.ch = [None, None]; s.v = None
def add(root, cidr, verdict):
    net = ipaddress.ip_network(cidr); bits = int(net.network_address); n = root
    for i in range(net.prefixlen):
        b = (bits >> (31 - i)) & 1
        if n.ch[b] is None: n.ch[b] = Trie()
        n = n.ch[b]
    n.v = verdict
def check(root, ip, default=False):
    x = int(ipaddress.ip_address(ip)); n = root; best = default
    for i in range(32):
        if n.v is not None: best = n.v
        n = n.ch[(x >> (31 - i)) & 1]
        if n is None: return best
    return n.v if n.v is not None else best
root = Trie(); add(root, "10.0.0.0/8", True); add(root, "10.1.0.0/16", False); add(root, "10.1.2.0/24", True); add(root, "0.0.0.0/0", False)
print("CIDR", [check(root, ip) for ip in ("10.2.3.4", "10.1.9.9", "10.1.2.200", "8.8.8.8")])
rules = [(ipaddress.ip_network(c), v) for c, v in (("10.0.0.0/8", True), ("10.1.0.0/16", False), ("10.1.2.0/24", True))]
def lin(ip, default=False):
    a = ipaddress.ip_address(ip); m = [(n.prefixlen, v) for n, v in rules if a in n]; return max(m)[1] if m else default
ips = [str(ipaddress.ip_address(rng.randint(0, 2**32 - 1))) for _ in range(3000)] + [f"10.{rng.randint(0,3)}.{rng.randint(0,3)}.{rng.randint(0,255)}" for _ in range(3000)]
print("CIDR trie==linear scan on 6000 ips", all(check(root, ip) == lin(ip) for ip in ips))
# Merkle tree of repo
def h(b): return hashlib.sha256(b).hexdigest()
class MNode:
    def __init__(s, tree):
        if isinstance(tree, bytes): s.kids = None; s.hash = h(b"B" + tree)
        else:
            s.kids = {k: MNode(v) for k, v in sorted(tree.items())}
            s.hash = h(b"T" + b"".join(k.encode() + b"\0" + c.hash.encode() for k, c in s.kids.items()))
cmp_count = [0]
def diff(a, b, path=""):
    cmp_count[0] += 1
    if a.hash == b.hash: return []
    if a.kids is None or b.kids is None: return [path]
    out = []
    for k in sorted(set(a.kids) | set(b.kids)):
        if k not in a.kids or k not in b.kids: out.append(path + "/" + k)
        else: out += diff(a.kids[k], b.kids[k], path + "/" + k)
    return out
import copy
repo = {"src": {f"f{i}.py": f"code{i}".encode() for i in range(1000)}, "docs": {"a.md": b"x"}}
r2 = copy.deepcopy(repo); r2["src"]["f77.py"] = b"changed"; r2["docs"]["new.md"] = b"n"
A, B = MNode(repo), MNode(r2)
print("MERKLE diff:", diff(A, B), "nodes compared", cmp_count[0], "(files: 1001)")
print("MERKLE ambiguity test: dir {'ab':b'c'} vs {'a':{'b':..}} distinct:", MNode({"ab": b"c"}).hash != MNode({"a": {"b": b"c"}}).hash)
# top view of binary tree
def top_view(root):
    seen = {}; q = collections.deque([(root, 0)])
    while q:
        n, x = q.popleft()
        if n is None: continue
        seen.setdefault(x, n.v); q.append((n.l, x - 1)); q.append((n.r, x + 1))
    return [seen[x] for x in sorted(seen)]
t = Node(1, Node(2, None, Node(4, None, Node(5, None, Node(6)))), Node(3)); print("TOPVIEW", top_view(t))
# duplicate files
def find_dups(root):
    by_size = collections.defaultdict(list)
    for dp, _, fs in os.walk(root):
        for f in fs: p = os.path.join(dp, f); by_size[os.path.getsize(p)].append(p)
    def hd(p, n=None):
        m = hashlib.sha256()
        with open(p, "rb") as fh:
            if n: m.update(fh.read(n))
            else:
                for blk in iter(lambda: fh.read(1 << 16), b""): m.update(blk)
        return m.digest()
    groups = []; stats = [0, 0, 0]
    for sz, ps in by_size.items():
        if len(ps) < 2: continue
        stats[0] += len(ps); by_head = collections.defaultdict(list)
        for p in ps: by_head[hd(p, 4096)].append(p)
        for hp in by_head.values():
            if len(hp) < 2: continue
            stats[1] += len(hp); by_full = collections.defaultdict(list)
            for p in hp: by_full[hd(p)].append(p)
            groups += [g for g in by_full.values() if len(g) > 1]
    return groups, stats
d = tempfile.mkdtemp()
for i in range(300):
    open(os.path.join(d, f"u{i}"), "wb").write(os.urandom(1000 + i))
for i in range(5): open(os.path.join(d, f"d{i}"), "wb").write(b"same" * 500)
open(os.path.join(d, "near1"), "wb").write(b"a" * 5000); open(os.path.join(d, "near2"), "wb").write(b"a" * 4999 + b"b")
g, st = find_dups(d); print("DUPS groups", [sorted(os.path.basename(p) for p in x) for x in g], "files same size", st[0], "same head", st[1], "of", 307)
# text buffer: gap buffer
class GapBuffer:
    def __init__(s, cap=8): s.b = [""] * cap; s.gs = 0; s.ge = cap
    def _grow(s):
        n = len(s.b); nb = s.b[:s.gs] + [""] * n + s.b[s.ge:]; s.ge += n; s.b = nb
    def move(s, i):
        while s.gs > i: s.gs -= 1; s.ge -= 1; s.b[s.ge] = s.b[s.gs]
        while s.gs < i: s.b[s.gs] = s.b[s.ge]; s.gs += 1; s.ge += 1
    def insert(s, i, ch):
        s.move(i)
        if s.gs == s.ge: s._grow()
        s.b[s.gs] = ch; s.gs += 1
    def delete(s, i): s.move(i + 1); s.gs -= 1
    def text(s): return "".join(s.b[:s.gs] + s.b[s.ge:])
gb = GapBuffer(); ref = []
ok = True
for _ in range(5000):
    if ref and rng.random() < 0.3: i = rng.randrange(len(ref)); gb.delete(i); ref.pop(i)
    else: i = rng.randint(0, len(ref)); c = rng.choice("abc\n"); gb.insert(i, c); ref.insert(i, c)
print("GAPBUF == list model", gb.text() == "".join(ref))
import bisect
t0 = time.time(); gb = GapBuffer(); n = 100000
for i in range(n): gb.insert(i, "x")
for i in range(n): gb.insert(n // 2 + i % 3, "y")   # local edits at cursor
t1 = time.time() - t0
t0 = time.time(); s = ""; 
for i in range(n): s = s[:i] + "x" + s[i:]
for i in range(n): s = s[:n//2 + i % 3] + "y" + s[n//2 + i % 3:]
print("typing 100000+100000 chars: gap buffer", round(t1, 3), "s, immutable string slicing", round(time.time() - t0, 3), "s")
