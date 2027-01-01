# aqg verify 6: near-duplicate pages (shingles, MinHash LSH, SimHash), entity dedup, golden master
import numpy as np, re, random, hashlib, collections, itertools, math, time
rng = random.Random(5)
vocab = [f"w{i}" for i in range(5000)]
def page(n=400): return [rng.choice(vocab) for _ in range(n)]
boiler_a = [f"nav{i}" for i in range(60)]; boiler_b = [f"foot{i}" for i in range(60)]
base = page(); pages = {}
for i in range(6):                      # near-dups of the same article with different boilerplate and 2% edits
    body = [w if rng.random() > 0.02 else rng.choice(vocab) for w in base]
    pages[f"dup{i}"] = boiler_a + body + [f"ad{i}x{j}" for j in range(30)] + boiler_b
for i in range(200): pages[f"other{i}"] = boiler_a + page() + boiler_b      # unrelated pages sharing the same boilerplate
def shingles(ws, k=5): return {" ".join(ws[i:i + k]) for i in range(len(ws) - k + 1)}
S = {n: shingles(w) for n, w in pages.items()}
J = lambda a, b: len(a & b) / len(a | b)
print("true Jaccard dup0-dup1 %.3f; other0-other1 (shared boilerplate only) %.3f" % (J(S["dup0"], S["dup1"]), J(S["other0"], S["other1"])))
# body only: strip lines frequent across corpus
df = collections.Counter(w for ws in pages.values() for w in set(ws)); stop = {w for w, c in df.items() if c > 0.5 * len(pages)}
Sb = {n: shingles([w for w in ws if w not in stop]) for n, ws in pages.items()}
print("after dropping words in over half of the pages: dup0-dup1 %.3f" % J(Sb["dup0"], Sb["dup1"]), "stop words", len(stop))
# MinHash + LSH banding
H = 128; P = 2**61 - 1; A = [rng.randrange(1, P) for _ in range(H)]; B = [rng.randrange(P) for _ in range(H)]
def sig(sh):
    xs = [int(hashlib.md5(s.encode()).hexdigest()[:15], 16) for s in sh]
    return [min((a * x + b) % P for x in xs) for a, b in zip(A, B)]
t0 = time.time(); sigs = {n: sig(s) for n, s in Sb.items()}; print("minhash of", len(sigs), "pages %.1f s" % (time.time() - t0))
est = lambda a, b: np.mean([x == y for x, y in zip(a, b)]); print("MinHash estimate dup0-dup1 %.3f (true %.3f), std ~ %.3f" % (est(sigs["dup0"], sigs["dup1"]), J(Sb["dup0"], Sb["dup1"]), math.sqrt(0.7 * 0.3 / H)))
def lsh(sigs, b, r):
    buckets = collections.defaultdict(set)
    for n, sg in sigs.items():
        for band in range(b): buckets[(band, tuple(sg[band * r:(band + 1) * r]))].add(n)
    pairs = set()
    for v in buckets.values():
        pairs |= set(itertools.combinations(sorted(v), 2))
    return pairs
for b, r in ((32, 4), (16, 8), (8, 16)):
    pr = lsh(sigs, b, r); good = {p for p in pr if J(Sb[p[0]], Sb[p[1]]) >= 0.5}
    print("LSH b=%d r=%d: candidate pairs %d, true dup pairs found %d of 15, S-curve threshold ~ %.2f" % (b, r, len(pr), len(good & set(itertools.combinations(sorted(f"dup{i}" for i in range(6)), 2))), (1 / b) ** (1 / r)))
print("all pairs would be", len(pages) * (len(pages) - 1) // 2)
# SimHash
def simhash(ws, bits=64):
    v = np.zeros(bits)
    for s in {w: 1 for w in ws}:
        h = int(hashlib.md5(s.encode()).hexdigest(), 16) & ((1 << bits) - 1); v += np.array([1 if (h >> i) & 1 else -1 for i in range(bits)])
    return sum(1 << i for i in range(bits) if v[i] > 0)
Sh = {n: simhash(sorted(s)) for n, s in Sb.items()}; ham = lambda a, b: bin(a ^ b).count("1")
print("SimHash hamming dup0-dup1:", ham(Sh["dup0"], Sh["dup1"]), "dup0-other0:", ham(Sh["dup0"], Sh["other0"]), "mean random pair:", np.mean([ham(Sh[f"other{i}"], Sh[f"other{i+1}"]) for i in range(50)]))
# ---- entity dedup: normalise, block, similarity, union-find
import difflib
raw = [("crm", "Acme Corp.", "12 High St, London", "info@acme.com"), ("erp", "ACME Corporation", "12 High Street London", "info@acme.com"), ("web", "Acme Corp", "", "sales@acme.com"),
       ("crm", "Beta Ltd", "5 Low Rd, Leeds", "hi@beta.io"), ("erp", "Beta Limited", "5 Low Road Leeds", ""), ("web", "Betta Ltd", "5 Low Rd, Leeds", "hi@beta.io"), ("crm", "Acme Bakery", "9 Oak Ln, Bath", "bake@acmebakery.uk")]
def norm(s):
    s = re.sub(r"[^a-z0-9 ]", " ", s.lower()); m = {"corporation": "corp", "limited": "ltd", "street": "st", "road": "rd", "lane": "ln"}
    return " ".join(m.get(w, w) for w in s.split())
class DSU:
    def __init__(s, n): s.p = list(range(n))
    def f(s, x):
        while s.p[x] != x: s.p[x] = s.p[s.p[x]]; x = s.p[x]
        return x
    def u(s, a, b): s.p[s.f(a)] = s.f(b)
def sim(a, b):
    n = difflib.SequenceMatcher(None, norm(a[1]), norm(b[1])).ratio(); ad = difflib.SequenceMatcher(None, norm(a[2]), norm(b[2])).ratio() if a[2] and b[2] else None
    em = 1.0 if a[3] and a[3] == b[3] else 0.0
    return n, ad, em
d = DSU(len(raw)); blocks = collections.defaultdict(list)
for i, r in enumerate(raw): blocks[norm(r[1]).split()[0][:3]].append(i)      # blocking key: first 3 letters of first name word
for ids in blocks.values():
    for i, j in itertools.combinations(ids, 2):
        n, ad, em = sim(raw[i], raw[j]); score = 0.5 * n + (0.3 * ad if ad is not None else 0.15) + 0.2 * em
        print("  pair", i, j, "name %.2f addr %s email %.0f -> %.2f" % (n, None if ad is None else round(ad, 2), em, score)) if score > 0.5 else None
        if score >= 0.64: d.u(i, j)
groups = collections.defaultdict(list)
for i in range(len(raw)): groups[d.f(i)].append(i)
print("ENTITIES:", sorted(groups.values()), "(0,1,2 = Acme; 3,4,5 = Beta; 6 = Acme Bakery stays apart)")
# transitive chaining risk: A~B, B~C, but A!~C
# ---- golden master / characterization test
def legacy(rows):                        # messy: quadratic scan inside loop
    out = []
    for r in rows:
        tot = 0
        for q in rows:
            if q[0] == r[0]: tot += q[1]
        if (r[0], tot) not in out: out.append((r[0], tot))
    return out
def refactored(rows):
    d = collections.OrderedDict()
    for k, v in rows: d[k] = d.get(k, 0) + v
    return list(d.items())
rows = [(rng.randrange(50), rng.randrange(100)) for _ in range(3000)]
print("golden master equal:", legacy(rows) == refactored(rows), end="; ")
t0 = time.time(); legacy(rows); t1 = time.time() - t0; t0 = time.time(); refactored(rows); print("legacy %.2f s vs refactored %.4f s for n=3000" % (t1, time.time() - t0))
print("   reorder trap: unordered output would differ under set/dict iteration:", sorted(legacy(rows)) == sorted(refactored(rows)))
