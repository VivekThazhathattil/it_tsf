"""LEC-p2: numerical checks for the coding questions (Sardinas-Patterson, Kraft optimisation, Huffman output bits, Elias gamma) and one figure."""
import numpy as np, sys, os, heapq, itertools, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
def sp(C):
    C = set(C)
    def dang(A, B): return {b[len(a):] for a in A for b in B if b != a and b.startswith(a)}
    S = dang(C, C); seen = set(); hist = [sorted(S)]
    while True:
        if S & C: return False, hist
        if not S or frozenset(S) in seen: return True, hist
        seen.add(frozenset(S)); S = dang(C, S) | dang(S, C); hist.append(sorted(S))
for name, C in [('non-singular, not UD', ['0', '010', '01', '10']), ('UD', ['10', '00', '11', '110']), ('prefix', ['0', '10', '110', '111'])]:
    print(name, 'UD:', sp(C)[0], 'dangling suffix sets', sp(C)[1], 'Kraft sum', sum(2.0 ** -len(c) for c in C))
print('same lengths (2,2,2,3) prefix code {00,01,10,110}: prefix-free =', not any(a != b and b.startswith(a) for a in ['00', '01', '10', '110'] for b in ['00', '01', '10', '110']))
def huff(p):
    h = [(pi, i, [i]) for i, pi in enumerate(p)]; heapq.heapify(h); code = {i: '' for i in range(len(p))}; c = len(p)
    while len(h) > 1:
        a = heapq.heappop(h); b = heapq.heappop(h)
        for i in a[2]: code[i] = '0' + code[i]
        for i in b[2]: code[i] = '1' + code[i]
        heapq.heappush(h, (a[0] + b[0], c, a[2] + b[2])); c += 1
    return code
p = [.4, .3, .2, .1]; best = None
for ls in itertools.product(range(1, 7), repeat=4):
    if sum(2.0 ** -l for l in ls) <= 1 + 1e-12:
        L = sum(pi * l for pi, l in zip(p, ls))
        if best is None or L < best[0] - 1e-12: best = (L, ls)
H = -sum(q * np.log2(q) for q in p)
print('integer optimum E L = %.4f with lengths %s; relaxed optimum l=-log2 p = %s, E L = H = %.4f; Huffman %s' % (best[0], best[1], np.round(-np.log2(p), 3), H, huff(p)))
print('Elias gamma Kraft sum over i<2^20: %.7f' % sum(2.0 ** -(2 * int(math.floor(math.log2(i))) + 1) for i in range(1, 2 ** 20)))
rng = np.random.default_rng(3); rows = []
def hcond(b, m):
    idx = np.zeros(len(b) - m, int)
    for j in range(m): idx = idx * 2 + b[j:len(b) - m + j]
    nxt = b[m:]; Hc = 0
    for c in range(2 ** m):
        sel = nxt[idx == c]
        if len(sel):
            q = sel.mean()
            if 0 < q < 1: Hc += len(sel) / len(nxt) * (-q * np.log2(q) - (1 - q) * np.log2(1 - q))
    return Hc
for p in ([.5, .25, .125, .125], [.4, .3, .2, .1], [.9, .05, .03, .02]):
    code = huff(p); n = 400000; s = rng.choice(len(p), size=n, p=p); bits = ''.join(code[i] for i in s); b = np.frombuffer(bits.encode(), dtype=np.uint8) - 48
    Hs = -sum(q * np.log2(q) for q in p); L = sum(q * len(code[i]) for i, q in enumerate(p))
    rows.append((p, code, Hs, L, b.mean(), hcond(b, 1), hcond(b, 6), Hs / L))
    print('p=%s code=%s H=%.4f EL=%.4f frac1=%.4f H(b|1 prev)=%.4f H(b|6 prev)=%.4f eff=H/EL=%.4f' % ((p, code) + rows[-1][2:]))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0)); lab = ['dyadic', 'mildly\nnon-dyadic', 'skewed']; xs = np.arange(3)
ax[0].bar(xs - 0.2, [r[4] for r in rows], 0.4, color='k', label='fraction of ones'); ax[0].axhline(0.5, color='r', ls='--', lw=1)
ax[0].bar(xs + 0.2, [r[7] for r in rows], 0.4, color='b', label=r'efficiency $H/\mathbb{E}L$'); ax[0].set_xticks(xs); ax[0].set_xticklabels(lab); ax[0].set_ylim(0, 1.25); ax[0].legend(loc='upper left', fontsize=8)
ax[1].bar(xs - 0.2, [r[6] for r in rows], 0.4, color='k', label='entropy of next output bit given 6 previous'); ax[1].axhline(1, color='r', ls='--', lw=1); ax[1].set_xticks(xs); ax[1].set_xticklabels(lab); ax[1].set_ylim(0, 1.35); ax[1].set_ylabel('bits per output bit'); ax[1].legend(loc='upper left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch01_lec_bits', params=dict(n=400000, seed=3))
