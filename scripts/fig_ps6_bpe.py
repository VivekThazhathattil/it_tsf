"""BPE merge demo (Sennrich-style) for batch ps6 G14; prints merges and final segmentation."""
import collections
vocab = {'low': 5, 'lower': 2, 'newest': 6, 'widest': 3}
w = {tuple(k) + ('_',): v for k, v in vocab.items()}
for step in range(1, 9):
    pc = collections.Counter()
    for s, f in w.items():
        for a, b in zip(s, s[1:]): pc[(a, b)] += f
    best = max(pc.items(), key=lambda kv: (kv[1], kv[0]))[0]; print(step, best, pc[best])
    nw = {}
    for s, f in w.items():
        o, i = [], 0
        while i < len(s):
            if i < len(s) - 1 and (s[i], s[i + 1]) == best: o.append(s[i] + s[i + 1]); i += 2
            else: o.append(s[i]); i += 1
        nw[tuple(o)] = f
    w = nw
    print('   ', {' '.join(k): v for k, v in w.items()})
