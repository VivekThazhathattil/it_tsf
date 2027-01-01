"""Figures for chapter 37 (computing, software, networking): schematics and a computed Turing-machine trace and I/O cost model."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
import figstyle as fs
def box(ax, x, y, w, h, txt, fc='white', fs_=9):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.02', fc=fc, ec='k', lw=0.9))
    ax.text(x + w/2, y + h/2, txt, ha='center', va='center', fontsize=fs_)
def arr(ax, p, q, txt=None, c='k', ls='-', off=(0, 0.12)):
    ax.annotate('', xy=q, xytext=p, arrowprops=dict(arrowstyle='->', color=c, lw=1.1, ls=ls))
    if txt: ax.text((p[0]+q[0])/2 + off[0], (p[1]+q[1])/2 + off[1], txt, ha='center', fontsize=8, color=c)
# 1 NAT
fig, ax = plt.subplots(figsize=(6.6, 3.3)); ax.axis('off'); ax.set_xlim(0, 10); ax.set_ylim(0, 5)
box(ax, 0.1, 3.3, 1.8, 0.9, 'node01\n10.0.0.11'); box(ax, 0.1, 1.9, 1.8, 0.9, 'node02\n10.0.0.12'); box(ax, 0.1, 0.5, 1.8, 0.9, 'node03\n10.0.0.13')
box(ax, 3.4, 1.5, 3.0, 2.2, 'head node (NAT)\ninner 10.0.0.1\nouter 203.0.113.5', fc='0.9', fs_=8)
box(ax, 8.0, 1.9, 1.8, 0.9, 'web server\n198.51.100.7')
for y in (3.75, 2.35, 0.95): arr(ax, (1.9, y), (3.4, 2.6 if y > 2 else 2.0))
arr(ax, (6.4, 2.6), (8.0, 2.4)); ax.text(6.3, 3.3, 'src 203.0.113.5:40001', fontsize=8)
ax.text(1.0, 4.5, 'packet leaves node01 with src 10.0.0.11:51000', ha='left', fontsize=8)
ax.text(5.0, 0.9, 'table: 40001 $\\leftrightarrow$ 10.0.0.11:51000\n40002 $\\leftrightarrow$ 10.0.0.12:51000', ha='center', fontsize=8)
fs.save(fig, 'ch37_nat', params={'schematic': True})
# 2 iptables chains
fig, ax = plt.subplots(figsize=(6.6, 3.3)); ax.axis('off'); ax.set_xlim(0, 10); ax.set_ylim(0, 5)
box(ax, 0.2, 2.1, 1.3, 0.8, 'packet\narrives'); box(ax, 2.2, 2.1, 1.6, 0.8, 'routing\ndecision', fc='0.9')
box(ax, 5.2, 3.5, 1.5, 0.8, 'INPUT'); box(ax, 5.2, 0.7, 1.5, 0.8, 'FORWARD'); box(ax, 5.2, 2.1, 1.5, 0.8, 'local\nprocess', fc='0.9')
box(ax, 7.7, 3.5, 1.5, 0.8, 'OUTPUT'); box(ax, 7.7, 0.7, 1.5, 0.8, 'leaves via\nother NIC')
arr(ax, (1.5, 2.5), (2.2, 2.5)); arr(ax, (3.8, 2.7), (5.2, 3.8), 'for this host', off=(-0.5, 0.25)); arr(ax, (3.8, 2.3), (5.2, 1.1), 'for another host', off=(-0.7, -0.45))
arr(ax, (5.95, 3.5), (5.95, 2.9)); arr(ax, (6.7, 2.5), (7.7, 3.6), 'reply', off=(0.3, 0)); arr(ax, (6.7, 1.1), (7.7, 1.1))
arr(ax, (8.45, 3.5), (8.45, 1.5), 'to the network', off=(0.7, 0))
fs.save(fig, 'ch37_chains', params={'schematic': True})
# 3 FlexLM
fig, ax = plt.subplots(figsize=(6.6, 3.4)); ax.axis('off'); ax.set_xlim(0, 10); ax.set_ylim(0, 5)
box(ax, 0.1, 1.9, 1.9, 1.1, 'application\n(vendor library\nlinked in)', fs_=8); box(ax, 4.0, 3.6, 2.0, 0.9, 'lmgrd\n(port 27000)', fc='0.9'); box(ax, 4.0, 1.9, 2.0, 1.1, 'vendor daemon\n(counts seats)', fc='0.9')
box(ax, 7.9, 3.6, 2.0, 0.9, 'license file\n(signed)'); box(ax, 7.9, 1.9, 2.0, 1.1, 'options file\nlog file'); box(ax, 4.0, 0.2, 2.0, 0.9, 'in use: 3 of 5')
arr(ax, (1.6, 3.0), (4.0, 4.0)); ax.text(1.0, 3.9, '1 where is the\nvendor daemon?', fontsize=8); arr(ax, (4.0, 3.7), (1.9, 3.0), c='r'); ax.text(2.4, 3.55, '2 host:port', color='r', fontsize=8)
arr(ax, (2.0, 2.65), (4.0, 2.65)); ax.text(2.0, 2.78, '3 checkout', fontsize=8); arr(ax, (4.0, 2.15), (2.0, 2.15), c='r'); ax.text(2.0, 1.75, '4 grant / deny', color='r', fontsize=8)
arr(ax, (7.9, 4.0), (6.0, 4.0)); arr(ax, (7.9, 2.4), (6.0, 2.4)); arr(ax, (5.0, 1.9), (5.0, 1.1))
fs.save(fig, 'ch37_flexlm', params={'schematic': True})
# 4 registers
fig, ax = plt.subplots(figsize=(6.6, 2.6)); ax.axis('off'); ax.set_xlim(0, 64); ax.set_ylim(0, 4.5)
ax.add_patch(Rectangle((0, 3.2), 64, 0.8, fc='0.85', ec='k')); ax.text(32, 3.6, 'rax (64 bits)', ha='center', va='center')
ax.add_patch(Rectangle((32, 2.2), 32, 0.8, fc='0.7', ec='k')); ax.text(48, 2.6, 'eax (low 32)', ha='center', va='center')
ax.add_patch(Rectangle((48, 1.2), 16, 0.8, fc='0.55', ec='k')); ax.text(56, 1.6, 'ax (low 16)', ha='center', va='center')
ax.add_patch(Rectangle((48, 0.2), 8, 0.8, fc='0.4', ec='k')); ax.text(52, 0.6, 'ah', ha='center', va='center', color='w')
ax.add_patch(Rectangle((56, 0.2), 8, 0.8, fc='0.3', ec='k')); ax.text(60, 0.6, 'al', ha='center', va='center', color='w')
for b in (0, 8, 16, 32, 48, 56, 64): ax.text(64 - b, 4.15, str(b), ha='center', fontsize=7)
ax.text(32, 4.45, 'bit number (least significant bit at the right)', ha='center', fontsize=8)
fs.save(fig, 'ch37_regs', params={'schematic': True})
# 5 Turing machine: binary increment, simulated
rules = {('R', '0'): ('R', '0', 1), ('R', '1'): ('R', '1', 1), ('R', '_'): ('C', '_', -1),
         ('C', '1'): ('C', '0', -1), ('C', '0'): ('H', '1', 0), ('C', '_'): ('H', '1', 0)}
tape = list('_1011_'); pos, st = 1, 'R'; hist = [(''.join(tape), pos, st)]
while st != 'H':
    ns, wr, d = rules[(st, tape[pos])]; tape[pos] = wr; st = ns; pos += d
    if pos < 0: tape.insert(0, '_'); pos = 0
    hist.append((''.join(tape), pos, st))
    if len(hist) > 30: break
fig, ax = plt.subplots(figsize=(5.2, 3.6)); n = len(hist); W = len(hist[0][0])
for t, (tp, p, s) in enumerate(hist):
    for i, ch in enumerate(tp):
        ax.add_patch(Rectangle((i, -t), 1, 1, fc='0.8' if i == p else 'white', ec='k', lw=0.6)); ax.text(i + .5, -t + .5, ch if ch != '_' else '', ha='center', va='center')
    ax.text(W + 0.3, -t + .5, s, va='center', fontsize=9)
ax.set_xlim(-0.2, W + 1.2); ax.set_ylim(-n + 0.8, 2.0); ax.axis('off'); ax.text(W + .3, 1.4, 'state', fontsize=9); ax.text(0, 1.4, 'tape (shaded = head cell)', fontsize=9)
print('TM final tape', hist[-1][0], 'steps', n - 1)
fs.save(fig, 'ch37_tm', params={'program': 'binary increment of 1011'})
# 6 data sieving cost model
L, B, s = 100e-6, 1e9, 4096  # request latency [s], bandwidth [B/s], piece size [B]; assumed round numbers
g = np.logspace(0, 4.5, 200) * s / 100; n = 1000
t_dir = n * (L + s / B) * np.ones_like(g); t_sv = L + n * (s + g) / B
fig, ax = plt.subplots(); ax.loglog(g / s, t_dir * 1e3, 'k-', label='direct: $n$ small requests'); ax.loglog(g / s, t_sv * 1e3, 'r--', label='data sieving: one large read')
gx = (n - 1) * L * B / n; ax.axvline(gx / s, color='b', ls=':'); ax.text(gx / s * 1.1, 1.5, 'break-even', color='b', fontsize=8)
ax.set_xlabel('gap / piece size $g/s$'); ax.set_ylabel('time for $n=1000$ pieces (ms)'); ax.legend(loc='upper left')
print('break-even gap/s =', gx / s, ' direct ms', t_dir[0] * 1e3, ' sieve ms at g=s', (L + n * 2 * s / B) * 1e3)
fs.save(fig, 'ch37_sieve', params={'L_s': L, 'B': B, 's': s, 'n': n})
