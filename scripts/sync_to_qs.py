"""Mirror the publishable sources of it_tsf into the qs source repo and optionally commit+push (GitHub Actions then builds and deploys).
usage: python scripts/sync_to_qs.py [--dry] [--push -m "message"]   (push only when the user asks to publish)"""
import os, sys, shutil, filecmp, subprocess, argparse, fnmatch
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..')); Q = r'C:\Users\tvivek\qs_src'
DIRS = ['chapters', 'figures', 'notes/papers/coverage', 'web']          # mirrored recursively (deletions propagated)
SKIP = ['web/convert/mathrender.js', 'web/node_modules', 'web/cache', '__pycache__', 'web/prebuilt/.keep']
GLOBS = [('notes', 'corrections_ch*.md'), ('notes/papers', 'ch*_p*.tex')]  # mirrored per pattern
FILES = ['preamble.tex', 'scripts/assemble_papers.py']
ap = argparse.ArgumentParser(); ap.add_argument('--dry', action='store_true'); ap.add_argument('--push', action='store_true'); ap.add_argument('-m', default='Update sources'); a = ap.parse_args()
skip = lambda rel: any(rel == s or rel.startswith(s + '/') or ('/' + s + '/') in '/' + rel + '/' for s in SKIP)
plan = {'copy': [], 'delete': []}
def want(src_root, dst_root, rel_files):
    for rel in rel_files:
        s, d = os.path.join(src_root, rel), os.path.join(dst_root, rel)
        if not os.path.exists(d) or not filecmp.cmp(s, d, shallow=False): plan['copy'].append((s, d))
def listing(base, pat=None):
    out = set()
    for root, ds, fs in os.walk(base):
        ds[:] = [x for x in ds if not skip(os.path.relpath(os.path.join(root, x), R).replace('\\', '/'))]
        for f in fs:
            if pat and not fnmatch.fnmatch(f, pat): continue
            rp = os.path.relpath(os.path.join(root, f), R).replace('\\', '/')
            if not skip(rp): out.add(rp)
    return out
def mirror(base, pat=None, recurse=True):
    sb, db = os.path.join(R, base), os.path.join(Q, base)
    src = {p for p in listing(sb if os.path.isdir(sb) else R, pat) if p.startswith(base + '/') and (recurse or p.count('/') == base.count('/') + 1)}
    dst = set()
    if os.path.isdir(db):
        for root, ds, fs in os.walk(db):
            ds[:] = [x for x in ds if not skip(os.path.relpath(os.path.join(root, x), Q).replace('\\', '/'))]
            for f in fs:
                p = os.path.relpath(os.path.join(root, f), Q).replace('\\', '/')
                if (not pat or fnmatch.fnmatch(f, pat)) and (recurse or p.count('/') == base.count('/') + 1): dst.add(p)
    want(R, Q, sorted(src)); plan['delete'] += [os.path.join(Q, p) for p in sorted(dst - src)]
for d in DIRS: mirror(d)
for b, pat in GLOBS: mirror(b, pat, recurse=False)
want(R, Q, [f for f in FILES if os.path.exists(os.path.join(R, f))])
print('copy %d, delete %d' % (len(plan['copy']), len(plan['delete'])))
for s, d in plan['copy'][:15]: print('  +', os.path.relpath(d, Q))
for d in plan['delete'][:15]: print('  -', os.path.relpath(d, Q))
if a.dry: sys.exit(0)
for s, d in plan['copy']: os.makedirs(os.path.dirname(d), exist_ok=True); shutil.copyfile(s, d)
for d in plan['delete']: os.remove(d)
g = lambda *x: subprocess.run(['git', '-C', Q, *x], check=True)
g('add', '-A'); st = subprocess.run(['git', '-C', Q, 'status', '--short'], capture_output=True, text=True).stdout.strip()
print(st[:1500] or 'nothing to commit')
if a.push and st:
    g('commit', '-q', '-m', a.m, '-m', 'Co-Authored-By: Claude Sonnet 5.5 <noreply@anthropic.com>'); g('push', 'origin', 'main')
