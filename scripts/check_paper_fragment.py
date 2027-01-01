"""Structural + duplicate check for a Papers fragment.  usage: python scripts/check_paper_fragment.py ch42 1   (chapter 42, paper 1)
Checks: qa balance, labels unique (file and across all fragments), dollar balance, \\qref targets exist, \\includegraphics files exist,
near-duplicate question titles/answers inside the fragment and against sibling fragments of the same chapter, glossa density."""
import sys, re, glob, os, difflib
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ch, n = sys.argv[1], int(sys.argv[2])
fn = os.path.join(ROOT, 'notes', 'papers', f'{ch}_p{n:03d}.tex'); s = open(fn, encoding='utf8').read()
QA = re.compile(r'\\begin\{qa\}\[([^\]]*)\]\{(.*?)\}\\label\{([^}]*)\}(.*?)\\end\{qa\}', re.S)
blocks = QA.findall(s); ok = True
def bad(m):
    global ok; ok = False; print('PROBLEM:', m)
if s.count('\\begin{qa}') != s.count('\\end{qa}') or len(blocks) != s.count('\\begin{qa}'): bad('qa begin/end mismatch or unparsable block')
labs = [b[2] for b in blocks]
for l in set(labs):
    if labs.count(l) > 1: bad('duplicate label in file ' + l)
allf = {f: open(f, encoding='utf8').read() for f in glob.glob(os.path.join(ROOT, 'notes', 'papers', 'ch4*_p*.tex'))}
allabels = re.findall(r'\\label\{([^}]*)\}', '\n'.join(allf.values()) + '\n' + '\n'.join(open(f, encoding='utf8').read() for f in glob.glob(os.path.join(ROOT, 'chapters', 'ch[0-3]*.tex'))))
for l in set(labs):
    if allabels.count(l) > 1: bad('label defined more than once across the project: ' + l)
for q in set(re.findall(r'\\qref\{([^}]*)\}', s)):
    if q not in allabels: bad('\\qref to missing label ' + q)
for g in re.findall(r'\\includegraphics(?:\[[^\]]*\])?\{([^}]*)\}', s):
    if not os.path.exists(os.path.join(ROOT, 'figures', g + '.pdf')): bad('missing figure figures/' + g + '.pdf')
for t, tag, lab, body in [(b[1], b[0], b[2], b[3]) for b in blocks]:
    ntext = re.sub(r'\\gloss[a]?\{[^}]*\}\{(?:[^{}]|\{[^{}]*\})*\}', '', body)
    if (body.count('$') % 2): bad('odd dollar count in ' + lab)
    cl=re.sub(r'\\[{}]','',body)
    if cl.count('{')!=cl.count('}'): bad('unbalanced braces in '+lab)
    if (t.count('$') % 2): bad('odd dollar count in title of ' + lab)
    if '\\glossa' in t or '\\gloss' in t: bad('gloss in title of ' + lab)
    if not tag.strip(): bad('empty tag in ' + lab)
norm = lambda x: re.sub(r'\W+', ' ', re.sub(r'\\[a-zA-Z]+', ' ', x.lower()))
items = [(lab, norm(t), norm(body)) for tag, t, lab, body in blocks]
for i in range(len(items)):
    for j in range(i + 1, len(items)):
        rt = difflib.SequenceMatcher(None, items[i][1], items[j][1]).ratio(); ra = difflib.SequenceMatcher(None, items[i][2][:1500], items[j][2][:1500]).ratio()
        if rt > 0.75 or ra > 0.7: print(f'DUPLICATE? {items[i][0]} ~ {items[j][0]} (title {rt:.2f}, answer {ra:.2f})')
for f, txt in allf.items():
    if f == fn or not os.path.basename(f).startswith(ch + '_'): continue
    for tag, t, lab, body in QA.findall(txt):
        for li, tn, bn in items:
            if difflib.SequenceMatcher(None, tn, norm(t)).ratio() > 0.85: print(f'DUPLICATE? {li} ~ {lab} in {os.path.basename(f)} (same title)')
ng = len(re.findall(r'\\glossa\{', s)); print(f'{len(blocks)} questions, {ng} glossa ({ng / max(1, len(blocks)):.1f}/question), {len(re.findall("includegraphics", s))} figures', 'OK' if ok else 'FIX THE PROBLEMS ABOVE')
