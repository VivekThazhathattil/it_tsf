"""Generate main.tex from chapters/chNN_*.tex (order, parts) and corrections appendix from notes/corrections_chNN.md."""
import glob, os, re
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
chs = sorted(glob.glob(os.path.join(R, 'chapters', 'ch[0-9][0-9]_*.tex')))
parts = {1: 'Part I --- Information Theory', 8: 'Part II --- Information Theory: Problem Sets with Solutions', 10: 'Part III --- Turbulent Shear Flows'}
def esc(t):
    ops = [('<=>', '@@iff@@'), ('=>', '@@imp@@'), ('->', '@@to@@'), ('>=', '@@ge@@'), ('<=', '@@le@@'), ('!=', '@@ne@@'), ('<<', '@@ll@@'), ('~=', '@@ap@@')]
    for a, b in ops: t = t.replace(a, b)
    t = ''.join(c if ord(c) < 128 else '?' for c in t)
    m = {'\\': r'\textbackslash{}', '{': r'\{', '}': r'\}', '$': r'\$', '&': r'\&', '#': r'\#', '%': r'\%', '_': r'\_', '^': r'\^{}', '~': r'\~{}', '<': r'\textless{}', '>': r'\textgreater{}', '|': r'\textbar{}'}
    t = ''.join(m.get(c, c) for c in t)
    for k, v in {'iff': r'$\Leftrightarrow$', 'imp': r'$\Rightarrow$', 'to': r'$\to$', 'ge': r'$\ge$', 'le': r'$\le$', 'ne': r'$\ne$', 'll': r'$\ll$', 'ap': r'$\approx$'}.items(): t = t.replace(f'@@{k}@@', v)
    return t
def corrections():
    o = []
    for f in sorted(glob.glob(os.path.join(R, 'notes', 'corrections_ch[0-9][0-9].md'))):
        n = int(re.search(r'ch(\d\d)', f).group(1)); items = [l[1:].strip() for l in open(f, encoding='utf8') if l.strip().startswith(('-', '*'))]
        if items: o.append(f'\\section*{{Chapter {n}}}\\addcontentsline{{toc}}{{section}}{{Chapter {n}}}\\begin{{itemize}}\\footnotesize\\raggedright' + ''.join(f'\\item {esc(i)}\n' for i in items) + '\\end{itemize}')
    return '\n'.join(o)
FAST = os.environ.get('FAST') == '1'; ONLY = [int(x) for x in os.environ.get('ONLY', '').split(',') if x]
L = [r'\documentclass[11pt,a4paper,openany]{book}', r'\input{preamble}', r'\input{frontmatter_setup}'] + ([r'\def\fastmode{1}'] if FAST else []) + ([r'\includeonly{' + ','.join(f'chapters/ch{n:02d}' for n in ONLY) + '}'] if ONLY else []) + [r'\begin{document}', r'\input{frontmatter}', r'\input{chapters/cs_it}', r'\input{chapters/cs_tsf}']
for f in chs:
    n = int(re.search(r'ch(\d\d)_', f).group(1)); rel = os.path.relpath(f, R).replace('\\', '/')[:-4]
    if n in parts: L += [rf'\part{{{parts[n]}}}', rf'\qlistpart{{{parts[n]}}}']
    L.append(rf'\include{{{rel}}}')
L += [r'\appendix', r'\chapter{Corrections made to the original notes}', r'\label{app:corr}',
      r'The following substantive errors in the original handwritten-style notes were corrected while rebuilding them (minor typos are not listed). Tags refer to the original question numbers.',
      corrections(), r'\end{document}']
open(os.path.join(R, 'main.tex'), 'w', encoding='utf8').write('\n'.join(L))
print(len(chs), 'chapters')
