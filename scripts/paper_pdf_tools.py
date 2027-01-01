"""PDF helpers for the paper-to-questions skill.
  info   PDF                         page count, per-page text length, figure/table caption hits
  text   PDF OUTDIR                  per-page text files p001.txt ... (layout kept) + all.txt
  render PDF OUTDIR [--dpi 110] [--pages 1-5,9]   page PNGs to look at (figures, tables, equations)
  find   PDF                         "Fig./Figure/Table N" caption lines with page and bbox (points)
  crop   PDF PAGE X0 Y0 X1 Y1 NAME   crop (points, origin top-left, page 1-based) into figures/NAME.pdf (vector kept)
  raster PDF PAGE X0 Y0 X1 Y1 NAME [--dpi 200]   same crop but rasterised into figures/NAME.pdf (for huge/heavy figures)
"""
import sys, os, re, argparse, datetime, json
try:
    import pymupdf as fitz
except ImportError:
    import fitz

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CAP = re.compile(r'^\s*(Fig(?:ure)?\.?|FIG(?:URE)?\.?|Table|TABLE)\s*([A-Z]?\d+[a-z]?)[\.:\s]')


def pages_arg(spec, n):
    if not spec: return list(range(1, n + 1))
    out = []
    for part in spec.split(','):
        a, _, b = part.partition('-'); out += range(int(a), int(b or a) + 1)
    return [p for p in out if 1 <= p <= n]


def cmd_info(a):
    d = fitz.open(a.pdf); print('pages', len(d), 'title', d.metadata.get('title'))
    for i, p in enumerate(d, 1):
        t = p.get_text(); caps = [m.group(0).strip() for m in map(CAP.match, t.splitlines()) if m]
        print(f'p{i:03d} chars {len(t):6d} images {len(p.get_images()):2d} drawings {len(p.get_drawings()):4d}', ' | '.join(caps))


def cmd_text(a):
    d = fitz.open(a.pdf); os.makedirs(a.out, exist_ok=True); allt = []
    for i, p in enumerate(d, 1):
        t = p.get_text('text', sort=True); allt.append(f'\n===== page {i} =====\n' + t)
        open(os.path.join(a.out, f'p{i:03d}.txt'), 'w', encoding='utf8').write(t)
    open(os.path.join(a.out, 'all.txt'), 'w', encoding='utf8').write(''.join(allt)); print(len(d), 'pages ->', a.out)


def cmd_render(a):
    d = fitz.open(a.pdf); os.makedirs(a.out, exist_ok=True)
    for i in pages_arg(a.pages, len(d)):
        d[i - 1].get_pixmap(dpi=a.dpi).save(os.path.join(a.out, f'p{i:03d}.png'))
    print('rendered to', a.out)


def cmd_find(a):
    d = fitz.open(a.pdf)
    for i, p in enumerate(d, 1):
        for b in p.get_text('blocks'):
            first = b[4].strip().splitlines()[0] if b[4].strip() else ''
            m = CAP.match(first)
            if m: print(f'p{i:03d} bbox=({b[0]:.0f},{b[1]:.0f},{b[2]:.0f},{b[3]:.0f}) page={p.rect.width:.0f}x{p.rect.height:.0f} :: {first[:90]}')


def prov(a, kind):
    return {'title': a.name, 'subject': json.dumps({'script': os.path.abspath(__file__), 'source_pdf': os.path.abspath(a.pdf), 'page': a.page,
            'rect_pt': [a.x0, a.y0, a.x1, a.y1], 'kind': kind, 'created': datetime.datetime.now().isoformat()}), 'creator': 'paper_pdf_tools.py (PyMuPDF)'}


def out_path(name):
    p = os.path.join(ROOT, 'figures', name + '.pdf')
    if os.path.exists(p): sys.exit('refusing to overwrite existing ' + p)
    return p


def cmd_crop(a):
    src = fitz.open(a.pdf); r = fitz.Rect(a.x0, a.y0, a.x1, a.y1); out = out_path(a.name)
    new = fitz.open(); pg = new.new_page(width=r.width, height=r.height)
    pg.show_pdf_page(pg.rect, src, a.page - 1, clip=r)
    new.set_metadata(prov(a, 'vector crop')); new.save(out, garbage=4, deflate=True)
    print(out, os.path.getsize(out) // 1024, 'KB')


def cmd_raster(a):
    src = fitz.open(a.pdf); r = fitz.Rect(a.x0, a.y0, a.x1, a.y1); out = out_path(a.name)
    pix = src[a.page - 1].get_pixmap(dpi=a.dpi, clip=r)
    new = fitz.open(); pg = new.new_page(width=r.width, height=r.height); pg.insert_image(pg.rect, pixmap=pix)
    new.set_metadata(prov(a, 'raster crop')); new.save(out, garbage=4, deflate=True)
    print(out, os.path.getsize(out) // 1024, 'KB')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sp = ap.add_subparsers(dest='c', required=True)
    for n, f in (('info', cmd_info), ('find', cmd_find)): s = sp.add_parser(n); s.add_argument('pdf'); s.set_defaults(f=f)
    s = sp.add_parser('text'); s.add_argument('pdf'); s.add_argument('out'); s.set_defaults(f=cmd_text)
    s = sp.add_parser('render'); s.add_argument('pdf'); s.add_argument('out'); s.add_argument('--dpi', type=int, default=110); s.add_argument('--pages'); s.set_defaults(f=cmd_render)
    for n, f in (('crop', cmd_crop), ('raster', cmd_raster)):
        s = sp.add_parser(n); s.add_argument('pdf'); s.add_argument('page', type=int)
        for k in ('x0', 'y0', 'x1', 'y1'): s.add_argument(k, type=float)
        s.add_argument('name'); s.set_defaults(f=f)
        if n == 'raster': s.add_argument('--dpi', type=int, default=200)
    a = ap.parse_args(); a.f(a)
