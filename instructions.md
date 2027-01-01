# Information Theory & Turbulent Shear Flows — annotated notes (LaTeX)

Output: `ITTSF_notes.pdf` (rebuilt from `src/original.pdf`, 647-page lecture notes).

## Layout
- `preamble.tex` shared packages, macros, boxes, question registry (`qa` environment); `frontmatter*.tex` title page, question list, how-to-use.
- `chapters/chNN_*.tex` 32 chapters (1-7 Information Theory, 8-9 IT problem sets, 10-15 Turbulent Shear Flows, 16-19 Network Information Theory, 20-23 IT further topics, 24-28 Fluid Mechanics foundations, 29-32 TSF advanced topics; chapters 16-32 are web-only); `cs_it.tex`, `cs_tsf.tex` cheatsheets.
- `scripts/fig*.py` figure scripts (import `figstyle.py`; each writes `figures/*.pdf` with provenance metadata in the PDF Subject field); `scripts/make_main.py` generates `main.tex` + corrections appendix from `notes/corrections_chNN.md`; `scripts/build_book.sh` full build; `scripts/build_chapter.sh N chapters/file.tex` single-chapter build.
- `notes/` agent brief and per-chapter correction logs; `src/` original PDF/text and tag tables (original PDF and text dump are git-ignored).

## Requirements
MiKTeX/TeX Live with pdflatex, newpx, tcolorbox, tikz, pdflscape, cleveref; Python 3.12 with numpy, scipy, matplotlib 3.10.

## Rebuild
- Figures (optional, PDFs are committed): `for f in scripts/fig*.py; do python $f; done` from the repo root.
- Book: `scripts/build_book.sh` (several passes so the question list, TOC and references settle). The question list is written to `build/main.qout` and copied to `build/main.qlist`.
- Metadata check of a figure: `python -c "import sys;sys.path.insert(0,'scripts');from figstyle import *;print(read_meta('ch01_entropy_fn'))"` (any figure name).

## Conventions
Each answer is a `qa` box tagged with the original note id (`date#number`, `Assignment-x.y#number`). Information theory uses log base 2.

## Website (static, generated from the .tex)
Requirements: Node 24 (`cd web && npm install`), Python 3.12, pdflatex, pdftocairo, svgo (npm, in `web/node_modules`).
- Build model (parse chapters, KaTeX math, SVG figures/TikZ; cached in `web/cache`): `python web/convert/build_model.py` (options: `--only 10,11`, `--no-assets`).
- Render site to `site/`: `python web/render.py`
- Check links/sizes: `python web/check_site.py`
- Preview: `cd site && python -m http.server 8765`, then open http://localhost:8765/ (use a server, not file://, for search and offline cache).
- Deploy: `site/` is plain static files with relative links; copy it to any static host. Nothing is published automatically.
- Layout: `web/CONTRACT.md` (model schema), `web/convert/` (converter), `web/templates/` and `web/static/` (HTML/CSS/JS). Reading mode: answers hidden until revealed (toggle in settings); progress is stored in browser localStorage.

## PDF is frozen
From this point the LaTeX PDF is no longer built or edited, and the website no longer links to it. The `.tex` chapters remain the source the website is generated from; all further changes are judged on the website only (`build_model.py` -> `render.py` -> `check_site.py`). Do not run `scripts/build_book.sh`.

## Hosting from this PC (phone access from outside the campus network)
The PC is behind IISc's NAT, so a tunnel is used. Tools: `C:\Users\tvivek\cloudflared_bin\cloudflared.exe` (Cloudflare quick tunnel, no account) and `python -m http.server`.
1. `cd site && python -m http.server 8765` (serves only the static `site/` folder).
2. `C:\Users\tvivek\cloudflared_bin\cloudflared.exe tunnel --no-autoupdate --url http://localhost:8765`; the public `https://<random>.trycloudflare.com` URL is printed in its output (also saved if you redirect it to a log).
3. Open that URL on the phone. The URL changes every time the tunnel restarts, the link is public (anyone with it can read the site), and it works only while this PC is on, awake and both processes are running.
4. After editing chapters: `python web/convert/build_model.py && python web/render.py && python web/check_site.py`; the running server picks up the new `site/` files immediately.
5. Stop: end the two processes (Task Manager, or close their terminals).
