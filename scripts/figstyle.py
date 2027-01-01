"""Shared JFM-style matplotlib setup and provenance-embedding save helper."""
import os, sys, json, socket, subprocess, datetime, inspect
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
FIGDIR = os.path.join(ROOT, 'figures')
os.makedirs(FIGDIR, exist_ok=True)
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 10, 'axes.labelsize': 11,
 'legend.fontsize': 9, 'legend.frameon': False, 'xtick.direction': 'in', 'ytick.direction': 'in',
 'xtick.top': True, 'ytick.right': True, 'axes.linewidth': 0.8, 'lines.linewidth': 1.4, 'figure.figsize': (5.2, 3.3),
 'savefig.bbox': 'tight', 'savefig.pad_inches': 0.03, 'axes.prop_cycle': plt.cycler(color=['k', 'r', 'b', 'c', 'm', 'g'])})
C = dict(k='k', r='r', b='b', c='c', m='m', g='g')
LS = ['-', '--', '-.', ':', (0, (5, 1, 1, 1, 1, 1)), (0, (1, 1))]
def _git(d):
    try: return subprocess.check_output(['git', '-C', d, 'rev-parse', '--short', 'HEAD'], stderr=subprocess.DEVNULL).decode().strip()
    except Exception: return 'none'
def save(fig, name, source_data=None, params=None):
    """Save figures/<name>.pdf with provenance (file, script, data, time, host, git, params) in the PDF Info dict."""
    script = os.path.abspath(inspect.stack()[1].filename)
    path = os.path.join(FIGDIR, name + '.pdf')
    rec = dict(file_path=path, script_path=script, source_data=source_data or ['analytic (no external data)'],
               created=datetime.datetime.now().isoformat(timespec='seconds'), host=socket.gethostname(),
               git_commit=_git(os.path.dirname(script)), params=params or {})
    fig.savefig(path, metadata={'Subject': json.dumps(rec, default=str), 'Keywords': 'script=' + script, 'Creator': script})
    plt.close(fig)
    return path
def read_meta(name):
    import re
    b = open(os.path.join(FIGDIR, name + '.pdf'), 'rb').read()
    return re.findall(rb'/Subject\s*\((.*?)\)\s*/', b, re.S)[:1] or b[:0]
