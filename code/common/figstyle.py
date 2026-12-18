# ---------------------------------------------------------------------------
# Reproduction package for: "Single-population human gut communities are predominantly organized into finite, discrete enterotypes rather than continuous gradients"
# Accompanies the manuscript of the same title.
# Original pipeline file: v6common.py.
# Packaging changes: file/module rename, package-relative paths, this header
# and (pipeline scripts only) a raw-data guard. No numerical or statistical
# logic was modified; locked numbers are asserted inline where applicable.
# ---------------------------------------------------------------------------
# Purpose: Figure typography overlay (font sizes, panel letters, 180 mm canvas).
"""v6 figure system: v5.3.1 content + high-readability typography overlay.
Font scale per v6 work order (zero statistics change, display only):
axis titles 10 pt, tick/label 8.5-9 pt, annotations >= 8 pt, panel letters
13 pt bold (Liberation Sans). Canvas width 180 mm = 7.0866 in (2126 px @300dpi).
Never call save() (locked v5 dir); v6 scripts savefig to OUT6 directly.
Renumber map: old Fig1->Fig2, Fig2->Fig3, Fig3->Fig4, Fig4->Fig5;
old FigS6->FigS8, FigS7->FigS6, FigS8->FigS7; S1-S5, S9 unchanged.
"""

import os as _os
_PACK = _os.environ.get("ET_C1_REPRO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))
_RAW = _os.environ.get("ET_C1_RAW", _os.path.join(_PACK, "raw_data"))
_WORK = _os.environ.get("ET_C1_WORK", _os.path.join(_PACK, "pipeline_output"))
_OUTDIR = _os.environ.get("ET_C1_REPRO_OUT", _os.path.join(_PACK, "repro_output"))
from figbase import *  # noqa: F401,F403  (C, CB5, T, VP, BP, load_all, short, iso3_from, CONT, CONT_COL, ital, ...)
import matplotlib
import matplotlib.pyplot as plt  # noqa: F401

FS = {'label': 10.0, 'tick': 9.0, 'leg': 9.0, 'panel': 13.0}
OUT6 = _OUTDIR + '/'
W6 = 7.0866  # 180 mm in inches


def use():
    import figbase
    figbase.use()  # base geometry/palette rcParams
    matplotlib.rcParams.update({
        'axes.titlesize': FS['label'], 'axes.labelsize': FS['label'],
        'xtick.labelsize': FS['tick'], 'ytick.labelsize': FS['tick'],
        'legend.fontsize': FS['leg'],
    })


def plab(ax, letter, x=-0.10, y=1.06):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=FS['panel'],
            fontweight='bold', va='top', ha='left')


def fs8(x):
    """Clamp annotation font sizes to >= 8 pt (v6 spec)."""
    return max(x, 8.0)


def fs85(x):
    """Clamp tick/axis label font sizes to >= 8.5 pt (v6 spec: 8.5-9)."""
    return max(x, 8.5)
