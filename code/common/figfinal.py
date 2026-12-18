# ---------------------------------------------------------------------------
# Reproduction package for: "Single-population human gut communities are predominantly organized into finite, discrete enterotypes rather than continuous gradients"
# Accompanies the manuscript of the same title.
# Original pipeline file: v7fcommon.py.
# Packaging changes: file/module rename, package-relative paths, this header
# and (pipeline scripts only) a raw-data guard. No numerical or statistical
# logic was modified; locked numbers are asserted inline where applicable.
# ---------------------------------------------------------------------------
# Purpose: Final figure utilities: canvas QA (text-out-of-canvas detector), left-edge alignment, locked calibration-status colours, deep-dive table paths.
"""v7 FINAL figure system: v6 typography overlay, output to the v7 FINAL package.
Same locked data discipline: display only, zero statistics change.
New v7 panels read ONLY /mnt/results/ET_C1_v7_deep_dive/tables/ + locked v4-v5.2 tables."""

import os as _os
_PACK = _os.environ.get("ET_C1_REPRO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))
_RAW = _os.environ.get("ET_C1_RAW", _os.path.join(_PACK, "raw_data"))
_WORK = _os.environ.get("ET_C1_WORK", _os.path.join(_PACK, "pipeline_output"))
_OUTDIR = _os.environ.get("ET_C1_REPRO_OUT", _os.path.join(_PACK, "repro_output"))
import sys
from figstyle import *  # noqa: F401,F403  (FS, C, CONT, CONT_COL, short, iso3_from, ital, ...)
import matplotlib

import os as _os
OUT7 = (_os.environ.get('ET_C1_REPRO_OUT', _OUTDIR)).rstrip('/') + '/'
W = 7.0866  # 180 mm

V7T = _PACK + '/data/locked/deepdive/'
R5 = _PACK + '/data/locked/main/'
R51 = _PACK + '/data/locked/patch1/'
R52 = _PACK + '/data/locked/patch2/'

# v7 copula calibration status colours (locked before rendering)
ST_COL = {'excess_evidence': '#0072B2',   # blue: beyond the unimodal copula null
          'null_covers': '#B5563C',       # vermilion: null covers the observed gain
          'undecidable': '#D9D9D9',       # light grey: grey zone
          'degenerate': '#FFFFFF'}        # white + hatch: numerically degenerate null


def use7():
    use()


def align_left_edges(fig, specs, renderer=None):
    """Outer-bounding-box left alignment: shift axes horizontally so the leftmost
    drawn text (tick labels / axis labels) of each row starts at the same figure x.
    specs: list of dicts {'ax': ax, 'items': [text artists to measure] or 'auto'}
    Returns the achieved left edges (inches) for the QA report."""
    renderer = renderer or fig.canvas.get_renderer()
    out = []
    for sp in specs:
        ax = sp['ax']
        texts = []
        if 'items' in sp:
            texts = sp['items']
        else:  # auto: y tick labels + ylabel
            texts = ax.get_yticklabels() + ([ax.yaxis.label] if ax.yaxis.get_text() else [])
        x0 = None
        for t in texts:
            if not t.get_text():
                continue
            bb = t.get_window_extent(renderer=renderer)
            x0 = bb.x0 if x0 is None else min(x0, bb.x0)
        out.append(x0 / fig.dpi if x0 is not None else None)
    # shift all but the first to match the min
    target = min(v for v in out if v is not None)
    for sp, cur in zip(specs, out):
        if cur is None or abs(cur - target) < 1e-4:
            continue
        dx_in = target - cur
        p = sp['ax'].get_position()
        sp['ax'].set_position([p.x0 + dx_in / W, p.y0, p.width, p.height])
    return target, out


def qa_canvas(fig, name, FH=None, extra=''):
    """In-canvas QA: every text artist must sit fully inside [0, W] x [0, FH]."""
    import matplotlib
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    FW = W
    FH = FH or fig.get_size_inches()[1]
    viol = []
    for t in fig.findobj(matplotlib.text.Text):
        s = t.get_text()
        if not s.strip() or not t.get_visible():
            continue
        try:
            bb = t.get_window_extent(renderer=rend)
        except Exception:
            continue
        x0, y0 = bb.x0 / fig.dpi, bb.y0 / fig.dpi
        x1, y1 = bb.x1 / fig.dpi, bb.y1 / fig.dpi
        skip = False
        for axq in fig.axes:
            if t in axq.get_xticklabels() or t in axq.get_yticklabels():
                bbx = axq.get_window_extent(renderer=rend)
                if bb.x1 > bbx.x1 + 0.6 or bb.x0 < bbx.x0 - 0.6:
                    skip = True
        if skip:
            continue
        if x0 < -0.005 or x1 > FW + 0.005 or y0 < -0.005 or y1 > FH + 0.005:
            viol.append((round(x0, 3), round(x1, 3), round(y0, 3), round(y1, 3), s[:48]))
    for v in viol:
        print(f'{name} OUT-OF-CANVAS:', v)
    print(f'{name} saved | canvas text violations: {len(viol)}{extra}', flush=True)
    return viol
