# ---------------------------------------------------------------------------
# Reproduction package for: "Single-population human gut communities are predominantly organized into finite, discrete enterotypes rather than continuous gradients"
# Accompanies the manuscript of the same title.
# Original pipeline file: patch_v7r2_fig1.py.
# Packaging changes: file/module rename, package-relative paths, this header
# and (pipeline scripts only) a raw-data guard. No numerical or statistical
# logic was modified; locked numbers are asserted inline where applicable.
# ---------------------------------------------------------------------------
# Purpose: Fig. 1: conceptual schematic — pixel-level label overlay on the shipped base image (no data are plotted).
"""Fig 1 (v7_rewrite_v2): composite repair of the nano-banana concept figure.
The AI render (fig1_v7r2_concept_v2.jpg) is correct everywhere EXCEPT panel a top:
it drew 5 wavy components while the caption says "pool 4 offset cohorts", and the
spec requires 4 truly BIMODAL cohorts whose peaks/valleys smear into one smooth bump.
Fix: replace only the two curve strips (components + pooled) with matplotlib-drawn
honest mixtures (pooled curve = the exact normalized sum of the 4 components).
Everything else (all text, flowchart, roadmap) stays pixel-identical.
Display-only illustration; no locked statistic involved."""

import os as _os
_PACK = _os.environ.get("ET_C1_REPRO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))
_RAW = _os.environ.get("ET_C1_RAW", _os.path.join(_PACK, "raw_data"))
_WORK = _os.environ.get("ET_C1_WORK", _os.path.join(_PACK, "pipeline_output"))
_OUTDIR = _os.environ.get("ET_C1_REPRO_OUT", _os.path.join(_PACK, "repro_output"))
_sys = __import__("sys")
_sys.path.insert(0, _os.path.join(_PACK, "code", "common"))
_os.makedirs(_OUTDIR, exist_ok=True)
import numpy as np
from PIL import Image, ImageFilter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import norm

SRC = _PACK + '/data/assets/fig1_concept_base.jpg'
OUT = _OUTDIR + '/Fig1.png'

# ---- 0) upscale 2x to match the previously delivered 2752x1536 (388 dpi) ----
im = Image.open(SRC).convert('RGB').resize((2752, 1536), Image.LANCZOS)

# ---- 1) design the 4 offset bimodal cohorts + their exact pooled sum ----
x = np.linspace(0, 10, 1200)
COLS = ['#2C7FB0', '#4E9A94', '#B5563C', '#E2A63D']   # blue / teal / vermilion / orange

def build(spacing):
    offs = [spacing * i for i in range(4)]
    comps = []
    for off in offs:
        m = 0.58 * norm.pdf(x, 2.35 + off, 0.55) + 0.42 * norm.pdf(x, 3.75 + off, 0.63)
        comps.append(m / m.max())
    pool = np.sum(comps, axis=0); pool /= pool.max()
    pk = np.argmax(pool)
    dip = 1 - pool[pk - 60:pk + 60].min() / max(pool[:pk].max(), pool[pk:].max())
    return offs, comps, pool, dip

# largest peak spacing whose pooled sum is still smooth (central dip < 5%);
# smearing needs the offset peaks INTERLEAVED, so scan wider spacings
best = None
for sp in [0.86, 0.92, 0.98, 1.04, 1.10]:
    OFFS, comps, pooled, dip = build(sp)
    print(f'spacing {sp:.2f}: pooled central dip {100 * dip:.1f}%')
    if dip < 0.05:
        best = (OFFS, comps, pooled, dip)
        break
assert best is not None, 'no spacing yields a smooth pooled curve'
OFFS, comps, pooled, dip = best

def strip(figw_in, figh_in, draw):
    fig = plt.figure(figsize=(figw_in, figh_in), dpi=300)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off(); ax.set_xlim(0, 10)
    draw(ax)
    fig.canvas.draw()
    buf = np.asarray(fig.canvas.buffer_rgba())
    img = Image.fromarray(buf[:, :, :3].copy())
    plt.close(fig)
    return img

# strokes only where the curve stands above its baseline (round caps melt into
# the white background naturally; the flat baseline itself is never stroked)
MASK = 0.004

# ---- 2) components strip: 4 offset bimodal curves, staggered baselines ----
def draw_comps(ax):
    ax.set_ylim(-0.42, 1.12)
    for k, (m, c) in enumerate(zip(comps, COLS)):
        yb = -0.10 * k
        sel = m > MASK
        ax.fill_between(x, yb, yb + m, color=c, alpha=0.16, lw=0)
        ax.plot(x[sel], (yb + m)[sel], color=c, lw=2.6, solid_capstyle='round')

# ---- 3) pooled strip: exact sum as one broad grey bump ----
def draw_pooled(ax):
    ax.set_ylim(-0.06, 1.12)
    sel = pooled > MASK
    ax.fill_between(x, 0, pooled, color='#8C8C8C', alpha=0.30, lw=0)
    ax.plot(x[sel], pooled[sel], color='#6E6E6E', lw=2.8, solid_capstyle='round')

# regions measured on the 2752x1536 canvas (2x the 1376x768 AI render)
REG_COMP = (30, 240, 880, 508)     # x0, y0, x1, y1 — 4 components strip
REG_POOL = (30, 616, 880, 816)     # pooled bump strip
for reg, drw, tag in [(REG_COMP, draw_comps, 'components'), (REG_POOL, draw_pooled, 'pooled')]:
    x0, y0, x1, y1 = reg
    w_px, h_px = x1 - x0, y1 - y0
    patch = strip(w_px / 300, h_px / 300, drw).resize((w_px, h_px), Image.LANCZOS)
    patch = patch.filter(ImageFilter.GaussianBlur(0.5))   # match AI softness
    im.paste(patch, (x0, y0))

# ---- 3b) v7r2 micro-fixes (user review): footnote typo + AGP box colour ----
# (i) bottom-right footnote: 'zero-infiation' -> redraw the whole line correctly
#     (erase to the pure-white background, redraw in matching small italic sans)
from PIL import ImageDraw, ImageFont
FT = matplotlib.get_data_path() + '/fonts/ttf/'
dr = ImageDraw.Draw(im)
dr.rectangle([1905, 1415, 2710, 1490], fill=(255, 255, 255))
f_note = ImageFont.truetype(FT + 'DejaVuSans-Oblique.ttf', 28)
dr.text((1915, 1452), 'copula-calibrated nulls; zero-inflation controlled',
        font=f_note, fill=(30, 30, 30), anchor='lm')

# (ii) AGP validation box: dark grey -> VP-style light grey (215,215,215), white
#      text -> black; box geometry and text content unchanged
AGP = (942, 1200, 1375, 1478)   # measured dark-box extent; keeps the 20 px gap to VP box
dr.rounded_rectangle(AGP, radius=30, fill=(215, 215, 215))
f_b1 = ImageFont.truetype(FT + 'DejaVuSans-Bold.ttf', 40)
f_r1 = ImageFont.truetype(FT + 'DejaVuSans.ttf', 34)
cx = (AGP[0] + AGP[2]) // 2
dr.text((cx, 1280), 'AGP validation', font=f_b1, fill=(15, 15, 15), anchor='mm')
dr.text((cx, 1348), '(n = 19,201;', font=f_r1, fill=(15, 15, 15), anchor='mm')
dr.text((cx, 1402), '15,388 unique)', font=f_r1, fill=(15, 15, 15), anchor='mm')

# soften the two patched regions to match the AI render's slight blur
for reg in [(1895, 1405, 2720, 1500), (930, 1188, 1387, 1490)]:
    x0, y0, x1, y1 = reg
    soft = im.crop(reg).filter(ImageFilter.GaussianBlur(0.5))
    im.paste(soft, (x0, y0))

im.save(OUT)
print('Fig1 composite saved:', OUT, im.size)

# ---- 4) wrap as 180 mm-wide PDF (same approach as the delivered v7 Fig1) ----
fig = plt.figure(figsize=(7.0866, 7.0866 * im.size[1] / im.size[0]))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off()
ax.imshow(im)
fig.savefig(_OUTDIR + '/Fig1.pdf')
plt.close(fig)
print('Fig1.pdf wrapped at 7.0866 in wide')
