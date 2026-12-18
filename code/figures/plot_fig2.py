# ---------------------------------------------------------------------------
# Reproduction package for: "Single-population human gut communities are predominantly organized into finite, discrete enterotypes rather than continuous gradients"
# Accompanies the manuscript of the same title.
# Original pipeline file: plot_v7r2_fig2.py.
# Packaging changes: file/module rename, package-relative paths, this header
# and (pipeline scripts only) a raw-data guard. No numerical or statistical
# logic was modified; locked numbers are asserted inline where applicable.
# ---------------------------------------------------------------------------
# Purpose: Fig. 2: world map of blocks, power curve, subject-leakage audit panel, birth-cohort inset.
"""Fig 2 (v7_rewrite_v2; Results 1: why earlier studies failed).
a = world map of the 655 single-population blocks (locked v6/v7 code, enlarged + left-aligned)
b = NEW: cohort-size distribution of the 655 blocks; pre-locked n = 1,000 floor;
    615/655 (93.9%) underpowered; synthetic-grid power note (D = 2, w = 0.5; locked cells)
c = 5-cohort pooling triptych (locked v6/v7 code; wspace = 0.85 keeps y-labels clear)
d = two false-discreteness positive controls: left = HMP IBD subject-leakage collapse
    (random +0.324 -> grouped -0.961, p = 1.0; ShaoY grouped + AGP dedup controls kept);
    right = ShaoY_2019 birth-cohort confound collapse (newborn stratum: Delta = -1.23,
    p = 1.0, single peak). All numbers read from locked tables; zero recomputation."""

import os as _os
_PACK = _os.environ.get("ET_C1_REPRO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))
_RAW = _os.environ.get("ET_C1_RAW", _os.path.join(_PACK, "raw_data"))
_WORK = _os.environ.get("ET_C1_WORK", _os.path.join(_PACK, "pipeline_output"))
_OUTDIR = _os.environ.get("ET_C1_REPRO_OUT", _os.path.join(_PACK, "repro_output"))
_sys = __import__("sys")
_sys.path.insert(0, _os.path.join(_PACK, "code", "common"))
_os.makedirs(_OUTDIR, exist_ok=True)
import sys
import numpy as np
import pandas as pd
import figfinal as vc
from figstyle import *   # noqa: F401,F403
vc.use7()
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import gaussian_kde
import geopandas as gpd

d = load_all()
oof, pool_pca, pdemo, roll = d['oof'], d['pool_pca'], d['pdemo'], d['roll']
adj = d['adj']

# ---- locked numbers for panels b and d (assert, never recompute) ----
bv = pd.read_csv(T + 'block_verdicts.tsv', sep='\t')
assert len(bv) == 655
n_low = int((bv.n < 1000).sum())
assert n_low == 615, n_low
pc = pd.read_csv(T + 'power_curve.tsv', sep='\t')
pw = pc[(pc.D == 2) & (pc.w == 0.5)].set_index(['base', 'n']).recovery
assert (pw[('cmd', 500)], pw[('hmc', 500)]) == (0.50, 0.56)
assert pw[('cmd', 1000)] == 0.86 and pw[('hmc', 1000)] == 0.88

gc = pd.read_csv(vc.R5 + 'leakage_groupcv_arms.csv')
ded = pd.read_csv(vc.R51 + 'leakage_dedup_arms.csv')
agp0 = pd.read_csv(_PACK + '/data/agp/stratum_0.csv').iloc[0]
def gcv(b, a):
    return gc[(gc.block == b) & (gc.arm == a)].iloc[0]
hmp_r, hmp_g = gcv('HMP_2019_ibdmdb', 'random_cv_primary_locked'), gcv('HMP_2019_ibdmdb', 'grouped_cv_subject')
assert round(hmp_r.delta, 3) == 0.324 and round(hmp_g.delta, 3) == -0.961

import re
cs = pd.read_csv(T + 'cmd_stratification.tsv', sep='\t')
runs = []
for _, r in cs.iterrows():
    m = re.search(r'RUN: n=(\d+) dT=([+\-\d.]+) null=([-\d.]+) p=([-\d.]+) -> (\w+)', str(r.note))
    if m:
        runs.append({'study': r.study, 'axis': r.axis, 'level': r.level, 'n': int(m.group(1)),
                     'delta': float(m.group(2)), 'null_mean': float(m.group(3)),
                     'p': float(m.group(4)), 'verdict': m.group(5)})
csR = pd.DataFrame(runs)
sh_new = csR[(csR.study == 'ShaoY_2019') & (csR.level == 'newborn')].iloc[0]
assert sh_new.n == 1470 and round(sh_new.delta, 2) == -1.23 and sh_new.p == 1.0

# ================= canvas =================
FW, FH = vc.W, 9.6
fig = plt.figure(figsize=(FW, FH))
gs = fig.add_gridspec(3, 2, height_ratios=[0.98, 0.68, 1.04], hspace=0.46, wspace=0.30,
                      width_ratios=[1.02, 0.98], left=0.075, right=0.978, top=0.952,
                      bottom=0.098)
DEF = []

# ---- a: world map ----
axm = fig.add_subplot(gs[0, 0])
world = gpd.read_file(_PACK + '/data/assets/ne110.zip')
ct = roll.groupby('iso3').agg(samples=('samples', 'sum'), blocks=('blocks', 'sum')).reset_index()
world = world.merge(ct, left_on='ADM0_A3', right_on='iso3', how='left')
world.plot(ax=axm, color='#F0EFEA', edgecolor='white', lw=0.2)
w2 = world.dropna(subset=['samples'])
vmax = np.log10(w2.samples.max())
w2.plot(ax=axm, column=np.log10(w2.samples), cmap='Blues', edgecolor='white', lw=0.2,
        vmin=1.5, vmax=vmax)
sm = plt.cm.ScalarMappable(cmap='Blues', norm=plt.Normalize(1.5, vmax))
axm.set_axis_off()
n_mapped = int(roll.dropna(subset=['iso3']).iso3.nunique())
n_un = int(roll[roll.iso3.isna()].samples.sum())
axm.set_title(f'655 blocks · 189,490 samples\n{n_mapped} countries', loc='left', pad=2)
DEF.append((axm, 0.0, None,
            f'{n_un:,} samples in country-unassigned\nblocks not shown',
            dict(fontsize=fs8(FS['tick'] - 1), color='#555555', va='top')))

# ---- b: cohort-size distribution (NEW) ----
axh = fig.add_subplot(gs[0, 1])
bins = np.logspace(np.log10(60), np.log10(23000), 26)
cnts, edges, patches = axh.hist(bv.n.values, bins=bins)
mid = np.sqrt(edges[:-1] * edges[1:])
for p, m in zip(patches, mid):
    p.set_facecolor(C['hmc'] if m >= 1000 else '#B9CCE0')
# capped below the two right-aligned note blocks (was crossing the bold stat text)
axh.axvline(1000, color='k', ls='--', lw=0.9, ymax=0.52)
axh.text(1075, axh.get_ylim()[1] * 0.40, 'n = 1,000 floor', fontsize=8.0, ha='left',
         va='center', rotation=90)
axh.text(0.97, 0.965, '615/655 (93.9%) cohorts\nunderpowered (n < 1,000)',
         transform=axh.transAxes, fontsize=9.0, ha='right', va='top', fontweight='bold',
         color='#1F4E79')
axh.text(0.97, 0.72, 'synthetic power grid (D = 2):\n50–56% power at n = 500\nvs ≥ 86% at n = 1,000',
         transform=axh.transAxes, fontsize=8.0, ha='right', va='top', color='#333333')
axh.set_xscale('log')
axh.set_xticks([100, 500, 1000, 5000, 20000])
axh.set_xticklabels(['100', '500', '1,000', '5,000', '20,000'])
axh.set_xlabel('samples per single-population cohort', fontsize=FS['label'])
axh.set_ylabel('cohorts per bin', fontsize=FS['label'])
axh.tick_params(labelsize=FS['tick'])
axh.set_title('historical single-cohort studies:\nsample sizes mostly below the floor', loc='left', pad=2)

# ---- c: pooling triptych (locked code, wspace = 0.85) ----
gb = gs[1, :].subgridspec(1, 3, width_ratios=[1.15, 1.0, 0.95], wspace=0.85)
studies = sorted(pool_pca.study.unique())
cols5 = dict(zip(studies, CB5))
lab5s = lambda s: (s.replace('_2020_a', '').replace('_2019_ibdmdb', ' (IBD)')
                   .replace('_2016', '').replace('_2021', '').replace('_2019', ''))
ax = fig.add_subplot(gb[0])
for s in studies:
    dd = pool_pca[pool_pca.study == s]
    ax.scatter(dd.PC1, dd.PC2, s=2, alpha=0.35, color=cols5[s], lw=0, label=lab5s(s))
ax.set_xlabel('PC1 of pooled clr', fontsize=FS['label'])
ax.set_ylabel('PC2', fontsize=FS['label'])
leg_c = ax.legend(fontsize=fs85(FS['leg'] - 1), frameon=True, markerscale=3, loc='best',
                  borderpad=0.1, labelspacing=0.25, handletextpad=0.2,
                  title='5 cohorts · 7,335 samples', title_fontsize=fs85(FS['leg'] - 1))
leg_c.get_frame().set_facecolor('white'); leg_c.get_frame().set_edgecolor('none')
leg_c.get_frame().set_alpha(0.88)
ax.tick_params(labelsize=FS['tick'])
ax.set_title('pooled ordination', loc='left', pad=2)
axc1 = ax

ax = fig.add_subplot(gb[1])
for i, s in enumerate(studies):
    dd = oof[(oof.base == 'cmd') & (oof.block == s)]
    kde = gaussian_kde(dd.score, bw_method=0.25)
    xs = np.linspace(-4.5, 4.5, 400)
    y = kde(xs); y = y / y.max() * 0.8
    ax.fill_between(xs, i, i + y, color=cols5[s], alpha=0.55, lw=0)
    ax.text(-4.4, i + 0.42, lab5s(s), fontsize=fs8(FS['tick'] - 1), va='center')
ax.set_ylim(-0.5, len(studies) - 0.2); ax.set_xlim(-4.5, 4.5)
ax.set_yticks([]); ax.set_xlabel('OOF discriminant score', fontsize=FS['label'])
ax.tick_params(labelsize=FS['tick'])
ax.spines['left'].set_visible(False)
ax.set_title('within-cohort scores', loc='left', pad=2)
axc2 = ax

ax = fig.add_subplot(gb[2])
cmd5 = adj[adj.base == 'cmd'].set_index('block').loc[studies].reset_index()
for i, (_, r) in enumerate(cmd5.iterrows()):
    ax.plot([r.null_mean - 2 * r.null_sd, r.null_mean + 2 * r.null_sd], [i, i],
            color='#CCCCCC', lw=4.5, solid_capstyle='butt', zorder=1)
    ax.plot(r.gmm_delta, i, 'o', color=C['hmc'], ms=4.5, zorder=3)
rowp = pdemo.iloc[0]
ax.plot([rowp.null_mean - 2 * rowp.null_sd, rowp.null_mean + 2 * rowp.null_sd], [5, 5],
        color='#CCCCCC', lw=4.5, solid_capstyle='butt', zorder=1)
ax.plot(rowp.delta_nats, 5, 's', color=C['cmd'], ms=6, zorder=3)
ax.axvline(0, color='k', lw=0.7)
ax.set_yticks(list(range(5)) + [5])
ax.set_yticklabels([lab5s(b) for b in cmd5.block] + ['Pooled\n(no homog.)'],
                   fontsize=fs8(FS['tick'] - 1))
ax.set_xlabel('two-type gain $\\Delta$ (nats)', fontsize=FS['label'])
ax.tick_params(labelsize=FS['tick'])
ratio = rowp.delta_nats / cmd5.gmm_delta.median()
ax.set_title(f'pooling inflates $\\Delta$ ×{ratio:.1f}', loc='right', pad=2)
axc3 = ax

# ---- d-left: subject-leakage audit (locked numbers) ----
gd = gs[2, :].subgridspec(1, 2, width_ratios=[1.10, 0.90], wspace=0.34)
axb = fig.add_subplot(gd[0])
DISC, COMP, NGREY = '#0072B2', '#D55E00', '#999999'
dd_agp = ded[ded.arm == 'agp_full_dedup'].iloc[0]
pts = [(1, hmp_r), (2, hmp_g),
       (3, gcv('ShaoY_2019', 'random_cv_primary_locked')),
       (4, gcv('ShaoY_2019', 'grouped_cv_subject'))]
for x, r in pts:
    axb.plot([x - 0.13, x + 0.13], [r.null_mean, r.null_mean], color=NGREY, lw=1.8, zorder=2)
    axb.scatter([x], [r.delta], s=26, color=DISC if r.p <= 0.005 else COMP,
                edgecolor='k', lw=0.35, zorder=3)
for x, dlt, nm, p in [(5, agp0.gmm_delta, agp0.null_mean, agp0.p_tied),
                      (6, dd_agp.delta, dd_agp.null_mean, dd_agp.p)]:
    axb.plot([x - 0.13, x + 0.13], [nm, nm], color=NGREY, lw=1.8, zorder=2)
    axb.scatter([x], [dlt], s=26, color=DISC if p <= 0.005 else COMP, edgecolor='k',
                lw=0.35, zorder=3)
# anchored right of the grouped-HMP point (was ha=right at 1.78, crossing the y-axis);
# white backing masks the dotted group separator behind the text
axb.text(2.2, -0.961, '+0.324 \u2192 \u22120.961\np = 1.0', ha='left', va='center',
         fontsize=8.0, color=COMP, linespacing=1.25,
         bbox=dict(fc='white', ec='none', pad=0.15))
axb.axhline(0, color='k', ls='--', lw=0.7)
for xx in (2.5, 4.5):
    axb.axvline(xx, color='lightgrey', ls=':', lw=0.6, zorder=1)
for xc, nm1, nm2, nm3 in [(1.5, 'HMP (IBD)', '1,627 / 130', 'subjects'),
                          (3.5, 'ShaoY_2019', '1,644 / 753', 'subjects'),
                          (5.5, 'AGP mega-block', '19,201 \u2192 15,388', 'subjects')]:
    axb.text(xc, 0.88, nm1, ha='center', va='bottom', fontsize=8.0, fontweight='bold')
    axb.text(xc, 0.70, nm2, ha='center', va='bottom', fontsize=8.0)
    axb.text(xc, 0.52, nm3, ha='center', va='bottom', fontsize=8.0)
axb.set_xlim(0.35, 6.65); axb.set_ylim(-1.15, 1.10)
axb.set_xticks(range(1, 7))
axb.set_xticklabels(['rand.*', 'grouped', 'rand.*', 'grouped', 'full*', 'dedup'],
                    fontsize=8.0, rotation=40, ha='right')
axb.set_yticks([-1, 0, 1])
axb.set_ylabel('OOF two-type gain $\\Delta$ (nats)', fontsize=FS['label'])
axb.tick_params(labelsize=FS['tick'])
axb.set_title('positive control 1: subject leakage\ncollapses the HMP (IBD) signal',
              loc='left', pad=2, fontsize=FS['label'])

# ---- d-right: ShaoY birth-cohort confound collapse (locked numbers) ----
axi = fig.add_subplot(gd[1])
sh = oof[oof.block == 'ShaoY_2019'].copy()
meta_sh = pd.read_csv(_PACK + '/data/cmd_sampleMetadata.csv',
                      usecols=['study_name', 'sample_id', 'age_category'])
meta_sh = meta_sh[meta_sh.study_name == 'ShaoY_2019']
sh = sh.merge(meta_sh[['sample_id', 'age_category']], left_on='sample', right_on='sample_id',
              how='left')
assert sh.age_category.notna().all()
x0, x1 = sh.score.quantile(0.0005) - 0.8, sh.score.quantile(0.9995) + 0.8
xs = np.linspace(x0, x1, 700)
for sub, lab, col in [(sh, f'full block (n={len(sh):,})', C['null']),
                      (sh[sh.age_category == 'newborn'],
                       f"newborns (n={(sh.age_category == 'newborn').sum():,})", COMP)]:
    kde = gaussian_kde(sub.score, bw_method=0.25)
    y = kde(xs)
    axi.plot(xs, y, color=col, lw=1.2, label=lab)
    axi.fill_between(xs, y, color=col, alpha=0.2, lw=0)
axi.text(0.585, 0.56, 'newborn stratum:\n$\u0394$ = \u22121.23, p = 1.0\n(single peak)',
         transform=axi.transAxes, fontsize=8.0, ha='left', va='top', color=COMP,
         linespacing=1.3)
axi.set_xlim(x0, x1); axi.set_yticks([])
axi.set_xlabel('out-of-fold discriminant score', fontsize=FS['label'])
axi.legend(frameon=False, loc='upper right', fontsize=fs85(FS['leg'] - 0.5), borderpad=0.1)
axi.tick_params(labelsize=FS['tick'])
axi.set_title('positive control 2: ShaoY_2019\nbirth-cohort confound', loc='left', pad=2,
              fontsize=FS['label'])
axi.spines['left'].set_visible(False)

# ---- row-wise OUTER bounding-box alignment (rows flush left & right) ----
axm.set_anchor('W')
fig.canvas.draw()
rend = fig.canvas.get_renderer()
X0, X1 = 0.07, 0.975 * FW

def side_overhangs(axq):
    px0, px1 = axq.get_position().x0 * FW, axq.get_position().x1 * FW
    Ls_, Rs_ = [], []
    for t in list(axq.get_yticklabels()) + [axq.yaxis.label]:
        if not t.get_text().strip() or not t.get_visible():
            continue
        bb = t.get_window_extent(renderer=rend)
        l, r = bb.x0 / fig.dpi, bb.x1 / fig.dpi
        cx = 0.5 * (l + r)
        if cx < px0:
            Ls_.append(l)
        elif cx > px1:
            Rs_.append(r)
    return (min(Ls_) if Ls_ else None), (max(Rs_) if Rs_ else None)

ROWS = [([axm, axh], 0.05), ([axc1, axc2, axc3], 0.0), ([axb, axi], 0.0)]
for row, extra in ROWS:
    sides = [side_overhangs(a_) for a_ in row]
    Lr = min([v for v, _ in sides if v is not None], default=None)
    Rr = max([r for _, r in sides if r is not None], default=None)
    ol = min(a_.get_position().x0 for a_ in row) * FW
    orr = max(a_.get_position().x1 for a_ in row) * FW
    left_over = (ol - Lr) if Lr is not None else 0.0
    right_over = (Rr - orr) if Rr is not None else 0.0
    nl = X0 + left_over + extra
    nr = X1 - right_over
    for a_ in row:
        p = a_.get_position()
        fx0 = (p.x0 * FW - ol) / (orr - ol)
        fx1 = (p.x1 * FW - ol) / (orr - ol)
        a_.set_position([(nl + fx0 * (nr - nl)) / FW, p.y0,
                         (fx1 - fx0) * (nr - nl) / FW, p.height])

# map: nudge left + enlarge moderately (aligns visual left edge with lower rows)
fig.canvas.draw()
pm = axm.get_position()
gap_b = axh.get_position().x0 - pm.x0
neww = min(pm.width * 1.12, gap_b - 0.10 / FW)
axm.set_position([pm.x0, pm.y0, neww, pm.height * 1.10])

# colorbar under the widened map
fig.canvas.draw()
pm = axm.get_position()
cax = fig.add_axes([pm.x0 + 0.30 * pm.width, pm.y0 - 0.035, 0.18, 0.011])
cb = fig.colorbar(sm, cax=cax, orientation='horizontal')
cb.set_ticks([2, 3, 4, 5]); cb.ax.set_xticklabels(['100', '1k', '10k', '100k'],
                                                 fontsize=fs85(FS['tick'] - 0.5))
cb.ax.set_title('samples', fontsize=fs85(FS['tick'] - 0.5), pad=2)
cb.ax.tick_params(length=2)
cb.outline.set_visible(False)

# leakage footnote (2 lines) below panel d-left, anchored after alignment
pb2 = axb.get_position()
fig.text(pb2.x0, pb2.y0 - 0.66 / FH,
         '* locked random-CV arm; grouped = GroupKFold by subject;\n'
         'grey ticks: K=1 null. Dedup n < 1,000 \u2192 descriptive only.',
         fontsize=8.0, va='top', color='#333333', linespacing=1.22)

# deferred map footnote
for anchor, fx, fy, s, kw in DEF:
    p = anchor.get_position()
    fig.text(p.x0 + fx * p.width, pm.y0 - 0.055, s, **kw)

# panel letters at the flush left column
fig.canvas.draw()
pm = axm.get_position()
xa = (X0 + 0.012 - pm.x0 * FW) / (pm.width * FW)
plab(axm, 'a', x=xa, y=1.03)
plab(axh, 'b', x=-0.24, y=1.03)
pc1 = axc1.get_position()
xc = (X0 + 0.012 - pc1.x0 * FW) / (pc1.width * FW)
plab(axc1, 'c', x=xc, y=1.05)
pb2 = axb.get_position()
xd = (X0 + 0.012 - pb2.x0 * FW) / (pb2.width * FW)
plab(axb, 'd', x=xd, y=1.05)

fig.savefig(vc.OUT7 + 'Fig2.png', dpi=300)
fig.savefig(vc.OUT7 + 'Fig2.pdf')

# ---- in-canvas QA ----
fig.canvas.draw()
rend = fig.canvas.get_renderer()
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
    print('OUT-OF-CANVAS:', v)
print(f'Fig2 v7r2 saved | canvas violations: {len(viol)} | underpowered {n_low}/655 '
      f'({100 * n_low / 655:.1f}%) | HMP {hmp_r.delta:+.3f}->{hmp_g.delta:+.3f} p=1.0 | '
      f'ShaoY newborn dT={sh_new.delta:.3f} p={sh_new.p:.1f} | pooled x{ratio:.1f}', flush=True)
