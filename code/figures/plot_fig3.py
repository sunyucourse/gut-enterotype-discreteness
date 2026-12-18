# ---------------------------------------------------------------------------
# Reproduction package for: "Single-population human gut communities are predominantly organized into finite, discrete enterotypes rather than continuous gradients"
# Accompanies the manuscript of the same title.
# Original pipeline file: plot_v7r2_fig3.py.
# Packaging changes: file/module rename, package-relative paths, this header
# and (pipeline scripts only) a raw-data guard. No numerical or statistical
# logic was modified; locked numbers are asserted inline where applicable.
# ---------------------------------------------------------------------------
# Purpose: Fig. 3: calibration dashboard (dip, Student-t, copula), technical-confounder audit, AGP/shotgun stratification.
"""Fig 3 (v7_rewrite_v2; Results 2: core statistical verdict + robustness).
a = 40-block verdict forest (locked v6/v7 code) + corrected bottom note
    (LW Gaussian p = 0.005; Student-t p <= 0.01; 200 copula replicates each)
b = unimodal-copula calibration heatmap across 2..6 states (locked v7 matrix):
    plain-language state axis (pass counts under the axis), 3 white flip stars,
    top banner 37/39 (94.9%) vs 2/39; v6 5-line note block stays DELETED
c = technical-confound audit: left = |Spearman r| strips for sequencing depth and
    other-bin share (weak); right = top-5 other-flagged blocks + PRJNA706727 (NG)
    Delta before -> after residualization/cleaning, all stay positive (locked)
d = AGP 19,201: all 55 runnable lifestyle/demographic strata stay discrete
    (p = 0.005; locked agp_strata_results.tsv)
Zero recomputation of any statistic; display-only assembly of locked values."""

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
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import matplotlib.patheffects as pe

R51 = vc.R51
adj = pd.read_csv(vc.R5 + 'block_verdicts_40_adjudicable.csv')
dip = pd.read_csv(vc.R5 + 'dip_ashman_40.csv')
tn = pd.read_csv(vc.R5 + 'tnull_verdicts_40.csv')
tech = pd.read_csv(R51 + 'tech_confounders_40.csv')
anom = pd.read_csv(R51 + 'anomaly_diagnostics_v51.csv')
cop10 = pd.read_csv(R51 + 'copulanull_sentinel_10.csv')
cmd_meta = pd.read_csv(_PACK + '/data/cmd_sampleMetadata.csv',
                       usecols=['study_name', 'country'])
DOMC = cmd_meta.groupby('study_name')['country'].agg(lambda s: s.mode().iloc[0]).to_dict()
cal = pd.read_csv(vc.V7T + 'v7_copula_all40_and_agp.csv')
cop = cal[cal.null_type == 'copula'].copy()
agpR = pd.read_csv(T + 'agp_strata_results.tsv', sep='\t')

adj['iso3'] = [iso3_from(b, blk, DOMC) for b, blk in zip(adj.base, adj.block)]
adj['region'] = adj.iso3.map(CONT)
adj = adj.merge(dip[['base', 'block', 'dip_p', 'pi_minor']], on=['base', 'block'], how='left')
assert adj.dip_p.notna().all() and (adj.p_tied <= 0.01).all() and (tn.p_rank <= 0.01).all()
DIP5 = set(adj.loc[adj.dip_p >= 0.05, 'block'])
assert len(DIP5) == 5

# ---- v7 calibration matrix (locked mapping, verbatim from the v7 figure) ----
KINCS = ['d21', 'd32', 'd43', 'd54', 'd65']
KLAB = ['K=2', 'K=3', 'K=4', 'K=5', 'K=6']
arm_rows = []
prim = cop[cop.arm_role.isin(['primary40', 'ng_clean']) & (cop.arm_id != 'hmc|PRJNA706727|NG')]
assert len(prim) == 40
for _, r in prim.iterrows():
    st = {}
    st['K=2'] = ('degenerate' if r.degenerate_null else
                 ('excess_evidence' if (r.p_d21 < 0.05 and r.excess_d21 > 0)
                  else ('null_covers' if r.excess_d21 <= 0 else 'undecidable')))
    for k, inc in [(3, 'd32'), (4, 'd43'), (5, 'd54'), (6, 'd65')]:
        p, e = r[f'p_{inc}'], r[f'excess_{inc}']
        st[f'K={k}'] = ('degenerate' if (r.degenerate_null or r[f'degen_{inc}'])
                        else ('excess_evidence' if (p < 0.05 and e > 0)
                              else ('null_covers' if e <= 0 else 'undecidable')))
    arm_rows.append({'label': r.arm_id.split('|', 1)[1], 'base': r.base, 'st': st, 'agp': False})
agp = cop[cop.arm_id == 'agp|ALL|dedup'].iloc[0]
st = {}
for k, inc in zip(range(2, 7), KINCS):
    p, e = agp[f'p_{inc}'], agp[f'excess_{inc}']
    st[f'K={k}'] = ('excess_evidence' if (p < 0.05 and e > 0)
                    else ('null_covers' if e <= 0 else 'undecidable'))
arm_rows.append({'label': 'AGP dedup (n=15,388)', 'base': 'agp', 'st': st, 'agp': True})
hmc_rows = [r for r in arm_rows if r['base'] == 'hmc']
cmd_rows = [r for r in arm_rows if r['base'] == 'cmd']
agp_rows = [r for r in arm_rows if r['base'] == 'agp']
hmc_order = {b: i for i, b in enumerate(
    adj[adj.base == 'hmc'].sort_values('gmm_delta').block.tolist())}
hmc_rows.sort(key=lambda r: hmc_order.get(r['label'].replace(
    'PRJNA706727|NG|ng_clean', 'PRJNA706727|NG'), 10**6))
ordered = hmc_rows + cmd_rows + agp_rows
n_h, n_c = len(hmc_rows), len(cmd_rows)
n_pass2 = sum(1 for r in hmc_rows + cmd_rows if r['st']['K=2'] == 'excess_evidence')
n_und2 = sum(1 for r in hmc_rows + cmd_rows if r['st']['K=2'] == 'degenerate')
n_nondeg = 40 - n_und2
union24 = sum(1 for r in hmc_rows + cmd_rows
              if any(r['st'][f'K={k}'] == 'excess_evidence' for k in (2, 3, 4)))
assert (n_pass2, n_nondeg, union24) == (31, 39, 37), (n_pass2, n_nondeg, union24)
per_k = {k: {s: 0 for s in ['excess_evidence', 'null_covers', 'undecidable', 'degenerate']}
         for k in KLAB}
for r in hmc_rows + cmd_rows:
    for k in KLAB:
        per_k[k][r['st'][k]] += 1
PASSK = [per_k[f'K={k}']['excess_evidence'] for k in (2, 3, 4, 5, 6)]
assert PASSK == [31, 19, 15, 12, 14]

# tech-audit locked values
fl = tech[tech.flagged == 'other'].copy()
assert len(fl) == 5
ng_full = cop10[cop10.block == 'PRJNA706727|NG'].iloc[0].delta_obs_locked
ng_clean = anom[anom.section == 'ng_clean'].iloc[0].delta
ret = fl.sens_delta_resid_other / fl.delta_obs_locked
assert round(100 * np.median(ret)) == 56 and round(ng_full, 3) == 1.543 and round(ng_clean, 3) == 0.128
r_other = tech.r_other.abs().values
r_depth = tech.r_depth.dropna().abs().values

# AGP strata locked values
agr = agpR[agpR.runnable == True].copy()
assert len(agr) == 55 and (agr.p_tied <= 0.005).all()

# ================= canvas =================
FW, FH = vc.W, 9.6
fig = plt.figure(figsize=(FW, FH))
def fletter(x_in, y_in, s, va='bottom'):
    fig.text(x_in / FW, y_in / FH, s, fontsize=FS['panel'], fontweight='bold', va=va)
def ftitle(x_in, y_in, s, va='bottom', **kw):
    kw.setdefault('fontsize', FS['label'])
    fig.text(x_in / FW, y_in / FH, s, va=va, **kw)

# ================= panel a: verdict forest (locked) =================
ax = fig.add_axes([0.186, 4.72 / FH, 1.20 / FW, 4.63 / FH])
ba = adj.sort_values(['base', 'gmm_delta'], ascending=[True, True]).reset_index(drop=True)
for i, r in ba.iterrows():
    ax.plot([r.null_mean, r.gmm_delta], [i, i], color='#CCCCCC', lw=0.8, zorder=1)
ax.scatter(ba.null_mean, np.arange(len(ba)), s=9, color=C['null'], zorder=2)
for base, colb in [('hmc', C['hmc']), ('cmd', C['cmd'])]:
    sub = ba[ba.base == base]
    ax.scatter(sub.gmm_delta, [ba.index.get_loc(i) for i in sub.index], s=15, color=colb,
               edgecolor='k', linewidth=0.3, zorder=3)
ns = ba[ba.block.isin(DIP5)]
ax.scatter(ns.gmm_delta, [ba.index.get_loc(i) for i in ns.index], marker='*', s=58,
           facecolor='none', edgecolor=C['continuous'], lw=0.9, zorder=4)
ax.axvline(0, color='k', ls=':', lw=0.7)
ax.set_yticks(np.arange(len(ba)))
ax.set_yticklabels([short(r.block).replace('(unknown)', '(unk.)') for _, r in ba.iterrows()],
                   fontsize=8.0)
ax.set_ylim(-0.7, len(ba) - 0.3)
ax.set_xlim(-0.35, 1.9)
ax.set_xticks([0, 0.5, 1.0, 1.5])
ax.set_xlabel('two-type gain $\\Delta$ (nats)', labelpad=2)
ax.tick_params(labelsize=FS['tick'])
fletter(0.04, 9.42, 'a')

for k, (vals, cmap, (v0, v1)) in enumerate(
        [(np.log10(ba.n.values), 'Blues', (2.8, 4.4)),
         (ba.pi_minor.values * 100, 'Oranges', (0, 50))]):
    axs = fig.add_axes([(2.56 + 0.15 * k) / FW, 4.72 / FH, 0.11 / FW, 4.63 / FH])
    vv = np.clip((vals - v0) / (v1 - v0), 0, 1)
    axs.imshow(vv.reshape(-1, 1), aspect='auto', cmap=cmap, vmin=0, vmax=1,
               extent=[0, 1, -0.5, len(ba) - 0.5])
    axs.set_xticks([]); axs.set_yticks([])
    axs.set_ylim(-0.7, len(ba) - 0.3)
axr = fig.add_axes([2.86 / FW, 4.72 / FH, 0.11 / FW, 4.63 / FH])
for i, c in enumerate(ba.region.map(CONT_COL).fillna('#BBBBBB').values):
    axr.add_patch(plt.Rectangle((0, i - 0.5), 1, 1, color=c, lw=0))
axr.set_xlim(0, 1); axr.set_ylim(-0.7, len(ba) - 0.3)
axr.set_xticks([]); axr.set_yticks([])

cax1 = fig.add_axes([1.56 / FW, 4.06 / FH, 0.72 / FW, 0.05 / FH])
cb1 = fig.colorbar(plt.cm.ScalarMappable(cmap='Blues', norm=plt.Normalize(2.8, 4.4)),
                   cax=cax1, orientation='horizontal')
cb1.set_ticks([3, 4]); cb1.ax.set_xticklabels(['1k', '10k'], fontsize=8.0)
cb1.ax.set_title('log n', fontsize=8.0, pad=1.5, loc='left')
cb1.outline.set_visible(False); cb1.ax.tick_params(labelsize=8.0, length=1.5, pad=1)
cax2 = fig.add_axes([2.36 / FW, 4.06 / FH, 0.72 / FW, 0.05 / FH])
cb2 = fig.colorbar(plt.cm.ScalarMappable(cmap='Oranges', norm=plt.Normalize(0, 50)),
                   cax=cax2, orientation='horizontal')
cb2.set_ticks([0, 25, 50]); cb2.ax.set_xticklabels(['0', '25', '50'], fontsize=8.0)
cb2.ax.set_title('minor %', fontsize=8.0, pad=1.5, loc='left')
cb2.outline.set_visible(False); cb2.ax.tick_params(labelsize=8.0, length=1.5, pad=1)

h_main = [Line2D([0], [0], marker='o', ls='', color=C['null'], markersize=4.5,
                 label='one-state null (mean of 200)'),
          Line2D([0], [0], marker='o', ls='', color=C['hmc'], markeredgecolor='k',
                 markersize=5, label='16S genus (HMC)'),
          Line2D([0], [0], marker='o', ls='', color=C['cmd'], markeredgecolor='k',
                 markersize=5, label='shotgun species (cMD)'),
          Line2D([0], [0], marker='*', ls='', markerfacecolor='none',
                 markeredgecolor=C['continuous'], markersize=8,
                 label='dip p \u2265 0.05 (5 blocks)')]
fig.legend(handles=h_main, frameon=False, loc='upper left', bbox_to_anchor=(0.186, 0.396),
           ncol=2, fontsize=8.0, borderpad=0.1, labelspacing=0.35,
           handletextpad=0.25, columnspacing=0.7)
h_reg = [Patch(facecolor=cc, label=rr) for rr, cc in CONT_COL.items() if rr in set(ba.region.dropna())]
if ba.region.isna().any():
    h_reg.append(Patch(facecolor='#BBBBBB', label='unassigned'))
fig.legend(handles=h_reg, frameon=False, loc='upper left', bbox_to_anchor=(0.186, 0.352),
           ncol=3, fontsize=8.0, borderpad=0.1, labelspacing=0.3,
           handletextpad=0.3, columnspacing=0.55, title='region', title_fontsize=8.0)
# corrected bottom note (was: mis-stated Student-t p = 0.005)
# placed in the empty band right of the panel-a legend column (was overlapping region legend)
fig.text(4.60 / FW, 4.16 / FH,
         'all 40 cohorts pass LW Gaussian (p = 0.005)\n'
         'and Student-t (p \u2264 0.01) nulls',
         fontsize=7.5, va='top', ha='left', color='#333333', linespacing=1.35)

# ================= panel b: copula calibration heatmap (locked matrix) =================
fletter(3.72, 9.42, 'b')
ftitle(3.90, 9.42, 'unimodal-copula calibration across model order')
fig.text(4.35 / FW, 9.00 / FH, '37/39 (94.9%) discrete at 2–4 states;\nonly 2/39 continuous',
         fontsize=8.5, va='bottom', color='#1F4E79', fontweight='bold', linespacing=1.3)
PCX, PCY, PCW, PCH = 4.42, 6.95, 1.30, 1.75
axm = fig.add_axes([PCX / FW, PCY / FH, PCW / FW, PCH / FH])
n_rows = len(ordered)
for ri, r in enumerate(ordered):
    for ki, k in enumerate(KLAB):
        stc = vc.ST_COL[r['st'][k]]
        axm.add_patch(plt.Rectangle((ki, n_rows - 1 - ri), 0.94, 0.92,
                                    facecolor=stc, edgecolor='white', lw=0.6))
        if r['st'][k] == 'degenerate':
            axm.plot([ki + 0.12, ki + 0.82], [n_rows - 1 - ri + 0.12, n_rows - 1 - ri + 0.80],
                     color='#666666', lw=0.7)
FLIP = {('AsnicarF_2021', 'K=3'), ('LifeLinesDeep_2016', 'K=3'), ('MetaCardis_2020_a', 'K=4')}
name2ri = {r['label']: ri for ri, r in enumerate(ordered)}
for (nm, kk) in FLIP:
    ri = name2ri[nm]
    ki = KLAB.index(kk)
    axm.scatter([ki + 0.47], [n_rows - 1 - ri + 0.46], marker='*', s=46, color='white',
                path_effects=[pe.withStroke(linewidth=0.8, foreground='k')], zorder=5)
axm.set_xlim(-0.05, len(KLAB))
axm.set_ylim(-0.05, n_rows)
axm.set_xticks([i + 0.47 for i in range(len(KLAB))])
# plain-language axis: state numbers as ticks; pass counts printed under the axis
axm.set_xticklabels([k[-1] for k in KLAB], fontsize=8.5)
axm.set_xlabel('model order (states)\npass count of 39:  ' + ' · '.join(str(v) for v in PASSK),
               fontsize=8.5, labelpad=2)
axm.set_yticks([])
for sp in axm.spines.values():
    sp.set_visible(False)
axm.tick_params(length=0)

def ycen(ri0, ri1):
    return ((n_rows - 1 - ri0) + (n_rows - 1 - ri1)) / 2 + 0.46
axm.text(-0.30, ycen(0, n_h - 1), '16S genus\ncohorts (35)', ha='right', va='center',
         fontsize=8.0, fontweight='bold', transform=axm.transData)
axm.text(-0.30, ycen(n_h, n_h + n_c - 1), 'shotgun\nspecies (5)', ha='right', va='center',
         fontsize=8.0, fontweight='bold', transform=axm.transData)
axm.text(-0.30, ycen(n_h + n_c, n_h + n_c) - 1.15, 'AGP', ha='right', va='center',
         fontsize=8.0, fontweight='bold', transform=axm.transData)

leg_items = [Patch(facecolor=vc.ST_COL['excess_evidence'], label='beyond the null\n(p < 0.05)'),
             Patch(facecolor=vc.ST_COL['null_covers'], label='null covers\nthe gain'),
             Patch(facecolor=vc.ST_COL['undecidable'], label='grey zone\n(undecidable)'),
             Patch(facecolor='white', edgecolor='#666666', label='degenerate\nnull')]
axl_c = fig.add_axes([5.90 / FW, 7.05 / FH, 0.95 / FW, 1.55 / FH])
axl_c.axis('off')
axl_c.legend(handles=leg_items, frameon=False, loc='upper left', bbox_to_anchor=(-0.05, 1.02),
             fontsize=7.8, borderpad=0.1, labelspacing=0.55, handletextpad=0.6, handlelength=1.0)

# ================= panel c: technical-confound audit (locked) =================
fletter(3.72, 6.08, 'c')
ftitle(3.90, 6.08, 'technical-confound audit')
axl = fig.add_axes([4.30 / FW, 4.55 / FH, 0.92 / FW, 1.30 / FH])   # gap to right panel widened (xlabels were near-touching)
rng = np.random.default_rng(7)
for y, v in [(1, r_other), (0, r_depth)]:
    axl.scatter(v, y + rng.uniform(-0.13, 0.13, len(v)), s=7, color='#0072B2', alpha=0.45, lw=0)
    axl.plot([np.median(v)] * 2, [y - 0.26, y + 0.26], color='k', lw=1.6)
axl.set_yticks([1, 0])
axl.set_yticklabels(['other-bin share (n=40)\nmed |r| = %.3f' % np.median(r_other),
                     'sequencing depth (n=25)\nmed |r| = %.3f' % np.median(r_depth)], fontsize=8.0)
axl.set_xlabel('|Spearman r| with OOF score', fontsize=8.5, labelpad=2)
axl.set_xlim(-0.03, 0.80); axl.set_ylim(-0.55, 1.55)
axl.tick_params(labelsize=FS['tick'] - 1)

axr2 = fig.add_axes([5.62 / FW, 4.55 / FH, 1.43 / FW, 1.30 / FH])   # gap to left panel widened (xlabels were near-touching)
pairs = [(short(b), d0, d1) for b, d0, d1 in
         zip(fl.block, fl.delta_obs_locked, fl.sens_delta_resid_other)]
pairs.append(('PRJNA706727 (NG)', ng_full, ng_clean))
for i, (lab, d0, d1) in enumerate(pairs):
    y = len(pairs) - 1 - i
    axr2.plot([d0, d1], [y, y], color='#CCCCCC', lw=0.9, zorder=1)
    axr2.scatter([d0], [y], s=19, color='#333333', zorder=2)
    axr2.scatter([d1], [y], s=21, color='#009E73', zorder=3)
    axr2.text((d0 + d1) / 2, y + 0.30, lab, ha='center', va='bottom', fontsize=7.5)
axr2.axvline(0, color='k', ls=':', lw=0.6)
axr2.set_yticks([])
axr2.set_xticks([0, 0.5, 1.0, 1.5])
axr2.set_xlabel('$\\Delta$ before \u2192 after (nats)', fontsize=8.5, labelpad=2)
axr2.set_xlim(-0.25, 1.95)
axr2.set_ylim(-1.35, len(pairs) - 1 + 0.75)
# note moved out of the axes (was overlapping the PRJNA706727 row); sits under panel c xlabels
fig.text(4.60 / FW, 3.74 / FH,
         'green: residualized / cleaned $\\Delta$ — all > 0\n'
         f'top-5 flagged keep median {100 * np.median(ret):.0f}% of $\\Delta$;\n'
         f'NG cleaned: {ng_full:.3f} $\\rightarrow$ {ng_clean:.3f} nats, p = 0.005',
         fontsize=7.5, va='top', ha='left', color='#333333', linespacing=1.35)
axr2.tick_params(labelsize=FS['tick'] - 1)
axr2.spines['left'].set_visible(False)

# ================= panel d: AGP 55 strata (locked) =================
fletter(0.04, 2.72, 'd')
ftitle(0.22, 2.72, 'all 55 AGP lifestyle / demographic strata stay discrete (p = 0.005)',
       fontsize=FS['label'] - 0.5)
handles = [Line2D([0], [0], marker='o', color='none', markerfacecolor=C['null'], markersize=4.5,
                  label='one-state null mean'),
           Line2D([0], [0], marker='o', color='none', markerfacecolor=C['hmc'], markeredgecolor='k',
                  markersize=5, label='stratum'),
           Line2D([0], [0], marker='D', color='none', markerfacecolor='black', markersize=5,
                  label='full block (n=19,201)')]
fig.legend(handles=handles, frameon=False, loc='lower left',
           bbox_to_anchor=(0.186, 0.260), ncol=3, borderpad=0.1, labelspacing=0.3,
           handletextpad=0.25, columnspacing=0.8, fontsize=8.0)
axd = fig.add_axes([1.86 / FW, 0.46 / FH, 4.94 / FW, 1.86 / FH])
axis_order = ['ALL'] + agr[agr.axis != 'ALL'].groupby('axis')['gmm_delta'].median().sort_values(ascending=False).index.tolist()
ypos = {a: i for i, a in enumerate(axis_order[::-1])}
for a in axis_order:
    sub = agr[agr.axis == a]; y = ypos[a]
    for _, r in sub.iterrows():
        axd.plot([r.null_mean, r.gmm_delta], [y, y], color='#CCCCCC', lw=0.7, zorder=1)
    axd.scatter(sub.null_mean, [y] * len(sub), s=10, color=C['null'], zorder=2)
    axd.scatter(sub.gmm_delta, [y] * len(sub), s=16,
                color='black' if a == 'ALL' else C['hmc'],
                marker='D' if a == 'ALL' else 'o', edgecolor='none' if a == 'ALL' else 'k',
                linewidth=0.3, zorder=3)
axd.axvline(0, color='k', ls=':', lw=0.7)
axd.set_yticks(list(ypos.values()))
axd.set_yticklabels([f"{a} ({(agr.axis == a).sum()})" for a in axis_order[::-1]],
                    fontsize=7.5)
axd.set_xlabel('two-type gain $\\Delta$ (nats)', labelpad=2)
axd.set_xlim(-0.06, max(0.45, agr.gmm_delta.max() + 0.12))
axd.tick_params(labelsize=FS['tick'])

fig.savefig(vc.OUT7 + 'Fig3.png', dpi=300)
fig.savefig(vc.OUT7 + 'Fig3.pdf')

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
print(f'Fig3 v7r2 saved | canvas violations: {len(viol)} | K2 {n_pass2}/{n_nondeg} | '
      f'union 2-4 {union24}/{n_nondeg} | per-state ' + ' '.join(map(str, PASSK)) +
      f' | ret {100 * np.median(ret):.0f}% | NG {ng_full:.3f}->{ng_clean:.3f} | '
      f'AGP strata {len(agr)}', flush=True)
