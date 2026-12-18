# ---------------------------------------------------------------------------
# Reproduction package for: "Single-population human gut communities are predominantly organized into finite, discrete enterotypes rather than continuous gradients"
# Accompanies the manuscript of the same title.
# Original pipeline file: v5common.py.
# Packaging changes: file/module rename, package-relative paths, this header
# and (pipeline scripts only) a raw-data guard. No numerical or statistical
# logic was modified; locked numbers are asserted inline where applicable.
# ---------------------------------------------------------------------------
# Purpose: Figure base: journal typography (Liberation Sans), colorblind-safe palette, locked-table loaders, country-to-continent map.
"""v5 figure system: Nature Microbiology style + shared data loaders.
User-specified style (overrides house style): Liberation Sans (metrically
Arial-equivalent; no licensed Arial/Helvetica on system), axis labels 8.5 pt,
tick labels 7.5 pt, panel letters 11 pt bold lowercase top-left, colorblind-safe
unified palette, 300 DPI PNG + vector PDF (fonttype 42), zero embedded figure
numbers inside canvases."""

import os as _os
_PACK = _os.environ.get("ET_C1_REPRO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))
_RAW = _os.environ.get("ET_C1_RAW", _os.path.join(_PACK, "raw_data"))
_WORK = _os.environ.get("ET_C1_WORK", _os.path.join(_PACK, "pipeline_output"))
_OUTDIR = _os.environ.get("ET_C1_REPRO_OUT", _os.path.join(_PACK, "repro_output"))
import os, glob
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.font_manager as _fm
for _f in glob.glob('/usr/share/fonts/truetype/liberation/LiberationSans-*.ttf'):
    _fm.fontManager.addfont(_f)
import matplotlib.pyplot as plt

FS = {'label': 8.5, 'tick': 7.5, 'leg': 7.5, 'panel': 11}
C = {'hmc': '#0072B2', 'cmd': '#E69F00', 'discrete': '#0072B2',
     'continuous': '#D55E00', 'tier2': '#009E73', 'null': '#999999'}
CB5 = ['#0072B2', '#E69F00', '#009E73', '#CC79A7', '#56B4E9']  # Okabe-Ito

T = _PACK + '/data/locked/core/'
VP = _PACK + '/data/locked/panels/'
BP = _PACK + '/data/locked/audits/'
FIGOUT = _OUTDIR + '/'


def use():
    matplotlib.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Liberation Sans', 'DejaVu Sans'],
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
        'axes.titlesize': FS['label'], 'axes.labelsize': FS['label'],
        'xtick.labelsize': FS['tick'], 'ytick.labelsize': FS['tick'],
        'legend.fontsize': FS['leg'], 'axes.linewidth': 0.6,
        'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
        'xtick.major.size': 2.2, 'ytick.major.size': 2.2,
        'lines.linewidth': 1.0, 'savefig.dpi': 300,
        'axes.spines.top': False, 'axes.spines.right': False,
    })


def plab(ax, letter, x=-0.10, y=1.06):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=FS['panel'],
            fontweight='bold', va='top', ha='left')


def save(fig, name):
    os.makedirs(FIGOUT, exist_ok=True)
    fig.savefig(FIGOUT + name + '.png', dpi=300)
    fig.savefig(FIGOUT + name + '.pdf')
    plt.close(fig)
    print(name, 'saved', flush=True)


def ital(ax, axis='y'):
    labs = ax.get_yticklabels() if axis == 'y' else ax.get_xticklabels()
    for t in labs:
        t.set_fontstyle('italic')


def load_all():
    d = {}
    d['bv'] = pd.read_csv(T + 'block_verdicts.tsv', sep='\t')
    d['adj'] = d['bv'][d['bv'].adjudicable == True].copy()
    d['adj']['d_star'] = d['adj'].gmm_delta - d['adj'].null_mean
    d['ann'] = pd.read_csv(VP + 'fig2a_block_annotations.tsv', sep='\t')
    d['oof'] = pd.read_csv(BP + 'oof/oof_scores_40.tsv', sep='\t')  # superset of fig1c (identical)
    d['drv_long'] = pd.read_csv(VP + 'fig2b_drivers_long.tsv', sep='\t')
    d['pool_pca'] = pd.read_csv(VP + 'fig1b_pooled_pca.tsv', sep='\t')
    d['agp_sc'] = pd.read_csv(VP + 'fig3a_agp_scores.tsv', sep='\t')
    d['agpR'] = pd.read_csv(T + 'agp_strata_results.tsv', sep='\t')
    d['t2'] = pd.read_csv(T + 'tier2_verdicts.tsv', sep='\t')
    d['t2']['d_star'] = d['t2'].gmm_delta - d['t2'].null_mean
    d['pdemo'] = pd.read_csv(T + 'pooling_demo.tsv', sep='\t')
    d['disc'] = pd.read_csv(T + 'exploratory_discovery.tsv', sep='\t')
    d['vald'] = pd.read_csv(T + 'exploratory_validation.tsv', sep='\t')
    d['dvp'] = pd.read_csv(T + 'dwell_vp_sample_states.tsv', sep='\t')
    d['dagp'] = pd.read_csv(T + 'dwell_agp_sample_states.tsv', sep='\t')
    d['roll'] = pd.read_csv(VP + 'fig1a_country_rollup.tsv', sep='\t')
    return d


CONT = {'USA': 'N. America', 'CAN': 'N. America', 'MEX': 'N. America',
        'GBR': 'Europe', 'DEU': 'Europe', 'FRA': 'Europe', 'ESP': 'Europe', 'ITA': 'Europe',
        'NLD': 'Europe', 'DNK': 'Europe', 'SWE': 'Europe', 'BEL': 'Europe', 'AUT': 'Europe',
        'FIN': 'Europe', 'RUS': 'Europe', 'EST': 'Europe', 'CHE': 'Europe', 'IRL': 'Europe',
        'PRT': 'Europe', 'NOR': 'Europe', 'POL': 'Europe', 'CHN': 'Asia', 'JPN': 'Asia',
        'IND': 'Asia', 'BGD': 'Asia', 'KOR': 'Asia', 'ISR': 'Asia', 'KAZ': 'Asia',
        'SGP': 'Asia', 'TWN': 'Asia', 'THA': 'Asia', 'VNM': 'Asia', 'MYS': 'Asia',
        'IDN': 'Asia', 'PHL': 'Asia', 'AUS': 'Oceania', 'NZL': 'Oceania', 'FJI': 'Oceania',
        'ZAF': 'Africa', 'MAR': 'Africa', 'GHA': 'Africa', 'ETH': 'Africa', 'TZA': 'Africa',
        'NGA': 'Africa', 'KEN': 'Africa', 'UGA': 'Africa', 'SEN': 'Africa', 'CIV': 'Africa',
        'CMR': 'Africa', 'EGY': 'Africa', 'PAK': 'Asia', 'LKA': 'Asia', 'ARE': 'Asia',
        'SAU': 'Asia', 'IRN': 'Asia', 'TUR': 'Asia', 'GRC': 'Europe', 'UKR': 'Europe',
        'HUN': 'Europe', 'CZE': 'Europe', 'ROU': 'Europe', 'BGR': 'Europe', 'HRV': 'Europe',
        'SRB': 'Europe', 'LTU': 'Europe', 'LVA': 'Europe', 'SVK': 'Europe', 'SVN': 'Europe',
        'MUS': 'Africa', 'DZA': 'Africa', 'TUN': 'Africa', 'LUX': 'Europe', 'ISL': 'Europe',
        'MLT': 'Europe', 'CYP': 'Asia', 'GEO': 'Asia', 'ARM': 'Asia', 'MNG': 'Asia',
        'NPL': 'Asia', 'MMR': 'Asia', 'KHM': 'Asia', 'LAO': 'Asia', 'BRN': 'Asia',
        'JOR': 'Asia', 'LBN': 'Asia', 'URY': 'S. America', 'ECU': 'S. America',
        'BOL': 'S. America', 'PRY': 'S. America', 'VEN': 'S. America', 'GTM': 'N. America',
        'CUB': 'N. America', 'DOM': 'N. America', 'PAN': 'N. America', 'CRI': 'N. America',
        'JAM': 'N. America', 'PRI': 'N. America', 'BRA': 'S. America', 'PER': 'S. America',
        'CHL': 'S. America', 'COL': 'S. America', 'ARG': 'S. America', 'HKG': 'Asia',
        'MLI': 'Africa', 'MWI': 'Africa', 'MOZ': 'Africa', 'BFA': 'Africa', 'GTM2': 'N. America',
        'MDG': 'Africa', 'GIN': 'Africa', 'CAF': 'Africa', 'SDN': 'Africa', 'GMB': 'Africa',
        'ECU2': 'S. America', 'GRC2': 'Europe'}
CONT_COL = {'Europe': '#0072B2', 'Asia': '#E69F00', 'N. America': '#009E73',
            'Oceania': '#CC79A7', 'Africa': '#F0E442', 'S. America': '#56B4E9'}


def iso3_from(base, block, domc):
    if base == 'hmc':
        c2 = block.split('|')[1] if '|' in block else None
        try:
            import pycountry
            c = pycountry.countries.get(alpha_2=c2)
            return c.alpha_3 if c and c2 != 'unknown' else None
        except Exception:
            return None
    return domc.get(block)


def short(blk):
    return (blk.split('|')[0] + ' (' + blk.split('|')[1] + ')') if '|' in blk else blk
