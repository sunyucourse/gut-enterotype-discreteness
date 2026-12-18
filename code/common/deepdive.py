# ---------------------------------------------------------------------------
# Reproduction package for: "Single-population human gut communities are predominantly organized into finite, discrete enterotypes rather than continuous gradients"
# Accompanies the manuscript of the same title.
# Original pipeline file: v7common.py.
# Packaging changes: file/module rename, package-relative paths, this header
# and (pipeline scripts only) a raw-data guard. No numerical or statistical
# logic was modified; locked numbers are asserted inline where applicable.
# ---------------------------------------------------------------------------
# Purpose: Shared machinery for the multi-order calibration deep dive: OOF log-likelihood at arbitrary K, multi-K null replicates, arm registry, biological features.
"""ET-C1 v7 deep dive: shared engine.
Locked machinery imported VERBATIM via bp_common/bp_copula (same seeds, same recipes).
v7 additions:
  - oof_ll(): locked 5-fold tied-GMM OOF log-lik generalized to arbitrary K list
      (identical folds: kfold_indices(n, unit_seed(seed_base,'folds'));
       identical per-K fit: gmm_fit(Z[tr], K, seed_base) -> unit_seed(seed_base,'gmm',K)).
      With Ks=(1,2) this is bit-identical to e1.block_deltas_tied.
  - lw_null_rep_multiK / copula_null_rep_multiK: null reps returning OOF ll for K list,
      replicating e1.null_rep_tied / bc.copula_rep call-for-call at Ks=(1,2).
  - arm registry: 40 adjudicable blocks + ng_clean (v5.1 spike mask) + AGP full dedup (15,388).
  - biological features for task 3 (richness, shannon, bact2, pb_ratio, butyrate ET-3).
New seed tags: 'v7_ksweep' (task 1 nulls), 'v7_copula40' (AGP full arm), 'v7_k_biology' (reserved).
Nothing locked is touched.
"""

import os as _os
_PACK = _os.environ.get("ET_C1_REPRO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))
_RAW = _os.environ.get("ET_C1_RAW", _os.path.join(_PACK, "raw_data"))
_WORK = _os.environ.get("ET_C1_WORK", _os.path.join(_PACK, "pipeline_output"))
_OUTDIR = _os.environ.get("ET_C1_REPRO_OUT", _os.path.join(_PACK, "repro_output"))
import sys, os, json, time, warnings
import numpy as np
import pandas as pd
import blocks as bp
import copula as bc

e1 = bp.e1
BASE_SEED = bp.BASE_SEED
ET = bp.ET
BP = bp.BP
V7 = _WORK + '/v7'
V7R = _WORK + '/deep_dive'
os.makedirs(V7, exist_ok=True)
os.makedirs(V7R, exist_ok=True)
os.makedirs(f'{V7R}/tables', exist_ok=True)

warnings.filterwarnings('ignore')


# ---------------- arm registry ----------------
def adjudicable40():
    """The locked 40 adjudicable blocks (35 HMC + 5 cMD), ordered as in the locked table."""
    v = pd.read_csv(f'{bp.TAB}/block_verdicts.tsv', sep='\t')
    adj = v[v['adjudicable'] == True].copy().reset_index(drop=True)
    return adj


def load_arm(arm):
    """arm: ('hmc'|'cmd', block) | ('hmc','PRJNA706727|NG','ng_clean') | ('agp','ALL','dedup').
    Returns dict(C, other, sids, base, block, arm_id, sb, n, d).
    sb = the locked seed_base for that arm (locked folds derive from it)."""
    if len(arm) == 2:
        base, block = arm
        C, other, sids = bp.load_block(base, block)
        sb = bp.sb_of(base, block)
        arm_id = f'{base}|{block}'
    elif arm == ('hmc', 'PRJNA706727|NG', 'ng_clean'):
        base, block = 'hmc', 'PRJNA706727|NG'
        C0, other0, sids0 = bp.load_block(base, block)
        oof = pd.read_csv(f'{BP}/oof/oof_scores_40.tsv', sep='\t')
        sc = oof[(oof.base == base) & (oof.block == block)].set_index('sample')['score']
        sc = sc.reindex(np.asarray(sids0))
        spike = (sc < -100).to_numpy()
        assert int(spike.sum()) == 333, f'spike mask {spike.sum()} != locked 333'
        keep = ~spike
        C, other, sids = C0[keep], other0[keep], sids0[keep]
        assert len(C) == 1334
        sb = e1.unit_seed(BASE_SEED, 'C1', 'ng_clean', base, block)
        arm_id = 'hmc|PRJNA706727|NG|ng_clean'
    elif arm == ('agp', 'ALL', 'dedup'):
        base, block = 'hmc', 'AGP_ALL_dedup'
        d = np.load(f'{ET}/agp_counts.npz', allow_pickle=True)
        A, other0, sids0 = d['counts'].astype(np.int64), d['other'].astype(np.float64), d['sids']
        meta = pd.read_parquet(f'{ET}/agp_arm_samples.parquet',
                               columns=['sid', 'host_subject_id', 'collection_timestamp'])
        smeta = meta.set_index('sid')
        subj = smeta.loc[sids0, 'host_subject_id'].to_numpy()
        ts = smeta.loc[sids0, 'collection_timestamp'].to_numpy()
        df = pd.DataFrame({'idx': np.arange(len(sids0)), 'subj': subj, 'ts': ts, 'sid': sids0})
        df = df.sort_values(['ts', 'sid'], na_position='last')
        keep = np.sort(df.drop_duplicates('subj')['idx'].to_numpy())
        assert len(keep) == 15388, f'AGP dedup {len(keep)} != 15,388'
        C, other, sids = A[keep], other0[keep], sids0[keep]
        sb = e1.unit_seed(BASE_SEED, 'C1', 'agp', 'ALL', 'mega_block_dedup')
        arm_id = 'agp|ALL|dedup'
    else:
        raise ValueError(f'unknown arm {arm}')
    return {'C': np.asarray(C, dtype=np.int64), 'other': np.asarray(other, dtype=np.float64),
            'sids': np.asarray(sids), 'base': base, 'block': block, 'arm_id': arm_id,
            'sb': sb, 'n': int(C.shape[0]), 'd': int(C.shape[1])}


def all_arms(include_ng_clean=True, include_agp=False):
    adj = adjudicable40()
    arms = [(r['base'], r['block']) for _, r in adj.iterrows()]
    if include_ng_clean:
        arms.append(('hmc', 'PRJNA706727|NG', 'ng_clean'))
    if include_agp:
        arms.append(('agp', 'ALL', 'dedup'))
    return arms


# ---------------- locked OOF engine, generalized K ----------------
def oof_ll(Z, seed_base, Ks):
    """Per-sample 5-fold OOF log-lik for each K (locked folds + locked per-K gmm seeds)."""
    n = Z.shape[0]
    folds = e1.kfold_indices(n, e1.unit_seed(seed_base, 'folds'))
    allidx = np.arange(n)
    ll = {K: np.zeros(n) for K in Ks}
    for te in folds:
        tr = np.setdiff1d(allidx, te)
        for K in Ks:
            g = e1.gmm_fit(Z[tr], K, seed_base)
            ll[K][te] = g.score_samples(Z[te])
    return ll


def ll_to_row(ll):
    """Mean ll per K + increments d_{K,K-1}."""
    Ks = sorted(ll)
    out = {f'll{K}': float(ll[K].mean()) for K in Ks}
    for a, b in zip(Ks[:-1], Ks[1:]):
        out[f'd{b}{a}'] = out[f'll{b}'] - out[f'll{a}']
    return out


def obs_sweep(A, Ks):
    ll = oof_ll(e1.clr_coords(A['C']), A['sb'], Ks)
    return ll_to_row(ll)


def lw_null_rep_multiK(npar, n, seed, Ks):
    """One LW Gaussian null replicate, multi-K. Bit-identical to e1.null_rep_tied at Ks=(1,2)."""
    rng = np.random.default_rng(seed)
    Cs, _ = e1.synth_counts(rng, n, npar['mu0'], npar['v1'], npar['s1'], npar['Sigma'],
                            0.0, 0.5, npar['other_share'], npar['depth'])
    Z = e1.clr_coords(Cs)
    return ll_to_row(oof_ll(Z, seed, Ks))


def copula_null_rep_multiK(par, n, seed, Ks):
    """One copula null replicate, multi-K. Bit-identical to bc.copula_rep at Ks=(1,2)."""
    rng = np.random.default_rng(seed)
    Z = bc.synth_clr_copula(rng, n, par)
    return ll_to_row(oof_ll(Z, seed, Ks))


def v7_seed(tag, nulltype, arm_id, rep):
    return e1.unit_seed(BASE_SEED, tag, nulltype, arm_id, rep)


# ---------------- biological features (task 3) ----------------
HMC_GNAVUS = '[Ruminococcus] gnavus group'
CMD_BACT2_POS = ['s__Ruminococcus_gnavus', 's__Eggerthella_lenta', 's__Flavonifractor_plautii']
CMD_BACT2_NEG = ['s__Oscillibacter_sp_57_20', 's__Oscillibacter_sp_CAG_241',
                 's__Eubacterium_hallii', 's__Faecalibacterium_prausnitzii']
CMD_PREV = ['s__Prevotella_copri', 's__Prevotella_stercorea', 's__Prevotella_sp_CAG_279']
# ET-3 butyrate-core feature (v7 new; locked definition):
#   HMC genera: Faecalibacterium, Oscillibacter, Ruminococcus (all present in frozen 102)
#   cMD species: F. prausnitzii + Oscillibacter (2) + Ruminococcus (6) = 9 species
HMC_BUTYR = ['Faecalibacterium', 'Oscillibacter', 'Ruminococcus']
CMD_BUTYR = ['s__Faecalibacterium_prausnitzii',
             's__Oscillibacter_sp_57_20', 's__Oscillibacter_sp_CAG_241',
             's__Ruminococcus_torques', 's__Ruminococcus_bromii', 's__Ruminococcus_bicirculans',
             's__Ruminococcus_gnavus', 's__Ruminococcus_lactaris', 's__Ruminococcus_callidus']


def shannon(C):
    P = C / C.sum(axis=1, keepdims=True)
    with np.errstate(divide='ignore', invalid='ignore'):
        pl = np.where(P > 0, P * np.log(P), 0.0)
    return -pl.sum(axis=1)


def bio_features(C, base):
    """5 biological axes per sample (locked v5 formulas for bact2/pb_ratio; v7 butyrate)."""
    feats = bp.FEAT[base]
    Z = e1.clr_coords(C.astype(np.float64))
    fidx = {f: i for i, f in enumerate(feats)}
    if base == 'hmc':
        bact2 = (Z[:, fidx[HMC_GNAVUS]]
                 - 0.5 * (Z[:, fidx['Oscillibacter']] + Z[:, fidx['Faecalibacterium']]))
        ratio = Z[:, fidx['Segatella']] - Z[:, fidx['Bacteroides']]
        butyr = Z[:, [fidx[g] for g in HMC_BUTYR]].mean(axis=1)
    else:
        bact2 = (Z[:, [fidx[t] for t in CMD_BACT2_POS]].mean(axis=1)
                 - Z[:, [fidx[t] for t in CMD_BACT2_NEG]].mean(axis=1))
        prev = [fidx[t] for t in CMD_PREV]
        bact = [fidx[t] for t in feats if t.startswith('s__Bacteroides_')]
        ratio = (np.log(C[:, prev].sum(axis=1) + 0.5)
                 - np.log(C[:, bact].sum(axis=1) + 0.5))
        butyr = Z[:, [fidx[t] for t in CMD_BUTYR]].mean(axis=1)
    return {'richness': (C > 0).sum(axis=1).astype(float),
            'shannon': shannon(C.astype(np.float64)),
            'bact2': bact2, 'pb_ratio': ratio, 'butyrate_et3': butyr}


# ---------------- task 2b predictor definitions (LOCKED before any result) ----------------
# birth/longitudinal flag: metadata-evidence rule, three-state (1 / 0 / NaN=not evaluable).
# HMC: fraction of the study's D0 samples.parquet rows whose raw text fields match
#   infant|newborn|neonat|birth|gestational >= 0.5 -> 1; < 0.5 -> 0; no D0 rows -> NaN.
#   'child'-only studies (PRJEB29433, PRJEB5482) are coded 0 in the primary coding and
#   1 in the pre-registered 'developmental-cohort' sensitivity coding.
# cMD: from cmd_sampleMetadata.csv: subject duplication >= 0.2 or newborn fraction >= 0.2 -> 1.
BIRTH_LONG = {  # study-level, evidence-locked 2026-12-07 before any v7 null was run
    'PRJEB38948': (1, 'infant+mother kw 1.000'), 'PRJNA417357': (1, 'COPSAC infant kw 1.000'),
    'PRJNA576314': (1, 'infant kw 1.000'), 'PRJNA657821': (1, 'infant kw 1.000'),
    'PRJNA605031': (1, 'infant+birth kw 0.991'),
    'PRJEB29433': (0, 'child-only kw 1.000 (sensitivity=1)'), 'PRJEB5482': (0, 'child-only kw 1.000 (sensitivity=1)'),
    'PRJEB11419': (0, 'kw 0.002'), 'PRJEB27068': (0, 'kw 0'), 'PRJNA237362': (0, 'kw 0'),
    'PRJNA385551': (0, 'kw 0'), 'PRJNA396815': (0, 'kw 0'), 'PRJNA414072': (0, 'kw 0'),
    'PRJNA428736': (0, 'kw 0'), 'PRJNA481243': (0, 'kw 0'), 'PRJNA491657': (0, 'kw 0'),
    'PRJNA497734': (0, 'kw 0'), 'PRJNA544527': (0, 'kw 0'), 'PRJNA545312': (0, 'kw 0'),
    'PRJNA548153': (0, 'kw 0'), 'PRJNA607574': (0, 'kw 0'), 'PRJNA673102': (0, 'kw 0'),
    'PRJEB4244': (0, "twin-kw only 1.000 (gnotobiotic-mouse twin-donor study; 'twin' excluded from rule)"),
    'PRJDB7891': (np.nan, 'no D0 BioProject rows'), 'PRJDB9469': (np.nan, 'no D0 BioProject rows'),
    'PRJNA436359': (np.nan, 'no D0 BioProject rows'), 'PRJNA510423': (np.nan, 'no D0 BioProject rows'),
    'PRJNA606262': (np.nan, 'no D0 BioProject rows'),
    'PRJNA543007': (np.nan, 'no D0 BioProject rows'), 'PRJNA685746': (np.nan, 'no D0 BioProject rows'),
    'PRJNA706727': (np.nan, 'no D0 BioProject rows'), 'PRJNA727279': (np.nan, 'no D0 BioProject rows'),
    'PRJNA729511': (np.nan, 'no D0 BioProject rows'),
}
BIRTH_LONG_SENS_CHILD = {'PRJEB29433', 'PRJEB5482'}  # developmental sensitivity coding
CMD_BIRTH_LONG = {'ShaoY_2019': 1, 'HMP_2019_ibdmdb': 1, 'MetaCardis_2020_a': 0,
                  'LifeLinesDeep_2016': 0, 'AsnicarF_2021': 0}


def birth_long_flag(base, block, sensitivity=False):
    if base == 'cmd':
        return float(CMD_BIRTH_LONG[block]), 'cmd subject-dup/newborn metadata'
    study = block.split('|')[0]
    v, note = BIRTH_LONG.get(study, (np.nan, 'study not in lock table'))
    if sensitivity and study in BIRTH_LONG_SENS_CHILD:
        v = 1
    return (float(v) if pd.notna(v) else np.nan), note
