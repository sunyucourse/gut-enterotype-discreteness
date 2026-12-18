# ---------------------------------------------------------------------------
# Reproduction package for: "Single-population human gut communities are predominantly organized into finite, discrete enterotypes rather than continuous gradients"
# Accompanies the manuscript of the same title.
# Original pipeline file: bp_common.py.
# Packaging changes: file/module rename, package-relative paths, this header
# and (pipeline scripts only) a raw-data guard. No numerical or statistical
# logic was modified; locked numbers are asserted inline where applicable.
# ---------------------------------------------------------------------------
# Purpose: Shared block IO, frozen feature lists and out-of-fold discriminant machinery; imports the locked engine verbatim. Adds the Student-t null, grouped-fold and dedup helpers.
"""ET-C1 v5 bulletproofing: shared module.
Locked machinery is imported VERBATIM from et_c1_v3 (same seeds, same recipes).
New post-hoc additions: synth_counts_t (unimodal multivariate Student-t null),
fit_tnull (profile-MLE nu given LW location/scale), group-fold + dedup helpers.
All new seeds derive from the same BASE_SEED with new, documented tags.
"""

import os as _os
_PACK = _os.environ.get("ET_C1_REPRO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))
_RAW = _os.environ.get("ET_C1_RAW", _os.path.join(_PACK, "raw_data"))
_WORK = _os.environ.get("ET_C1_WORK", _os.path.join(_PACK, "pipeline_output"))
_OUTDIR = _os.environ.get("ET_C1_REPRO_OUT", _os.path.join(_PACK, "repro_output"))
import sys, os, json, hashlib, time
import numpy as np
import pandas as pd
import engine as e1  # locked engine: clr_coords, gmm_fit, kfold_indices,
                       # unit_seed, block_deltas_tied, null_params_lw, synth_counts

ET = _RAW
TAB = _PACK + '/data/locked/core'
BP = _WORK + '/bulletproof_v5'
BASE_SEED = e1.BASE_SEED

# ---------- frozen feature lists ----------
fr_h = pd.read_csv(f'{TAB}/subcomposition_freeze_hmc.tsv', sep='\t')
fr_c = pd.read_csv(f'{TAB}/subcomposition_freeze_cmd.tsv', sep='\t')
FEAT = {'hmc': fr_h['feature'].tolist(), 'cmd': fr_c['feature'].tolist()}


def adjudicable_blocks():
    v = pd.read_csv(f'{TAB}/block_verdicts.tsv', sep='\t')
    return v[v['adjudicable'] == True].copy()


def block_file(base, block):
    return f'{ET}/blocks/{base}/{block.replace("|", "__")}.npz'


def load_block(base, block):
    d = np.load(block_file(base, block), allow_pickle=True)
    return d['counts'].astype(np.int64), d['other'].astype(np.float64), d['sample']


def sb_of(base, block):
    return e1.unit_seed(BASE_SEED, 'C1', base, block)


def discr_scores(C, sb):
    """Strictly out-of-fold discriminant scores + minor posterior (verbatim from
    the v4 extraction script: frozen 5-fold, frozen axis per fold)."""
    Z = e1.clr_coords(C)
    n = len(C)
    folds = e1.kfold_indices(n, e1.unit_seed(sb, 'folds'))
    allidx = np.arange(n)
    sc = np.zeros(n); pm = np.zeros(n)
    ax = {}
    for fi, te in enumerate(folds):
        tr = np.setdiff1d(allidx, te)
        g2 = e1.gmm_fit(Z[tr], 2, sb)
        minor = int(np.argmin(g2.weights_))
        cov = g2.covariances_
        a = np.linalg.solve(cov, g2.means_[1] - g2.means_[0])
        mid = 0.5 * (g2.means_[0] + g2.means_[1])
        sd = float(np.sqrt(a @ cov @ a))
        s = (Z[te] - mid) @ a / sd
        if minor == 0:
            s = -s
        sc[te] = s
        pm[te] = g2.predict_proba(Z[te])[:, minor]
        # fold-wise Ashman ingredients (projected, tied -> common sigma)
        mu1 = float(g2.means_[minor] @ a / sd); mu0 = float(g2.means_[1 - minor] @ a / sd / sd * sd)
        ax[fi] = {'sep': abs(mu1 - mu0), 'w_minor': float(g2.weights_[minor])}
    return sc, pm, ax


def full_fit_params(C, sb):
    """Full-block frozen 2-component fit: Ashman D and pi_minor on the discriminant axis.
    Under the tied covariance, the projected component means differ by a@cov@a/sd = sd
    (score units, within-component sd = 1), so Ashman's D = sqrt(2)*sep/sqrt(2*sd^2)
    = sd = Mahalanobis distance between the two components."""
    Z = e1.clr_coords(C)
    g = e1.gmm_fit(Z, 2, sb)
    minor = int(np.argmin(g.weights_))
    cov = g.covariances_
    a = np.linalg.solve(cov, g.means_[1] - g.means_[0])
    sd = float(np.sqrt(a @ cov @ a))  # = Mahalanobis separation = Ashman's D (tied)
    return {'pi_minor': float(g.weights_[minor]), 'ashman_D': sd,
            'axis_sd': sd, 'proj_sep': sd}


# ---------- multivariate Student-t unimodal null (NEW, post-hoc) ----------
def _mvt_logpdf(Z, mu, scale, nu):
    d = Z.shape[1]
    L = np.linalg.cholesky(scale)
    sol = np.linalg.solve(L, (Z - mu).T).T
    d2 = (sol ** 2).sum(axis=1)
    from scipy.special import gammaln
    return (gammaln((nu + d) / 2) - gammaln(nu / 2) - 0.5 * d * np.log(nu * np.pi)
            - np.log(np.diag(L)).sum() - 0.5 * (nu + d) * np.log1p(d2 / nu))


def fit_tnull(C_sel, C_other, base):
    """Unimodal heavy-tailed null: location = block clr mean (as LW null),
    scale = (nu-2)/nu * LedoitWolf covariance (covariance stays matched to the
    locked LW null at every nu), nu = profile MLE on the block (bounded [3, 300]).
    Nests the Gaussian LW null at nu -> inf."""
    from sklearn.covariance import LedoitWolf
    from scipy.optimize import minimize_scalar
    C_sel = np.asarray(C_sel, dtype=np.float64)
    C_other = np.asarray(C_other, dtype=np.float64)
    Z = e1.clr_coords(C_sel)
    mu = Z.mean(axis=0)
    S_lw = LedoitWolf().fit(Z).covariance_
    depth_i = C_sel.sum(axis=1) + C_other
    if base == 'cmd':
        depth = 1e6
        other_share = float((C_other / 1e6).mean())
    else:
        depth = float(np.median(depth_i))
        dz = np.where(depth_i == 0, np.nan, depth_i)
        other_share = float(np.nanmean(C_other / dz))

    def neg_ll(nu):
        sc = (nu - 2.0) / nu * S_lw
        return -float(_mvt_logpdf(Z, mu, sc, nu).sum())

    r = minimize_scalar(neg_ll, bounds=(3.0, 300.0), method='bounded',
                        options={'xatol': 1e-3})
    nu = float(r.x)
    return {'mu0': mu, 'scale': (nu - 2.0) / nu * S_lw, 'nu': nu,
            'nu_at_boundary': bool(nu > 299.0),
            'neg_ll': float(r.fun), 'other_share': other_share, 'depth': depth}


def synth_counts_t(rng, n, mu0, scale, nu, other_share, depth):
    """Unimodal multivariate-t latent -> identical count synthesis as synth_counts."""
    G = rng.multivariate_normal(np.zeros(mu0.shape[0]), scale, size=n, method='svd')
    s = rng.chisquare(nu, size=n) / nu
    Z = mu0[None, :] + G / np.sqrt(s)[:, None]
    E = Z - Z.max(axis=1, keepdims=True)
    P = np.exp(E)
    P /= P.sum(axis=1, keepdims=True)
    Pf = np.column_stack([P * (1.0 - other_share), np.full(n, other_share)])
    C = np.stack([rng.multinomial(int(depth), p) for p in Pf])
    return C[:, :-1].astype(np.int64), C[:, -1].astype(np.int64)


def tnull_rep(tpar, n, seed):
    """One Student-t null replicate: synth + identical 5-fold tied machine."""
    rng = np.random.default_rng(seed)
    Cs, Co = synth_counts_t(rng, n, tpar['mu0'], tpar['scale'], tpar['nu'],
                            tpar['other_share'], tpar['depth'])
    return e1.block_deltas_tied(Cs, seed_base=seed)


# ---------- grouped folds + dedup (NEW, post-hoc) ----------
def group_kfold_indices(groups, seed, k=5):
    """Deterministic group k-fold: assign whole groups to folds, balancing sizes."""
    rng = np.random.default_rng(seed)
    ug = np.array(sorted(pd.unique(groups)))
    rng.shuffle(ug)
    sizes = {g: int((groups == g).sum()) for g in ug}
    fold_of = {}
    loads = np.zeros(k, dtype=np.int64)
    for g in ug:  # largest-first greedy after shuffle
        pass
    order = sorted(ug, key=lambda g: -sizes[g])
    for g in order:
        f = int(np.argmin(loads))
        fold_of[g] = f
        loads[f] += sizes[g]
    folds = []
    for f in range(k):
        gs = {g for g, ff in fold_of.items() if ff == f}
        folds.append(np.where(np.isin(groups, list(gs)))[0])
    return folds


def block_deltas_tied_grouped(C_sel, groups, seed_base, fold_seed_tag='groupfolds'):
    """5-fold grouped tied-GMM held-out Delta (same GMM recipe, group folds)."""
    n = len(C_sel)
    Z = e1.clr_coords(C_sel)
    folds = group_kfold_indices(np.asarray(groups), e1.unit_seed(seed_base, fold_seed_tag))
    allidx = np.arange(n)
    d_g = np.zeros(n)
    for te in folds:
        tr = np.setdiff1d(allidx, te)
        g1 = e1.gmm_fit(Z[tr], 1, seed_base)
        g2 = e1.gmm_fit(Z[tr], 2, seed_base)
        d_g[te] = g2.score_samples(Z[te]) - g1.score_samples(Z[te])
    return float(d_g.mean())


def null_rep_tied_grouped(nullpar, n, groups, seed):
    """Null replicate preserving the observed group-size structure: synthetic
    samples inherit the observed subject_id vector; grouped folds applied."""
    rng = np.random.default_rng(seed)
    Cs, Co = e1.synth_counts(rng, n, nullpar['mu0'], nullpar['v1'], nullpar['s1'],
                             nullpar['Sigma'], 0.0, 0.5, nullpar['other_share'],
                             nullpar['depth'])
    return block_deltas_tied_grouped(Cs, groups, seed_base=seed)


if __name__ == '__main__':
    adj = adjudicable_blocks()
    print('adjudicable:', len(adj), adj.groupby('base').size().to_dict())
    C, o, s = load_block('hmc', 'PRJEB11419|GB')
    print('block load ok', C.shape, o.shape, s.shape)
