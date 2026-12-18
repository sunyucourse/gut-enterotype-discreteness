# ---------------------------------------------------------------------------
# Reproduction package for: "Single-population human gut communities are predominantly organized into finite, discrete enterotypes rather than continuous gradients"
# Accompanies the manuscript of the same title.
# Original pipeline file: bp_copula.py.
# Packaging changes: file/module rename, package-relative paths, this header
# and (pipeline scripts only) a raw-data guard. No numerical or statistical
# logic was modified; locked numbers are asserted inline where applicable.
# ---------------------------------------------------------------------------
# Purpose: Gaussian-copula empirical-marginal unimodal null (clr-level rank-based inverse normal transform).
"""ET-C1 v5.1 patch: Gaussian-copula empirical-marginal unimodal null.
Per the v5.1 task order, the null is defined AT CLR LEVEL: rank-based inverse
normal transform (van der Waerden) per taxon on the block's clr matrix ->
Pearson correlation R (near-PD clipped); samples G~N(0,R) mapped back through
each taxon's empirical quantile function (ECDF^-1), preserving skewness and the
zero-count spike EXACTLY (up to resampling); the synthetic clr matrix then goes
through the identical locked 5-fold OOF tied-GMM K=2-vs-K=1 recipe
(same kfold_indices seed derivation, same gmm_fit calls as
e1.block_deltas_tied, minus the count->clr step which is the identity here).
New seed tag 'copulanull' derived from BASE_SEED. Post-hoc sensitivity only;
nothing locked is touched."""

import os as _os
_PACK = _os.environ.get("ET_C1_REPRO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))
_RAW = _os.environ.get("ET_C1_RAW", _os.path.join(_PACK, "raw_data"))
_WORK = _os.environ.get("ET_C1_WORK", _os.path.join(_PACK, "pipeline_output"))
_OUTDIR = _os.environ.get("ET_C1_REPRO_OUT", _os.path.join(_PACK, "repro_output"))
import numpy as np
from scipy.stats import norm, rankdata
import blocks as bp

e1 = bp.e1


def fit_copula_null(C_sel):
    """Empirical-marginal Gaussian-copula null parameters for one block."""
    Z = e1.clr_coords(np.asarray(C_sel, dtype=np.float64))
    n, d = Z.shape
    W = np.empty_like(Z)
    for j in range(d):
        r = rankdata(Z[:, j], method='average')
        W[:, j] = norm.ppf(r / (n + 1.0))
    R = np.corrcoef(W, rowvar=False)
    w, V = np.linalg.eigh(R)
    w = np.clip(w, 1e-8, None)          # near-PD: eigenvalue clipping
    R = (V * w) @ V.T
    dg = np.sqrt(np.diag(R))
    R = R / dg[:, None] / dg[None, :]   # back to correlation scale
    Q = np.sort(Z, axis=0)              # column-wise empirical quantile functions
    return {'R': R, 'Q': Q}


def synth_clr_copula(rng, n, par):
    """G ~ N(0, R) -> Phi -> ECDF^-1 per taxon -> synthetic clr matrix."""
    d = par['R'].shape[0]
    G = rng.multivariate_normal(np.zeros(d), par['R'], size=n, method='svd')
    U = norm.cdf(G)
    m = par['Q'].shape[0]
    idx = np.minimum((U * m).astype(np.int64), m - 1)
    return par['Q'][idx, np.arange(d)]


def block_deltas_tied_clr(Z, seed_base):
    """Locked 5-fold tied-GMM OOF Delta on a precomputed clr matrix.
    Bit-identical recipe to e1.block_deltas_tied minus the count->clr step."""
    n = Z.shape[0]
    folds = e1.kfold_indices(n, e1.unit_seed(seed_base, 'folds'))
    allidx = np.arange(n)
    d_g = np.zeros(n)
    for te in folds:
        tr = np.setdiff1d(allidx, te)
        g1 = e1.gmm_fit(Z[tr], 1, seed_base)
        g2 = e1.gmm_fit(Z[tr], 2, seed_base)
        d_g[te] = g2.score_samples(Z[te]) - g1.score_samples(Z[te])
    return float(d_g.mean())


def copula_rep(par, n, seed):
    """One copula-null replicate: clr-level synth + identical locked machine."""
    rng = np.random.default_rng(seed)
    Z = synth_clr_copula(rng, n, par)
    return block_deltas_tied_clr(Z, seed_base=seed)
