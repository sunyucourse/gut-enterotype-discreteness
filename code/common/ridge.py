# ---------------------------------------------------------------------------
# Reproduction package for: "Single-population human gut communities are predominantly organized into finite, discrete enterotypes rather than continuous gradients"
# Accompanies the manuscript of the same title.
# Original pipeline file: bp_reg.py.
# Packaging changes: file/module rename, package-relative paths, this header
# and (pipeline scripts only) a raw-data guard. No numerical or statistical
# logic was modified; locked numbers are asserted inline where applicable.
# ---------------------------------------------------------------------------
# Purpose: Ridge-regularized tied-GMM sensitivity machinery (parameterized reg_covar replica of the locked recipes).
"""ET-C1 v5.1 patch: regularized tied-GMM sensitivity machinery.
Exact replicas of the locked e1.gmm_fit / block_deltas_tied / null_rep_tied
recipes with a parameterized reg_covar ridge on the (tied) covariance.
Post-hoc sensitivity only; locked functions are never modified."""

import os as _os
_PACK = _os.environ.get("ET_C1_REPRO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))
_RAW = _os.environ.get("ET_C1_RAW", _os.path.join(_PACK, "raw_data"))
_WORK = _os.environ.get("ET_C1_WORK", _os.path.join(_PACK, "pipeline_output"))
_OUTDIR = _os.environ.get("ET_C1_REPRO_OUT", _os.path.join(_PACK, "repro_output"))
import numpy as np
from sklearn.mixture import GaussianMixture
import blocks as bp

e1 = bp.e1


def gmm_fit_reg(Z, K, seed, reg):
    """e1.gmm_fit with reg_covar=reg instead of the locked 1e-6."""
    sd = e1.unit_seed(seed, 'gmm', K) % (2 ** 31)
    m = GaussianMixture(n_components=K, covariance_type='tied', reg_covar=reg,
                        n_init=5, max_iter=500, random_state=sd)
    m.fit(Z)
    return m


def block_deltas_tied_reg(C_sel, seed_base, reg):
    """Locked 5-fold tied-GMM OOF Delta recipe with reg_covar=reg."""
    Z = e1.clr_coords(np.asarray(C_sel, dtype=np.float64))
    n = Z.shape[0]
    folds = e1.kfold_indices(n, e1.unit_seed(seed_base, 'folds'))
    allidx = np.arange(n)
    d_g = np.zeros(n)
    for te in folds:
        tr = np.setdiff1d(allidx, te)
        g1 = gmm_fit_reg(Z[tr], 1, seed_base, reg)
        g2 = gmm_fit_reg(Z[tr], 2, seed_base, reg)
        d_g[te] = g2.score_samples(Z[te]) - g1.score_samples(Z[te])
    return float(d_g.mean())


def null_rep_reg(npar, n, seed, reg):
    """Locked LW Gaussian null replicate evaluated with reg_covar=reg."""
    rng = np.random.default_rng(seed)
    Cs, Co = e1.synth_counts(rng, n, npar['mu0'], npar['v1'], npar['s1'], npar['Sigma'],
                             0.0, 0.5, npar['other_share'], npar['depth'])
    return block_deltas_tied_reg(Cs, seed_base=seed, reg=reg)
