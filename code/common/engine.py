# ---------------------------------------------------------------------------
# Reproduction package for: "Single-population human gut communities are predominantly organized into finite, discrete enterotypes rather than continuous gradients"
# Accompanies the manuscript of the same title.
# Original pipeline file: et_c1_v3.py.
# Packaging changes: file/module rename, package-relative paths, this header
# and (pipeline scripts only) a raw-data guard. No numerical or statistical
# logic was modified; locked numbers are asserted inline where applicable.
# ---------------------------------------------------------------------------
# Purpose: Locked statistical engine: clr coordinates, tied-covariance GMM fits, frozen 5-fold splits, deterministic per-unit seeds, block verdict rule.
"""ET-C1 engine v2 — 锁定机器（ET_C1_spec_v1.md，含偏离 D-C1-1）。
变更：GMM full→tied；判决改块匹配 K=1 零位校准（不再用 bootstrap CI 作判决依据）。"""

import os as _os
_PACK = _os.environ.get("ET_C1_REPRO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))
_RAW = _os.environ.get("ET_C1_RAW", _os.path.join(_PACK, "raw_data"))
_WORK = _os.environ.get("ET_C1_WORK", _os.path.join(_PACK, "pipeline_output"))
_OUTDIR = _os.environ.get("ET_C1_REPRO_OUT", _os.path.join(_PACK, "repro_output"))
import hashlib
import numpy as np
from scipy.special import gammaln, psi, logsumexp
from scipy.optimize import minimize
from sklearn.mixture import GaussianMixture
from sklearn.cluster import KMeans

BASE_SEED = 2026112701


def unit_seed(*parts):
    h = hashlib.sha256('/'.join(str(p) for p in parts).encode('utf-8')).digest()
    return int.from_bytes(h[:16], 'big') % (2**32)


# ---------- 坐标（锁定：+0.5 半计数，选列内闭合，clr） ----------
def clr_coords(C):
    C = np.asarray(C, dtype=np.float64)
    V = C + 0.5
    P = V / V.sum(axis=1, keepdims=True)
    Z = np.log(P)
    return Z - Z.mean(axis=1, keepdims=True)


# ---------- DMM（锁定） ----------
def _dm_ll_rows(X, a):
    A = a.sum()
    n_i = X.sum(axis=1)
    return gammaln(A) - gammaln(A + n_i) + (gammaln(X + a) - gammaln(a)).sum(axis=1)


def _m_step_alpha(X, w, log_a0, maxiter=100):
    wsum = float(w.sum())
    n_i = X.sum(axis=1)

    def neg(log_a):
        a = np.exp(log_a)
        A = a.sum()
        ll = gammaln(A) - gammaln(A + n_i) + (gammaln(X + a) - gammaln(a)).sum(axis=1)
        f = -float((w * ll).sum())
        S = float((w * (psi(A) - psi(A + n_i))).sum())
        T = (w[:, None] * psi(X + a)).sum(axis=0) - psi(a) * wsum
        g = -(a * (S + T))
        return f, g

    r = minimize(neg, log_a0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
    return r.x


def dmm_fit(X, K, seed, n_init=5, tol=1e-8, max_iter=200):
    X = np.asarray(X, dtype=np.float64)
    n, V = X.shape
    best = None
    Zc = None
    for j in range(n_init):
        try:
            sd = unit_seed(seed, 'dmm', K, j)
            if K == 1:
                resp = np.ones((n, 1))
                pi = np.array([1.0])
                p0 = np.maximum(X.mean(axis=0), 1e-9)
                p0 /= p0.sum()
                la = [np.log(100.0 * p0)]
            else:
                if Zc is None:
                    Zc = clr_coords(X)
                km = KMeans(n_clusters=K, n_init=1, random_state=sd % (2**31)).fit(Zc)
                lab = km.labels_
                if len(set(lab)) < K:
                    lab = np.random.default_rng(sd).integers(0, K, n)
                resp = np.zeros((n, K))
                resp[np.arange(n), lab] = 1.0
                pi = resp.mean(axis=0)
                la = []
                for k in range(K):
                    mk = (resp[:, k:k + 1] * X).sum(axis=0) / max(resp[:, k].sum(), 1e-9)
                    pk = np.maximum(mk / max(mk.sum(), 1e-12), 1e-9)
                    la.append(np.log(100.0 * pk))
            prev = -np.inf
            for _ in range(max_iter):
                ll = np.column_stack([np.log(max(pi[k], 1e-300)) + _dm_ll_rows(X, np.exp(la[k]))
                                      for k in range(K)])
                lse = logsumexp(ll, axis=1)
                LL = float(lse.sum())
                resp = np.exp(ll - lse[:, None])
                pi = resp.mean(axis=0)
                la = [_m_step_alpha(X, resp[:, k], la[k]) for k in range(K)]
                if LL - prev < tol:
                    break
                prev = LL
            ll = np.column_stack([np.log(max(pi[k], 1e-300)) + _dm_ll_rows(X, np.exp(la[k]))
                                  for k in range(K)])
            LL = float(logsumexp(ll, axis=1).sum())
            if best is None or LL > best['LL']:
                best = {'LL': LL, 'pi': pi.copy(), 'la': [x.copy() for x in la]}
        except Exception:
            continue
    return best


def dmm_loglik(model, X):
    X = np.asarray(X, dtype=np.float64)
    ll = np.column_stack([np.log(max(model['pi'][k], 1e-300)) + _dm_ll_rows(X, np.exp(model['la'][k]))
                          for k in range(len(model['pi']))])
    return logsumexp(ll, axis=1)


# ---------- GMM（D-C1-1：tied 协方差） ----------
def gmm_fit(Z, K, seed):
    sd = unit_seed(seed, 'gmm', K) % (2**31)
    m = GaussianMixture(n_components=K, covariance_type='tied', reg_covar=1e-6,
                        n_init=5, max_iter=500, random_state=sd)
    m.fit(Z)
    return m


# ---------- 留出（锁定） ----------
def kfold_indices(n, seed, k=5):
    rng = np.random.default_rng(seed)
    return np.array_split(rng.permutation(n), k)


def block_deltas(C_sel, C_other, seed_base):
    """5 折双族留出，返回每族观测 Delta（均值）。失败族 ok=False。"""
    n = len(C_sel)
    Z = clr_coords(C_sel)
    Xd = np.column_stack([C_sel, np.asarray(C_other, dtype=np.float64).reshape(-1, 1)])
    folds = kfold_indices(n, unit_seed(seed_base, 'folds'))
    allidx = np.arange(n)
    d_g = np.zeros(n)
    d_d = np.zeros(n)
    res = {'n': int(n)}
    try:
        for te in folds:
            tr = np.setdiff1d(allidx, te)
            g1 = gmm_fit(Z[tr], 1, seed_base)
            g2 = gmm_fit(Z[tr], 2, seed_base)
            d_g[te] = g2.score_samples(Z[te]) - g1.score_samples(Z[te])
        res['ok_gmm'] = True
        res['gmm_delta'] = float(d_g.mean())
    except Exception:
        res['ok_gmm'] = False
    try:
        for te in folds:
            tr = np.setdiff1d(allidx, te)
            m1 = dmm_fit(Xd[tr], 1, seed_base)
            m2 = dmm_fit(Xd[tr], 2, seed_base)
            if m1 is None or m2 is None:
                raise RuntimeError('dmm fit failure')
            d_d[te] = dmm_loglik(m2, Xd[te]) - dmm_loglik(m1, Xd[te])
        res['ok_dmm'] = True
        res['dmm_delta'] = float(d_d.mean())
    except Exception:
        res['ok_dmm'] = False
    return res


# ---------- 合成生成（锁定） ----------
def synth_counts(rng, n, mu0, v1, s1, Sigma, D, w1, other_share, depth):
    z = (rng.random(n) < w1)
    a = (1.0 - w1) * D * s1
    b = w1 * D * s1
    coef = np.where(z, a, -b)
    means = mu0[None, :] + coef[:, None] * v1[None, :]
    Z = means + rng.multivariate_normal(np.zeros(mu0.shape[0]), Sigma, size=n, method='svd')
    E = Z - Z.max(axis=1, keepdims=True)
    P = np.exp(E)
    P /= P.sum(axis=1, keepdims=True)
    Pf = np.column_stack([P * (1.0 - other_share), np.full(n, other_share)])
    C = np.stack([rng.multinomial(int(depth), p) for p in Pf])
    return C[:, :-1].astype(np.int64), C[:, -1].astype(np.int64)


# ---------- 块匹配零位（D-C1-1 锁定） ----------
def null_params(C_sel, C_other, base):
    """块自身 K=1 逻辑正态零位参数 + other 份额 + 深度。"""
    C_sel = np.asarray(C_sel, dtype=np.float64)
    C_other = np.asarray(C_other, dtype=np.float64)
    Z = clr_coords(C_sel)
    mu = Z.mean(axis=0)
    Zc = Z - mu
    Sigma = (Zc.T @ Zc) / len(Z)
    depth_i = C_sel.sum(axis=1) + C_other
    if base == 'cmd':
        depth = 1e6
        other_share = float((C_other / 1e6).mean())
    else:
        depth = float(np.median(depth_i))
        dz = np.where(depth_i == 0, np.nan, depth_i)
        other_share = float(np.nanmean(C_other / dz))
    ev, evec = np.linalg.eigh(Sigma)
    return {'mu0': mu, 'Sigma': Sigma, 'v1': evec[:, -1], 's1': float(np.sqrt(max(ev[-1], 0))),
            'other_share': other_share, 'depth': depth}


def null_rep_deltas(nullpar, n, seed):
    """一个零位重复：生成 + 完整 5 折双族机器。"""
    rng = np.random.default_rng(seed)
    Cs, Co = synth_counts(rng, n, nullpar['mu0'], nullpar['v1'], nullpar['s1'], nullpar['Sigma'],
                          0.0, 0.5, nullpar['other_share'], nullpar['depth'])
    return block_deltas(Cs, Co, seed_base=seed)


def rank_p(null_vals, obs):
    """Q3 式秩次 p = (1 + #{null >= obs}) / (N + 1)。"""
    nv = np.asarray(null_vals, dtype=np.float64)
    nv = nv[np.isfinite(nv)]
    return float((1 + (nv >= obs).sum()) / (len(nv) + 1))


def block_verdict(p_g, p_d, n, n_min, ok_g, ok_d):
    if n < n_min:
        return 'undecidable'
    if not (ok_g and ok_d):
        return 'undecidable'
    if p_g < 0.05 and p_d < 0.05:
        return 'discrete'
    if p_g >= 0.05 and p_d >= 0.05:
        return 'continuous'
    return 'undecidable'


# ---------- D-C1-2：tied 单族票决 + LW 零位 + 描述性见证 ----------
def block_deltas_tied(C_sel, seed_base):
    """5 折 tied-GMM 留出 Delta（均值）。异常向上抛。"""
    n = len(C_sel)
    Z = clr_coords(C_sel)
    folds = kfold_indices(n, unit_seed(seed_base, 'folds'))
    allidx = np.arange(n)
    d_g = np.zeros(n)
    for te in folds:
        tr = np.setdiff1d(allidx, te)
        g1 = gmm_fit(Z[tr], 1, seed_base)
        g2 = gmm_fit(Z[tr], 2, seed_base)
        d_g[te] = g2.score_samples(Z[te]) - g1.score_samples(Z[te])
    return float(d_g.mean())


def block_deltas_dmm_only(C_sel, C_other, seed_base):
    """5 折 DMM 留出 Delta（描述性）。异常向上抛。"""
    n = len(C_sel)
    Xd = np.column_stack([C_sel, np.asarray(C_other, dtype=np.float64).reshape(-1, 1)])
    folds = kfold_indices(n, unit_seed(seed_base, 'folds'))
    allidx = np.arange(n)
    d_d = np.zeros(n)
    for te in folds:
        tr = np.setdiff1d(allidx, te)
        m1 = dmm_fit(Xd[tr], 1, seed_base)
        m2 = dmm_fit(Xd[tr], 2, seed_base)
        if m1 is None or m2 is None:
            raise RuntimeError('dmm fit failure')
        d_d[te] = dmm_loglik(m2, Xd[te]) - dmm_loglik(m1, Xd[te])
    return float(d_d.mean())


def block_deltas_diag(C_sel, seed_base):
    """5 折 diag-GMM 留出 Delta（描述性）。"""
    n = len(C_sel)
    Z = clr_coords(C_sel)
    folds = kfold_indices(n, unit_seed(seed_base, 'folds'))
    allidx = np.arange(n)
    d_d = np.zeros(n)
    for te in folds:
        tr = np.setdiff1d(allidx, te)
        sd1 = unit_seed(seed_base, 'gmmd', 1) % (2**31)
        sd2 = unit_seed(seed_base, 'gmmd', 2) % (2**31)
        g1 = GaussianMixture(n_components=1, covariance_type='diag', reg_covar=1e-6,
                             n_init=5, max_iter=500, random_state=sd1).fit(Z[tr])
        g2 = GaussianMixture(n_components=2, covariance_type='diag', reg_covar=1e-6,
                             n_init=5, max_iter=500, random_state=sd2).fit(Z[tr])
        d_d[te] = g2.score_samples(Z[te]) - g1.score_samples(Z[te])
    return float(d_d.mean())


def null_params_lw(C_sel, C_other, base):
    """块匹配 K=1 逻辑正态零位：均值 = 块 clr 均值，协方差 = Ledoit-Wolf 收缩。"""
    from sklearn.covariance import LedoitWolf
    C_sel = np.asarray(C_sel, dtype=np.float64)
    C_other = np.asarray(C_other, dtype=np.float64)
    Z = clr_coords(C_sel)
    mu = Z.mean(axis=0)
    Sigma = LedoitWolf().fit(Z).covariance_
    depth_i = C_sel.sum(axis=1) + C_other
    if base == 'cmd':
        depth = 1e6
        other_share = float((C_other / 1e6).mean())
    else:
        depth = float(np.median(depth_i))
        dz = np.where(depth_i == 0, np.nan, depth_i)
        other_share = float(np.nanmean(C_other / dz))
    ev, evec = np.linalg.eigh(Sigma)
    return {'mu0': mu, 'Sigma': Sigma, 'v1': evec[:, -1], 's1': float(np.sqrt(max(ev[-1], 0))),
            'other_share': other_share, 'depth': depth}


def null_rep_tied(nullpar, n, seed):
    """一个零位重复（tied 单族）：生成 + 完整 5 折机器。"""
    rng = np.random.default_rng(seed)
    Cs, Co = synth_counts(rng, n, nullpar['mu0'], nullpar['v1'], nullpar['s1'], nullpar['Sigma'],
                          0.0, 0.5, nullpar['other_share'], nullpar['depth'])
    return block_deltas_tied(Cs, seed_base=seed)


def block_verdict_single(p_t, n, n_min, ok_t):
    if n < n_min or not ok_t:
        return 'undecidable'
    return 'discrete' if p_t < 0.05 else 'continuous'
