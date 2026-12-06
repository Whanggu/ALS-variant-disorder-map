"""Firth penalized-likelihood logistic regression with profile-likelihood CIs.

Firth D (1993) Biometrika 80:27-38; Heinze G, Schemper M (2002) Stat Med 21:2409-2419.
Penalized log-likelihood: l*(b) = l(b) + 0.5 log det I(b), I(b) = X' W X.
p-values: penalized likelihood-ratio test (refit with the coefficient fixed at 0).
CIs: profile penalized likelihood, 2 [l*(b_hat) - l*_profile(b_j)] = chi2_1(0.95).
"""
from __future__ import annotations

import numpy as np
from scipy import optimize, stats


def _pll(X, y, b):
    eta = X @ b
    p = 1 / (1 + np.exp(-eta))
    ll = np.sum(y * eta - np.logaddexp(0, eta))
    W = p * (1 - p)
    sign, logdet = np.linalg.slogdet(X.T @ (W[:, None] * X))
    return ll + 0.5 * logdet, p, W


def _fit(X, y, fixed: dict[int, float] | None = None, maxiter=200, tol=1e-9, start=None):
    """Maximize the penalized likelihood; coefficients in `fixed` are held at given values."""
    k = X.shape[1]
    fixed = fixed or {}
    free = np.array([j for j in range(k) if j not in fixed])
    b = np.zeros(k) if start is None else np.array(start, float)
    for j, v in fixed.items():
        b[j] = v
    pll, p, W = _pll(X, y, b)
    for _ in range(maxiter):
        XW = X * W[:, None]
        info = X.T @ XW
        info_inv = np.linalg.pinv(info)
        h = np.einsum("ij,jk,ik->i", XW, info_inv, X)  # hat diagonal
        U = X.T @ (y - p + h * (0.5 - p))
        Uf = U[free]
        If = info[np.ix_(free, free)]
        step = np.linalg.lstsq(If, Uf, rcond=None)[0]
        mx = np.max(np.abs(step))
        if mx > 5:
            step *= 5 / mx
        # step halving on the penalized likelihood
        for _h in range(30):
            bn = b.copy()
            bn[free] += step
            plln, pn, Wn = _pll(X, y, bn)
            if plln >= pll - 1e-12:
                break
            step /= 2
        b, pll, p, W = bn, plln, pn, Wn
        if np.max(np.abs(step)) < tol:
            break
    return b, pll


def firth(X: np.ndarray, y: np.ndarray, names: list[str], level: float = 0.95) -> list[dict]:
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    b, pll = _fit(X, y)
    crit = stats.chi2.ppf(level, 1)
    out = []
    for j, name in enumerate(names):
        if name == "Intercept":
            continue
        _, pll0 = _fit(X, y, {j: 0.0}, start=b)
        lr = max(0.0, 2 * (pll - pll0))
        pval = stats.chi2.sf(lr, 1)

        def dev(v):
            _, pv = _fit(X, y, {j: v}, start=b)
            return 2 * (pll - pv) - crit

        ci = []
        for direction in (-1, 1):
            step = 0.5
            hi = b[j] + direction * step
            while dev(hi) < 0 and step < 40:
                step *= 2
                hi = b[j] + direction * step
            ci.append(optimize.brentq(dev, b[j], hi, xtol=1e-6) if dev(hi) > 0 and dev(b[j]) < 0 else np.nan)
        out.append({"term": name, "coef": b[j], "OR": np.exp(b[j]), "CI_low": np.exp(min(ci)),
                    "CI_high": np.exp(max(ci)), "p": pval, "LR_chi2": lr})
    return out
