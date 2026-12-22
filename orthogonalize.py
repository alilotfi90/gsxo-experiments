"""Ordered binary64 reference for Section 4. No BLAS calls in the factorization."""
import math

import numpy as np
from numba import njit

METHODS = ("GSXO", "MGS", "CGS")


@njit(cache=True, fastmath=False)
def dot(x, y):
    """Products and additions round separately, starting with +0 in index order."""
    d = 0.0
    for i in range(len(x)):
        d += x[i] * y[i]
    return d


@njit(cache=True, fastmath=False)
def normal(q, a, k, x, s, L, y, r):
    """Line 3, followed by inner-product Cholesky and the two substitutions."""
    for i in range(k):
        s[i] = dot(q[:, i], a)
        for t in range(i + 1):
            x[i, t] = dot(q[:, i], q[:, t])
            x[t, i] = x[i, t]
    for t in range(k):
        d = x[t, t] - dot(L[t, :t], L[t, :t])
        if not d > 0.0:
            raise ArithmeticError("nonpositive Cholesky pivot")
        L[t, t] = math.sqrt(d)
        for i in range(t + 1, k):
            L[i, t] = (x[i, t] - dot(L[i, :t], L[t, :t])) / L[t, t]
    for i in range(k):
        y[i] = (s[i] - dot(L[i, :i], y[:i])) / L[i, i]
    for i in range(k - 1, -1, -1):
        r[i] = (y[i] - dot(L[i + 1:k, i], r[i + 1:k])) / L[i, i]


@njit(cache=True, fastmath=False)
def _factor(a, which):
    m, n = a.shape
    q = np.zeros((m, n))
    r = np.zeros((n, n))
    x = np.zeros((n, n))
    L = np.zeros((n, n))
    s, y = np.zeros(n), np.zeros(n)
    pending = np.empty_like(q)
    for j in range(n):
        w = pending[:, j]
        if j == 0:
            w[:] = a[:, j]
        elif which == 1:
            w[:] = a[:, j]
            for i in range(j):
                r[i, j] = dot(q[:, i], w)
                for t in range(m):
                    w[t] = w[t] - q[t, i] * r[i, j]
        else:
            if which == 0:
                normal(q, a[:, j], j, x, s, L, y, r[:, j])
            else:
                for i in range(j):
                    r[i, j] = dot(q[:, i], a[:, j])
            for t in range(m):
                w[t] = a[t, j] - dot(q[t, :j], r[:j, j])
        d = math.sqrt(dot(w, w))
        if not (d > 0.0 and math.isfinite(d)):
            raise ArithmeticError("invalid diagonal in normalization")
        r[j, j] = d
        for t in range(m):
            q[t, j] = w[t] / d
    return q, r, pending


def factor(a, method="GSXO"):
    """Return Q, R and the actual vectors w before normalization (column 1 is a_1)."""
    a = np.asarray(a, dtype=np.float64, order="C")
    if a.ndim != 2 or not (a.shape[0] >= a.shape[1] >= 1) or not np.isfinite(a).all():
        raise ValueError("a finite tall or square matrix is required")
    return _factor(a, METHODS.index(method))
