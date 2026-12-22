"""Scalar reference arithmetic and a right-looking implementation for larger tests."""
from math import sqrt

import gmpy2 as gmp
import numpy as np
from numba import njit


def inner(x, y, zero):
    total = zero
    for a, b in zip(x, y, strict=True):
        product = a * b
        total = total + product
    return total


def solve(q, a, lower, root, zero):
    """Append the last row of L, then solve L y = s and L^T c = y."""
    k = len(q)
    row = []
    for i, previous in enumerate(lower):
        p = inner(q[i], q[-1], zero)
        row.append((p - inner(previous[:-1], row, zero)) / previous[-1])
    pivot = inner(q[-1], q[-1], zero) - inner(row, row, zero)
    if pivot <= 0:
        raise ArithmeticError("nonpositive pivot")
    row.append(root(pivot))
    lower.append(row)
    y = []
    for u, b in zip(q, lower, strict=True):
        rhs = inner(u, a, zero)
        y.append((rhs - inner(y, b[:-1], zero)) / b[-1])
    c = []
    for i in reversed(range(k)):
        col = [b[i] for b in lower[i+1:]]
        c.insert(0, (y[i] - inner(col, c, zero)) / lower[i][i])
    return c


def scalar_columns(a, method, number, root):
    """A column list is used for Q and R and a row list for L."""
    zero = number(0)
    q, r, wcols, lower = [], [], [], []
    for column in a.T.tolist():
        v = list(map(number, column))
        c = []
        if q and method == "MGS":
            for u in q:
                t = inner(u, v, zero)
                v = [x - t * y for x, y in zip(v, u, strict=True)]
                c.append(t)
        elif q:
            if method == "GSXO":
                c = solve(q, v, lower, root, zero)
            elif method == "CGS":
                c = [inner(u, v, zero) for u in q]
            else:
                raise ValueError(method)
            v = [x - inner(c, b, zero) for b, x in zip(zip(*q), v, strict=True)]
        d = root(inner(v, v, zero))
        if d == 0:
            raise ArithmeticError("zero norm")
        r.append(c + [d] + [zero]*(a.shape[1]-len(c)-1))
        wcols.append(v)
        q.append([x / d for x in v])
    return tuple(np.array(t, dtype=np.float64).T for t in (q, r, wcols))


def mpfr64(a, method):
    with gmp.context(gmp.ieee(64), round=gmp.RoundToNearest) as ctx:
        qr = scalar_columns(a, method, gmp.mpfr, gmp.sqrt)
        if ctx.overflow or ctx.underflow or ctx.invalid or ctx.divzero:
            raise ArithmeticError("outside the arithmetic model")
        return qr


def scalar64(a, method):
    return scalar_columns(a, method, float, sqrt)


@njit(cache=True, fastmath=False)
def right_looking(at, gsxo):
    """Factor A from its transpose. Rows of work are the unnormalized columns.

    In MGS update all future columns at once. In GSXO retain the previous
    Cholesky factor and append a row before processing the next column.
    """
    n, m = at.shape
    work = at.copy()
    qt = np.empty_like(work)
    rt = np.zeros((n, n))
    lower = np.zeros((n, n))
    for i in range(n):
        if gsxo and i > 0:
            h = i - 1
            for j in range(i):
                entry = 0.0
                for l in range(m):
                    entry += qt[j, l] * qt[h, l]
                cross = 0.0
                for l in range(j):
                    cross += lower[j, l] * lower[h, l]
                if j < h:
                    lower[h, j] = (entry - cross) / lower[j, j]
                else:
                    if not entry > cross:
                        raise ArithmeticError("nonpositive pivot")
                    lower[h, h] = sqrt(entry - cross)
            # The row is first y^T and then r^T.
            for j in range(i):
                rhs = 0.0
                for l in range(m):
                    rhs += work[i, l] * qt[j, l]
                cross = 0.0
                for l in range(j):
                    cross += rt[i, l] * lower[j, l]
                rt[i, j] = (rhs - cross) / lower[j, j]
            for j in range(i - 1, -1, -1):
                cross = 0.0
                for l in range(j+1, i):
                    cross += rt[i, l] * lower[l, j]
                rt[i, j] = (rt[i, j] - cross) / lower[j, j]
            row = np.zeros(m)
            for j in range(i):
                for l in range(m):
                    row[l] += rt[i, j] * qt[j, l]
            work[i] -= row
        dd = 0.0
        for l in range(m):
            dd += work[i, l] * work[i, l]
        if not dd > 0:
            raise ArithmeticError("zero norm")
        rt[i, i] = sqrt(dd)
        for l in range(m):
            qt[i, l] = work[i, l] / rt[i, i]
        if not gsxo:
            for j in range(i+1, n):
                t = 0.0
                for l in range(m):
                    t += work[j, l] * qt[i, l]
                rt[j, i] = t
                for l in range(m):
                    work[j, l] -= qt[i, l] * t
    return qt.T, rt.T, work.T
