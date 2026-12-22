"""Exact integer evaluation of the entries of Q^T Q - I and QR - A."""
from math import sqrt

import numpy as np
from flint import fmpz_mat


def as_integer(a):
    """Represent each finite binary64 as integer times 2**(-e), with a common e."""
    _, exponents = np.frexp(a)
    e = max(0, 53 - int(np.min(exponents)))
    if e + int(np.max(exponents)) > 1023:
        # For arrays with very different magnitudes avoid a floating conversion.
        def scale(x):
            p, d = float(x).as_integer_ratio()
            return p << (e + 1 - d.bit_length())
        return fmpz_mat([[scale(x) for x in row] for row in a]), e
    return fmpz_mat([list(map(int, row)) for row in np.ldexp(a, e).tolist()]), e


def diagnostics(a, q, r):
    ai, ea = as_integer(a)
    qi, eq = as_integer(q)
    ri, er = as_integer(r)
    gram = qi.transpose() * qi
    for i in range(q.shape[1]):
        gram[i, i] -= 1 << (2 * eq)
    f = max(ea, eq + er)
    res = (qi * ri) * (1 << (f-eq-er)) - ai * (1 << (f-ea))
    return gram, 2 * eq, res, f


def to_float(b, e):
    return np.array([int(z) / (1 << e) for z in b.entries()]).reshape(b.nrows(), b.ncols())


def errors(a, q, r):
    g, eg, f, ef = diagnostics(a, q, r)
    return to_float(g, eg), to_float(f, ef)


def parameters(m, n):
    """Equations (3)-(6)."""
    u = 2.0**-53
    gamma = lambda k: (k*u)/(1-k*u)
    eta = n*(gamma(m)+(1+gamma(m))*gamma(3*n+1)/(1-gamma(n+1)))
    beta = (4/3)*sqrt(n)*gamma(n)+(21/10)*u
    return eta, beta, 1/(10*sqrt(n)*eta)
