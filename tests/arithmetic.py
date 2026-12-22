"""Compare intermediate quantities, including the order of rounding in dot products."""
from pathlib import Path
import json
import os
import sys

for k in ("NUMBA_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[k] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import gmpy2 as gmp
import numpy as np

from design import DATA, variant
from orthogonalize import dot, factor, normal
from reference import inner, mpfr64
from replay import identical


def scalar_solve(q, a):
    """MPFR computes both triangles, then a row at a time of the lower factor."""
    zero = gmp.mpfr(0)
    vec = list(map(gmp.mpfr, a))
    cols = [list(map(gmp.mpfr, col)) for col in q.T.tolist()]
    k = len(cols)
    gram = [[inner(x, y, zero) for y in cols] for x in cols]
    rhs = [inner(x, vec, zero) for x in cols]
    lower = [[zero]*k for _ in range(k)]
    y = []
    for i in range(k):
        for j in range(i+1):
            z = gram[i][j] - inner(lower[i][:j], lower[j][:j], zero)
            lower[i][j] = gmp.sqrt(z) if j == i else z / lower[j][j]
        y.append((rhs[i] - inner(y, lower[i][:i], zero)) / lower[i][i])
    coeff = [zero]*k
    for i in reversed(range(k)):
        col = [row[i] for row in lower[i+1:]]
        coeff[i] = (y[i] - inner(coeff[i+1:], col, zero)) / lower[i][i]
    return tuple(np.asarray(t, dtype=float) for t in (gram, rhs, lower, y, coeff))


def compare(q, a):
    k = q.shape[1]
    gram = np.full((k, k), np.nan)
    lower = np.zeros((k, k))
    rhs, y, r = (np.full(k, np.nan) for _ in range(3))
    normal(q, a, k, gram, rhs, lower, y, r)
    with gmp.context(gmp.ieee(64), round=gmp.RoundToNearest):
        ref = scalar_solve(q, a.tolist())
    for got, want, name in zip((gram, rhs, lower, y, r), ref,
                               ("X", "s", "L", "y", "r"), strict=True):
        identical(got, want, (q.shape, name))


def test_order():
    # A fused multiply-add would give -2^-54 on the first test. Summing
    # from the last index would retain the unit term on the second test.
    x = np.array([-1., 1.+2.**-27])
    y = np.array([1., 1.-2.**-27])
    z = np.array([1., 2.**54, -2.**54])
    if dot(x, y) != 0. or dot(z, np.ones(3)) != 0.:
        raise ArithmeticError("incorrect dot-product order")
    # The perturbed bases make an implicit unit diagonal easy to detect.
    rng = np.random.default_rng(20261222)
    count = 0
    for k in (1, 3, 7, 15, 24, 32):
        for _ in range(5):
            frame = np.linalg.qr(rng.standard_normal((4*k, k)), mode="reduced")[0]
            frame += rng.standard_normal(frame.shape) * (0.02/np.sqrt(k))
            compare(frame, rng.standard_normal(4*k))
            count += 1
    matrices = []
    for archive, key in (("sweep_000.npz", "geometric_2_26"),
                         ("sweep_lauchli.npz", "lauchli_0_16")):
        with np.load(DATA/archive, allow_pickle=False) as f:
            matrices.append(f[key])
    with np.load(DATA/"frames_128_32.npz", allow_pickle=False) as f:
        matrices.extend(variant(f["r0503"], 503, order) for order in ("forward", "reverse"))
    solves = 0
    for a in matrices:
        q, r, w = factor(a, "GSXO")
        ref_q, ref_r, ref_w = mpfr64(a, "GSXO")
        for j in range(1, a.shape[1]):
            compare(q[:, :j], a[:, j])
            solves += 1
        identical(w, ref_w, "before normalization")
        identical(r.diagonal(), ref_r.diagonal(), "normalization divisor")
        identical(q, ref_q, "normalized columns")
    return {"dot_product_controls": 2, "perturbed_bases": count,
            "solves_on_computed_bases": solves, "normalizations": sum(a.shape[1] for a in matrices)}


if __name__ == "__main__":
    print(json.dumps(test_order(), sort_keys=True))
