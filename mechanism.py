"""Last-column experiment on the upper bidiagonal family.

Keep the first n-1 computed columns fixed. Compute both sets of coefficients.
Apply each set by a single matrix-vector product or by successive subtractions.
All factorization operations are binary64. Residuals use exact dyadic products.
"""
from argparse import ArgumentParser
from collections import defaultdict
from math import sqrt, ldexp
from pathlib import Path

from studies import DATA, RESULTS, write_csv

import numpy as np
from flint import fmpz_mat
from numba import njit

from accuracy import as_integer
from design import MAIN_SEEDS, ORDERS, PRIMARY, variant
from orthogonalize import dot, normal, factor

SIZES = (8, 16, 24, 32)
METHODS = ("GSXO", "MGS")
RHO = 2


@njit(cache=True, fastmath=False)
def coefficients(q, a):
    """The two projection rules applied to a single input column."""
    m, k = q.shape
    x = np.empty((k, k))
    s = np.empty(k)
    l = np.zeros((k, k))
    y = np.empty(k)
    r = np.empty((2, k))
    normal(q, a, k, x, s, l, y, r[0])
    w = a.copy()
    for i in range(k):
        r[1, i] = dot(q[:, i], w)
        for j in range(m):
            w[j] = w[j] - r[1, i]*q[j, i]
    return r


@njit(cache=True, fastmath=False)
def subtract(q, a, r, sequential):
    m, k = q.shape
    w = a.copy()
    if sequential:
        for i in range(k):
            for j in range(m):
                w[j] = w[j] - r[i]*q[j, i]
    else:
        for j in range(m):
            w[j] = w[j] - dot(q[j], r)
    return w, w/sqrt(dot(w, w))


def col(x):
    return as_integer(x.reshape(-1, 1))


def norm(z, e):
    """Euclidean norm of 2^(-e) z, rounding after the sum of squares."""
    s = int((z.transpose()*z)[0, 0])
    return ldexp(sqrt(s), -e)


def scale(z, e, p):
    return z*(1 << (p-e))


def check_equal(x, y):
    np.testing.assert_array_equal(x.view(np.uint64), y.view(np.uint64))


def diagnostics(a, sample, order, base):
    q_all, r_all, w_all = factor(a, base)
    q = np.ascontiguousarray(q_all[:, :-1])
    x = a[:, -1].copy()
    m, k = q.shape
    r = coefficients(q, x)
    check_equal(r[METHODS.index(base)], r_all[:-1, -1])

    x0, ex = col(x)
    q0, eq = as_integer(q)
    qt = q0.transpose()
    G = qt*q0
    eg = 2*eq
    s = qt*x0
    es = eq + ex
    # D = I + tril(G,-1) - G. Check positive definiteness by diagonal dominance.
    D = fmpz_mat(k, k)
    for i in range(k):
        assert G[i, i] > sum(abs(G[i, j]) for j in range(k) if j != i)
        for j in range(i, k):
            D[i, j] = -G[i, j]
        D[i, i] += 1 << eg
    last = fmpz_mat([[D[i, k-1]] for i in range(k)])
    exact_w = 1. if order == "forward" else 1/sqrt(sum(RHO**(2*i) for i in range(k+1)))
    for i, coeff in enumerate(METHODS):
        r0, er = col(r[i])
        eh = max(es, eg+er)
        # h = s - G r. With MGS coefficients h = D r + (s - (I+L) r).
        h = scale(s, es, eh) - scale(G*r0, eg+er, eh)
        D_r = scale(D*r0, eg+er, eh)
        delta = scale(s, es, eh) - scale((G+D)*r0, eg+er, eh)
        assert h == D_r + delta
        for sequential in (False, True):
            w, q_new = subtract(q, x, r[i], sequential)
            native = base == coeff and sequential == (base == "MGS")
            if native:
                check_equal(w, w_all[:, -1])
                check_equal(q_new, q_all[:, -1])
            w0, ew = col(w)
            v0, ev = col(q_new)
            ef = max(ew, ex, eq+er)
            f = scale(w0, ew, ef) - scale(x0, ex, ef) + scale(q0*r0, eq+er, ef)
            qtw = qt*w0
            g = qt*f
            assert scale(qtw, eq+ew, eq+ef) == scale(h, eh, eq+ef) + g
            # In the original order, the exact model coefficient is -rho e_k.
            # Its contribution to the MGS projection error is -rho D e_k.
            lead = -RHO*scale(last, eg, eq+ef)
            rem = scale(qtw, eq+ew, eq+ef) - lead
            length = norm(w0, ew)
            cross = norm(qtw, eq+ew)
            yield dict(m=m, n=k+1, sample=sample, stream=MAIN_SEEDS[sample % 4],
                       order=order, basis=base, coefficients=coeff,
                       subtraction="sequential" if sequential else "product",
                       native=int(native), w_norm=length, ideal_w_norm=exact_w,
                       relative_length_error=abs(length/exact_w-1), gain=norm(x0, ex)/length,
                       h=norm(h, eh), qtf=norm(g, eq+ef), qtw=cross, qtv=norm(qt*v0, eq+ev),
                       dr=norm(D_r, eh) if coeff == "MGS" else "",
                       delta=norm(delta, eh) if coeff == "MGS" else "",
                       lead=norm(lead, eq+ef) if coeff == "MGS" and order == "forward" else "",
                       remainder=norm(rem, eq+ef) if coeff == "MGS" and order == "forward" else "")


def summarize(rows):
    groups = defaultdict(list)
    labels = ("m", "n", "order", "basis", "coefficients", "subtraction", "native")
    keys = ("w_norm", "ideal_w_norm", "relative_length_error", "gain", "h", "qtf",
            "qtw", "qtv", "dr", "delta", "lead", "remainder")
    for row in rows:
        groups[tuple(row[key] for key in labels)].append(row)
    output = []
    for values, sample in groups.items():
        for key in keys:
            if sample[0][key] == "":
                continue
            nums = np.array([r[key] for r in sample])
            assert np.isfinite(nums).all()
            output.append(dict(zip(labels, values)) | dict(metric=key, count=len(nums),
                          minimum=nums.min(), p10=np.quantile(nums, .1),
                          median=np.median(nums), p90=np.quantile(nums, .9), maximum=nums.max()))
    return output


def paired_stats(rows):
    """Compare coefficients on the same matrix, basis and subtraction order."""
    groups = defaultdict(lambda: defaultdict(dict))
    labels = ("m", "n", "order", "basis", "subtraction")
    for row in rows:
        pair = groups[tuple(row[key] for key in labels)][row["sample"]]
        assert row["coefficients"] not in pair
        pair[row["coefficients"]] = row
    output = []
    for values, cases in groups.items():
        assert len(cases) == PRIMARY and all(len(pair) == 2 for pair in cases.values())
        ratio = np.array([pair["MGS"]["qtv"]/pair["GSXO"]["qtv"]
                          for pair in cases.values()])
        assert np.isfinite(ratio).all()
        original_order = values[2] == "forward"
        rel = [pair["MGS"]["remainder"]/pair["MGS"]["lead"]
               for pair in cases.values()] if original_order else []
        output.append(dict(zip(labels, values)) | dict(
            count=len(cases), gsxo_smaller=int(sum(ratio > 1)), mgs_smaller=int(sum(ratio < 1)),
            ties=int(sum(ratio == 1)), p10=np.quantile(ratio, .1), median=np.median(ratio),
            p90=np.quantile(ratio, .9), max_relative_remainder=max(rel) if rel else ""))
    return output


def run(out=RESULTS):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for n in SIZES:
        m = 4*n
        with np.load(DATA/f"frames_{m}_{n}.npz", allow_pickle=False) as frames:
            for i in range(PRIMARY):
                u = frames[f"r{i:04d}"]
                for order in ORDERS:
                    a = variant(u, i, order, rho=RHO)
                    for method in METHODS:
                        rows.extend(diagnostics(a, i, order, method))
        print("Last column", m, n, "complete", flush=True)
    assert len(rows) == len(SIZES)*PRIMARY*len(ORDERS)*len(METHODS)*4
    write_csv(out/"mechanism.csv", rows)
    write_csv(out/"mechanism_summary.csv", summarize(rows))
    write_csv(out/"mechanism_pairs.csv", paired_stats(rows))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
