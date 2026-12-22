"""Propagation of MGS inner products in the original column order, rho = 2."""
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
from flint import arb, ctx, fmpz_mat

from accuracy import as_integer
from design import DATA, PRIMARY, RESULTS, bidiagonal
from orthogonalize import factor
from studies import write_csv


def discrepancy(observed, predicted):
    """The vectors have integer entries and the same implicit scale."""
    d = sum(x*x for x in predicted)
    if d == 0:
        raise ArithmeticError("zero denominator in relative discrepancy")
    t = sum((x-y)**2 for x, y in zip(observed, predicted, strict=True))
    z = (arb(t)/d).sqrt()
    if z.rel_accuracy_bits() < 224 or float(z.lower()) != float(z.upper()):
        raise ArithmeticError("insufficient precision to report the norm ratio")
    return float(z), int(t*10**12 < d), int(t*10**20 < 248**2*d)


def products(a, q, r, w):
    """Return integer multiples of Q^T Q - I and Q^T W at a common scale.

    Each column of C holds only the projection coefficients. Thus for j > 1
    the first j-1 rows of each product give the result on the preceding basis.
    """
    n = q.shape[1]
    blocks = [as_integer(x) for x in (a, q, np.triu(r, 1), w)]
    e = max(t for x, t in blocks)
    s = 1 << e
    A, Q, C, W = (x*(1 << (e-t)) for x, t in blocks)
    qt = Q.transpose()
    G = qt*Q
    H = qt*W
    # G, H, B and the shift term below are scaled by s^2.
    B = fmpz_mat(n, n)
    shift = fmpz_mat(n, n)
    ideal = fmpz_mat(n, n)
    for i in range(n):
        for j in range(i, n):
            B[i, j] = -G[i, j]
        B[i, i] += s*s
        if i+1 < n:
            ideal[i, i+1] = -2*s
    for j in range(1, n):
        for i in range(j):
            shift[i, j] = 2*B[i, j-1]
    # Check Q^T w + 2 B e_k = B (r + 2 e_k) + g + Q^T f at scale s^3.
    g = (qt*A)*s - (G+B)*C
    F = (W-A)*s + Q*C
    if (H+shift)*s != B*(C-ideal) + g + qt*F:
        raise ArithmeticError("MGS residual identity failed")
    for i in range(n):
        G[i, i] -= s*s
    return G, H


def diagnostics(a, sample):
    q, r, w = factor(a, "MGS")
    g, h = products(a, q, r, w)
    for k in range(1, a.shape[1]):
        # At j=k+1 the last prediction includes the diagonal defect of q_k.
        prediction = [2*int(g[i, k-1]) for i in range(k)]
        before, w_small, w_last = discrepancy([int(h[i, k]) for i in range(k)], prediction)
        after, q_small = "", ""
        if k > 1:
            after, q_small, _ = discrepancy([int(g[i, k]) for i in range(k-1)],
                                             prediction[:-1])
        yield dict(sample=sample, j=k+1, w_discrepancy=before, q_discrepancy=after,
                   w_lt_1e_minus_6=int(w_small), q_lt_1e_minus_6=q_small, w_lt_248e_minus_10=w_last,
                   last_coefficient_error=abs(r[k-1, k]+2), diagonal_error=abs(r[k, k]-1))


def summarize(rows):
    for j in range(2, 33):
        sample = [row for row in rows if row["j"] == j]
        result = dict(j=j, count=len(sample))
        for letter in ("w", "q"):
            col = letter+"_discrepancy"
            values = [r[col] for r in sample if r[col] != ""]
            result["median_"+col] = np.median(values) if values else ""
            result["max_"+col] = max(values) if values else ""
            result["argmax_"+col] = sample[np.argmax(values)]["sample"] if values else ""
            key = letter+"_lt_1e_minus_6"
            result[key] = sum(r[key] for r in sample) if values else ""
        result["w_lt_248e_minus_10"] = sum(r["w_lt_248e_minus_10"] for r in sample)
        for metric in ("last_coefficient_error", "diagonal_error"):
            result["max_"+metric] = max(r[metric] for r in sample)
        yield result


def run(out=RESULTS):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    with ctx.workprec(256), np.load(DATA/"frames_128_32.npz", allow_pickle=False) as frames:
        for i in range(PRIMARY):
            rows.extend(diagnostics(bidiagonal(frames[f"r{i:04d}"], 2.), i))
    write_csv(out/"propagation.csv", rows)
    write_csv(out/"propagation_summary.csv", list(summarize(rows)))
    print("MGS propagation measured on", len(rows), "columns")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
