"""Check the MGS propagation data by right-looking MGS and independent dot products."""
from argparse import ArgumentParser
from csv import DictReader
from pathlib import Path
from statistics import median
import sys

import gmpy2 as gmp
import numpy as np

from reference import right_looking

ROOT = Path(__file__).resolve().parents[1]


def integer(x):
    p, d = x.as_integer_ratio()
    scale, rem = divmod(2**128, d)
    if rem:
        raise ArithmeticError("increase the fixed scale for this input")
    return p*scale


def check_norm(row, name, diff, prev):
    numerator = diff @ diff
    denominator = 4*(prev @ prev)
    assert denominator > 0
    ratio = gmp.sqrt(gmp.mpfr(numerator)/denominator)
    assert float(ratio) == float(row[name+"_discrepancy"])
    assert int(row[name+"_lt_1e_minus_6"]) == (10**12*numerator < denominator)
    if name == "w":
        assert int(row["w_lt_248e_minus_10"]) == (10**20*numerator < 248**2*denominator)


def check_frame(u, rows):
    a = np.vstack([u[:, 0], *(u[:, j]-2*u[:, j-1] for j in range(1, 32))])
    q, r, w = right_looking(a, False)
    # Each entry of Q and W is represented independently as a Python integer.
    # Form the differences of the columns before computing the dot products.
    Q, W = np.frompyfunc(integer, 1, 1)(np.stack([q, w]))
    for k, row in enumerate(rows, start=1):
        prev = Q[:, :k].T @ Q[:, k-1]
        prev[-1] -= 2**256
        before = Q[:, :k].T @ (W[:, k]-2*Q[:, k-1])
        before[-1] += 2**257
        check_norm(row, "w", before, prev)
        if k > 1:
            after = Q[:, :k-1].T @ (Q[:, k]-2*Q[:, k-1])
            check_norm(row, "q", after, prev[:-1])
        else:
            assert row["q_discrepancy"] == row["q_lt_1e_minus_6"] == ""
        assert abs(r[k-1, k]+2) == float(row["last_coefficient_error"])
        assert abs(r[k, k]-1) == float(row["diagonal_error"])


def check_summary(sample, row):
    assert len(sample) == int(row["count"]) == 1024
    for field in ("last_coefficient_error", "diagonal_error"):
        assert max(float(r[field]) for r in sample) == float(row["max_"+field])
    for name in ("w", "q"):
        key = name+"_discrepancy"
        count = name+"_lt_1e_minus_6"
        if name == "q" and row["j"] == "2":
            assert all(not row[p+key] for p in ("median_", "max_", "argmax_"))
            assert not row[count]
            continue
        data = [float(r[key]) for r in sample]
        assert float(row["median_"+key]) == median(data)
        assert float(row["max_"+key]) == max(data)
        assert int(row["argmax_"+key]) == data.index(max(data))
        assert int(row[count]) == sum(int(r[count]) for r in sample)
    assert int(row["w_lt_248e_minus_10"]) == sum(int(r["w_lt_248e_minus_10"]) for r in sample)


def run(directory):
    with (directory/"propagation.csv").open(newline="") as stream:
        data = list(DictReader(stream))
    with (directory/"propagation_summary.csv").open(newline="") as stream:
        summary = list(DictReader(stream))
    assert len(data) == 1024*31 and len(summary) == 31
    with gmp.context(precision=320), np.load(ROOT/"data/frames_128_32.npz") as frames:
        for i in range(1024):
            rows = data[31*i:31*(i+1)]
            assert all((int(r["sample"]), int(r["j"])) == (i, j)
                       for j, r in enumerate(rows, start=2))
            check_frame(frames[f"r{i:04d}"], rows)
    for j, row in enumerate(summary, start=2):
        assert int(row["j"]) == j
        check_summary(data[j-2::31], row)
    for name, start in (("q", 24), ("w", 25)):
        failures = [int(r["j"]) for r in data if r[name+"_lt_1e_minus_6"] == "0"]
        assert max(failures) + 1 == start
    assert int(summary[-1]["w_lt_248e_minus_10"]) == 1024
    print("Checked 31,744 pre-normalization and 30,720 post-normalization ratios.")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run this check without -O.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=ROOT/"results")
    run(parser.parse_args().directory)
