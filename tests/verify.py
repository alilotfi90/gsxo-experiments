"""Regression and precision checks. Run from the repository with python tests/verify.py."""
import argparse
import csv
import json
import os
from pathlib import Path
import sys
import tempfile

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[variable] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import gmpy2 as gmp
from hypothesis import given, settings, strategies as st
from hypothesis.configuration import set_hypothesis_home_dir
import mpmath as mp
import numpy as np

from accuracy import errors
from arithmetic import test_order
from design import DATA, RESULTS, bidiagonal, variant
from orthogonalize import METHODS, factor
from precision import certify, single
from reference import mpfr64, scalar64
from replay import check_archive, check_pairs, factors_equal, identical


def random_trials():
    """Full-rank examples with random column order and powers of two."""
    tally = {"examples": 0, "factorizations": 0}

    @settings(max_examples=120, deadline=None, database=None, derandomize=True)
    @given(seed=st.integers(0, 2**32-1), n=st.integers(1, 9), extra=st.integers(0, 10))
    def trial(seed, n, extra):
        rng = np.random.default_rng(seed)
        m = n + extra
        # The leading unpermuted square block is strictly diagonally dominant.
        a = rng.integers(-31, 32, size=(m, n)).astype(float)
        a[:n] += np.eye(n) * (32*n)
        a = np.ldexp(a[:, rng.permutation(n)], rng.integers(-25, 26, n))
        j = int(rng.integers(1, n+1))
        for method in METHODS:
            case = (method, seed, m, n)
            current = factor(a, method)
            factors_equal(current, scalar64(a, method), case)
            factors_equal(current, mpfr64(a, method), case)
            q, r, w = current
            if (np.diag(r) <= 0).any() or np.tril(r, -1).any():
                raise AssertionError(case)
            factors_equal((q[:, :j], r[:j, :j], w[:, :j]), factor(a[:, :j], method), case)
            tally["factorizations"] += 1
        tally["examples"] += 1

    with tempfile.TemporaryDirectory() as temp:
        set_hypothesis_home_dir(temp)
        trial()
    if tally["examples"] != 120:
        raise AssertionError(tally)
    return tally


def special_cases():
    """Exact bidiagonal QR, input rejection, and exact breakdown."""
    count = 0
    for method in METHODS:
        for m, n in ((1, 1), (17, 5), (32, 32)):
            u = np.eye(m, n)
            for rho in (-2., 0., 1.5, 2., 3.):
                a = bidiagonal(u, rho)
                q, r, w = factor(a, method)
                # The expected result may use a different sign for a zero.
                for x, expected in ((q, u), (w, u), (r, a[:n])):
                    np.testing.assert_array_equal(x, expected)
                count += 1
        for a in (np.zeros((2, 1)), np.array([[1., 1.], [0., 0.]])):
            for kernel in (factor, scalar64, mpfr64):
                try:
                    kernel(a, method)
                except ArithmeticError:
                    continue
                raise AssertionError((kernel.__name__, method, "undetected zero vector"))
        for a in (np.zeros((1, 2)), np.ones((2, 0)), np.array([[np.inf]]),
                  np.array([[np.nan]]), np.ones(2)):
            try:
                factor(a, method)
            except ValueError:
                continue
            raise AssertionError((method, "invalid input accepted"))
        # Compare the sign bits of zero as well as the nonzero entries.
        signed = np.array([[-0., 3.], [2., 0.], [-0., -0.]])
        factors_equal(factor(signed, method), mpfr64(signed, method), method)
    return count


def selected():
    """Boundary and sensitivity cases selected independently of the observed errors."""
    for name in ("geometric_0_00", "geometric_1_19", "geometric_2_26",
                 "lauchli_0_15", "lauchli_0_16", "lauchli_0_26"):
        archive = "sweep_lauchli.npz" if name.startswith("lauchli") else "sweep_000.npz"
        with np.load(DATA/archive, allow_pickle=False) as z:
            yield name, z[name], METHODS
    for shape, idx in ((0, 3), (1, 4), (2, 3)):
        for spectrum in (0, 1):
            name = f"bounds_{shape}_{spectrum}_{idx}"
            with np.load(DATA/(name+".npz"), allow_pickle=False) as z:
                yield name+"_r117", z["r117"], ("GSXO",)
    for n, i, rho, noise, orders in (
        (4, 36, 2., 0., ["forward"]),
        (8, 49, 0., 0., ["reverse"]),
        (8, 19, -2., 0., ["forward", "reverse"]),
        (16, 15, 2., 0., ["permute", "powers_two", "decimal", "unit"]),
        (16, 17, 2., 1.e-8, ["forward", "reverse"]),
        (24, 167, 3., 0., ["forward", "reverse"]),
        (32, 503, 2., 0., ["forward", "reverse"]),
    ):
        with np.load(DATA/f"frames_{4*n}_{n}.npz", allow_pickle=False) as z:
            u = z[f"r{i:04d}"]
            for order in orders:
                name = f"n{n}_i{i}_rho{rho:g}_eps{noise:g}_{order}"
                yield name, variant(u, i, order, rho, noise), ("GSXO", "MGS")


def high_precision(out):
    """A rectangular SVD avoids forming the input Gram matrix.

    mpmath converts individual binary64 entries using their exact dyadic values.
    The direct matrix products here are independent of the integer routines.
    """
    rows = []
    count = 0
    with mp.workdps(85):
        for name, a, methods in selected():
            count += 1
            a0 = mp.matrix(a.tolist())
            sv = mp.svd_r(a0, compute_uv=False)
            kappa = sv[0] / sv[a.shape[1]-1]
            for method in methods:
                ref = mpfr64(a, method)
                current = factor(a, method)
                factors_equal(current, ref, (name, method, "MPFR"))
                factors_equal(current, scalar64(a, method), (name, method, "scalar"))
                q, r, _ = ref
                q0, r0 = mp.matrix(q.tolist()), mp.matrix(r.tolist())
                e, f = q0.T*q0 - mp.eye(q0.cols), q0*r0 - a0
                # The direct products must agree after rounding each entry once.
                for x, y, tag in zip(errors(a, q, r), (e, f), ("Gram", "QR")):
                    arr = np.asarray(y.tolist(), dtype=float)
                    identical(x, arr, (name, method, tag))
                orth = max(abs(x) for x in mp.eigsy(e, eigvals_only=True))
                rep = mp.svd_r(f, compute_uv=False)[0] / sv[0]
                ball = certify(single, a, method, False)
                item = dict(case=name, method=method)
                for key, val in (("kappa", kappa), ("orth", orth), ("rep", rep)):
                    ulps = abs(float(val)-ball[key])/np.spacing(float(val))
                    if not ulps <= 1:
                        raise AssertionError((name, method, key, val, ball[key], ulps))
                    item[key] = mp.nstr(val, 32)
                    item[key+"_ulp"] = int(ulps)
                rows.append(item)
            print("Checked MPFR and direct SVD", name, flush=True)
    with (out/"high_precision.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return dict(inputs=count, factorizations=len(rows), digits=85,
                max_ulp=max(row[k+"_ulp"] for row in rows for k in ("kappa", "orth", "rep")))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS/"checks")
    p.add_argument("--quick", action="store_true", help="Run only the small property tests")
    args = p.parse_args()
    summary = dict(special_factorizations=special_cases(), random=random_trials(),
                   mpfr=gmp.mpfr_version())
    print(json.dumps(summary), flush=True)
    if args.quick:
        return
    args.out.mkdir(parents=True, exist_ok=True)
    summary["intermediates"] = test_order()
    summary["direct_svd"] = high_precision(args.out)
    summary["archived"] = check_archive()
    summary["bidiagonal"] = check_pairs()
    text = json.dumps(summary, indent=2, sort_keys=True)
    (args.out/"numerical.json").write_bytes((text+"\n").encode("utf8"))
    print(text)


if __name__ == "__main__":
    main()
