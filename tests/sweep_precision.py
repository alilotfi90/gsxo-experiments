"""Replay Section 4.1 and check selected spectra by direct high-precision SVD."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[name] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from flint import arb, ctx
import mpmath as mp
import numpy as np

from accuracy import errors
from design import DATA, RESULTS, sweep_files
from orthogonalize import METHODS, factor
from precision import certify, single
from reference import mpfr64, right_looking, scalar64
from replay import add, factors_equal, identical
from studies import write_csv


DIGITS = 110
METRICS = ("kappa", "orth", "rep", "threshold")
# A different random frame at every target. The three Lauchli cases bracket
# the change at 10^9 and include the largest target.
SELECTED = {f"geometric_{3 + (73*i) % 197}_{i:02d}" for i in range(27)}
SELECTED.update(f"lauchli_0_{i:02d}" for i in (15, 16, 26))


def enclosures(a, method):
    """Retain the Arb intervals before conversion of their midpoints to double."""
    for bits in (448, 640, 896):
        with ctx.workprec(bits):
            try:
                values = single(a, method, False)
            except ValueError:
                continue
            if min(v.rel_accuracy_bits() for v in values.values()) >= 300:
                return values, bits
    raise ArithmeticError("Insufficient accuracy in the spectral enclosures")


def spectra(key, a):
    """Compute the norms from the MPFR replay of the binary64 operations."""
    m, n = a.shape
    a0 = mp.matrix(a.tolist())
    sv = mp.svd_r(a0, compute_uv=False)
    kappa = sv[0]/sv[n-1]
    gamma = lambda i: mp.mpf(i)/(2**53-i)
    eta = n*(gamma(m)+(1+gamma(m))*gamma(3*n+1)/(1-gamma(n+1)))
    threshold = 1/(10*mp.sqrt(n)*eta)
    for method in METHODS:
        replay = mpfr64(a, method)
        factors_equal(factor(a, method), replay, (key, method, "MPFR"))
        q, r, _ = replay
        q0, r0 = mp.matrix(q.tolist()), mp.matrix(r.tolist())
        e = q0.T*q0 - mp.eye(n)
        f = q0*r0 - a0
        for exact, direct, name in zip(errors(a, q, r), (e, f), ("Gram", "QR"), strict=True):
            identical(exact, np.array(direct.tolist(), dtype=float), (key, method, name))
        orth = max(abs(x) for x in mp.eigsy(e, eigvals_only=True))
        rep = mp.svd_r(f, compute_uv=False)[0]/sv[0]
        rounded = certify(single, a, method, False)
        balls, bits = enclosures(a, method)
        row = dict(key=key, method=method, arb_bits=bits)
        for name, value in zip(METRICS, (kappa, orth, rep, threshold), strict=True):
            # Compare both the value used in the sweep and an unrounded ball.
            ulp = abs(float(value)-rounded[name])/np.spacing(float(value))
            row[name] = mp.nstr(value, DIGITS)
            with ctx.workprec(bits):
                relative = abs(arb(row[name])/balls[name]-1)
                if not (ulp <= 1 and relative < arb("1e-85")):
                    raise AssertionError((key, method, name, ulp, relative))
            row[name+"_ulp"] = int(ulp)
        yield row


def replay_sweep():
    """Check every stored input once, including the signs of zero entries."""
    expected = {f"geometric_{s}_{i:02d}" for s in range(200) for i in range(27)}
    expected.update(f"lauchli_0_{i:02d}" for i in range(27))
    digests = {m: hashlib.sha256() for m in METHODS}
    selected = {}
    unique = set()
    for filename in sweep_files():
        with np.load(DATA/filename, allow_pickle=False) as source:
            for key in sorted(source.files):
                expected.remove(key)
                a = source[key]
                shape = (96, 24) if key.startswith("geometric_") else (25, 24)
                if a.shape != shape or a.dtype != np.float64:
                    raise AssertionError((key, a.shape, a.dtype))
                unique.add(hashlib.sha256(a.tobytes()).digest())
                if key in SELECTED:
                    selected[key] = a
                for method in METHODS:
                    current = factor(a, method)
                    ref = (scalar64(a, method) if method == "CGS"
                           else right_looking(a.T.copy(), method == "GSXO"))
                    factors_equal(current, ref, (key, method))
                    for x in current:
                        add(digests[method], x)
        print("Matched Q, R, W", filename, flush=True)
    if expected or len(unique) != 5427 or set(selected) != SELECTED:
        raise AssertionError((expected, len(unique), SELECTED-set(selected)))
    summary = dict(inputs=len(unique), factorizations=len(unique)*len(METHODS),
                   qrw_sha256={m: h.hexdigest() for m, h in digests.items()})
    return summary, selected


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path, nargs="?", default=RESULTS/"checks")
    out = p.parse_args().out
    summary, selected = replay_sweep()
    rows = []
    with mp.workdps(DIGITS):
        for key, a in sorted(selected.items()):
            rows.extend(spectra(key, a))
            print("Checked MPFR, SVD and Arb", key, flush=True)
    summary["direct"] = dict(inputs=len(selected), factorizations=len(rows),
                             digits=DIGITS, relative_tolerance="1e-85",
                             max_ulp={m: max(r[m+"_ulp"] for r in rows) for m in METRICS})
    out.mkdir(parents=True, exist_ok=True)
    write_csv(out/"sweep_precision.csv", rows)
    text = json.dumps(summary, sort_keys=True, indent=2)
    (out/"sweep_precision.json").write_bytes((text+"\n").encode())
    print(text)


if __name__ == "__main__":
    main()
