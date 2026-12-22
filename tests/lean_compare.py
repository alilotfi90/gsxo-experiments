"""Compare the Lean executable and Section 4 factorizations bit for bit."""
import argparse
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from orthogonalize import METHODS, factor

SEED = 20261222
RHO = {"half": 0.5, "two": 2.0, "negative": -2.0, "three": 3.0}


def random_cases():
    """Keep n small because the function-valued Lean loops recompute entries."""
    rng = np.random.Generator(np.random.PCG64(SEED))
    for i in range(24):
        n = 1 + i % 4
        m = n + i // 4
        a = rng.standard_normal((m, n))
        yield f"dense_{i}", a
        yield f"scaled_{i}", np.ldexp(a, rng.integers(-18, 19, n))
        if n > 1:
            b = a.copy()
            b[:, -1] = a[:, 0] + np.ldexp(a[:, -1], -25)
            yield f"close_{i}", b
    for n in (2, 3, 4):
        for i in range(3):
            u = np.linalg.qr(rng.standard_normal((4*n, n)), mode="reduced")[0]
            a = u.copy()
            a[:, 1:] -= 2*u[:, :-1]
            yield f"bidiagonal_{n}_{i}", a
            yield f"reversed_{n}_{i}", a[:, ::-1]


def record(name, a):
    m, n = a.shape
    values = a.ravel(order="F").view(np.uint64)
    return f"{name} {m} {n} " + " ".join(map(str, values))


def decode(line):
    name, method, m, n, *words = line.split()
    m, n = int(m), int(n)
    data = np.array(words, dtype=np.uint64).view(np.float64)
    if not np.isfinite(data).all() or len(data) != 3*m*n+n*n:
        raise ValueError(f"Invalid output for {name}, {method}")
    aa, qq, rr, ww = np.split(data, [m*n, 2*m*n, 2*m*n+n*n])
    return name, method, tuple(x.reshape((-1, n), order="F") for x in (aa, qq, rr, ww))


def identical(label, a, b):
    if not np.array_equal(a.view(np.uint64), b.view(np.uint64)):
        raise AssertionError(f"Bit mismatch in {label}")


def known_factorization(name, a, q, r, w):
    """A 4 by 4 Hadamard matrix over two with four rows of zeros appended."""
    h = np.array([[1., 1., 1., 1.], [1., -1., 1., -1.],
                  [1., 1., -1., -1.], [1., -1., -1., 1.]])
    u = np.vstack([h/2, np.zeros((4, 4))])
    d = np.eye(4) - RHO[name]*np.eye(4, k=1)
    for actual, expected in zip((a, q, r, w), (u@d, u, d, u)):
        np.testing.assert_array_equal(actual, expected)


def verify(executable):
    supplied = dict(random_cases())
    generated = set(RHO) | {k+"_rev" for k in RHO} | {"singleton", "row"}
    expected = {(s, m) for s in set(supplied) | generated for m in METHODS}
    with tempfile.TemporaryDirectory() as folder:
        inputs = Path(folder)/"inputs.txt"
        inputs.write_bytes("".join(record(k, a)+"\n" for k, a in supplied.items()).encode())
        p = subprocess.run([str(executable.resolve()), str(inputs)], capture_output=True,
                           timeout=600, check=True, text=True, encoding="utf8")
    counts = Counter()
    words = known = 0
    for line in p.stdout.splitlines():
        name, method, values = decode(line)
        a, q, r, w = values
        expected.remove((name, method))
        if name in supplied:
            identical(name+" input", a, supplied[name])
        if name in RHO:
            known_factorization(name, *values)
            known += 1
        actual = factor(a, method)
        for key, x, y in zip(("Q", "R", "W"), (q, r, w), actual, strict=True):
            identical(f"{name} {method} {key}", x, y)
            words += x.size
        counts[method] += 1
    if expected:
        raise AssertionError(f"Cases missing from Lean output: {sorted(expected)}")
    return dict(status="PASS", seed=SEED, generated_in_lean=len(generated),
                supplied_to_lean=len(supplied), factorizations=dict(counts),
                known_factorizations=known, compared_binary64_entries=words,
                output_sha256=sha256(p.stdout.encode()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    binary = "cases.exe" if os.name == "nt" else "cases"
    parser.add_argument("--exe", type=Path, default=ROOT/"formal/.lake/build/bin"/binary)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    result = json.dumps(verify(args.exe), indent=2, sort_keys=True)
    if args.out:
        args.out.write_bytes((result+"\n").encode())
    print(result)
