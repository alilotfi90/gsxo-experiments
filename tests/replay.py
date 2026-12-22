"""Compare current factors with archived checksums and independent algorithms."""
import hashlib
import json
from pathlib import Path

import numpy as np

from design import DATA, designs, families, variant
from orthogonalize import factor
from reference import right_looking, scalar64


def identical(a, b, name):
    if a.dtype != b.dtype or a.shape != b.shape:
        raise AssertionError((name, a.dtype, b.dtype, a.shape, b.shape))
    mask = a.view(np.uint64) != b.view(np.uint64)
    if mask.any():
        index = tuple(map(int, np.argwhere(mask)[0]))
        raise AssertionError((name, index, a[index].hex(), b[index].hex()))


def factors_equal(current, ref, case):
    for x, y, name in zip(current, ref, ("Q", "R", "W"), strict=True):
        identical(x, y, (case, name))


def add(h, x):
    h.update(np.asarray(x.shape, dtype="<u8").tobytes())
    h.update(x.astype("<f8", copy=False).tobytes("C"))


def archived_inputs(filename):
    """Use the first three Gaussian pairs and all deterministic targets for the old hashes."""
    filenames = ("sweep_000.npz", "sweep_lauchli.npz") if filename == "sweep.npz" else (filename,)
    for name in filenames:
        with np.load(DATA/name, allow_pickle=False) as z:
            for key in sorted(z.files):
                if name == "sweep_000.npz" and int(key.split("_")[1]) >= 3:
                    continue
                yield key, z[key]


def check_archive():
    expected = json.loads(Path(__file__).with_name("archived_hashes.json").read_bytes())
    count = {"inputs": 0, "pairs": 0, "GSXO": 0, "MGS": 0, "CGS": 0}
    for filename, methods in expected.items():
        digests = {name: hashlib.sha256() for name in methods}
        for key, a in archived_inputs(filename):
            count["inputs"] += 1
            for method in methods:
                current = factor(a, method)
                if method == "CGS":
                    ref = scalar64(a, method)
                else:
                    ref = right_looking(a.T.copy(), method == "GSXO")
                factors_equal(current, ref, (filename, key, method))
                count["pairs"] += 1
                count[method] += 1
                add(digests[method], current[0])
                add(digests[method], current[1])
        for method, h in digests.items():
            if h.hexdigest() != methods[method]:
                raise AssertionError((filename, method, h.hexdigest()))
    if count["inputs"] != 6118 or count["pairs"] != 6334:
        raise AssertionError(count)
    return count


def check_pairs():
    counts = {"inputs": 0, "pairs": 0}
    digests = {m: hashlib.sha256() for m in ("GSXO", "MGS")}
    for m, n, size in families():
        with np.load(DATA/f"frames_{m}_{n}.npz", allow_pickle=False) as z:
            for i in range(size):
                u = z[f"r{i:04d}"]
                for group, rho, eps, orders in designs(m, n, i):
                    for name in orders:
                        a = variant(u, i, name, rho, eps)
                        if name == "reverse":
                            identical(a[:, ::-1], original, (m, n, i, group, rho, eps))
                        elif name == "forward":
                            original = a
                        for method in digests:
                            current = factor(a, method)
                            ref = right_looking(a.T.copy(), method == "GSXO")
                            case = (m, n, i, group, name, rho, eps, method)
                            factors_equal(current, ref, case)
                            for x in current:
                                add(digests[method], x)
                            counts["pairs"] += 1
                        counts["inputs"] += 1
            print("Matched independent factors", m, n, counts["inputs"], flush=True)
    if counts["inputs"] != 58368 or counts["pairs"] != 116736:
        raise AssertionError(counts)
    counts.update({m + "_qrw_sha256": h.hexdigest() for m, h in digests.items()})
    return counts
