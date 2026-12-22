"""Deterministic matrix generators. Archive binary64 arrays to isolate QR variation."""
import hashlib
import json
from functools import lru_cache
from pathlib import Path

import numpy as np

from accuracy import parameters

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
FIGS = ROOT / "figures"
SPECTRA = ("geometric", "single_small")
SHAPES = [(32, 8), (64, 16), (96, 24), (1000, 100)]
DIMENSIONS = (4, 8, 12, 16, 20, 24, 28, 32)
SWEEP_PAIRS = 200
PRIMARY = 1024
AUXILIARY = 256
MAIN_SEEDS = (20261221, 20261222, 20261223, 20261224)
# Fixed independent seed streams indexed by design, shape, replicate.
EXTRA = [(32, 32, 256), (64, 32, 256), (256, 32, 256), (128, 16, 256),
         (160, 40, 128), (192, 48, 128), (224, 56, 128), (256, 64, 128)]
RHOS = (0., .5, 1., 1.25, 1.5, 1.75, 2., 2.25, 2.5, 3., -2.)
NOISE = (1.e-16, 1.e-12, 1.e-10, 1.e-8, 1.e-4, 1.e-2)
ORDERS = ("forward", "reverse")
VARIANTS = ("permute", "rotate", "odd_even", "powers_two", "decimal", "unit")
UROUND = 2.0**-53


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def write_json(p, obj):
    p.write_text(json.dumps(obj, indent=2, allow_nan=False, sort_keys=True) + "\n",
                 encoding="utf8")


def frame(rng, m, n, positive=True):
    q, r = np.linalg.qr(rng.standard_normal((m, n)), mode="reduced")
    return q * np.where(np.diag(r) < 0., -1., 1.) if positive else q


def sweep():
    """The sweep predates the positive-diagonal convention of the other studies."""
    for fam in ("geometric", "lauchli"):
        seeds = range(20261105, 20261105 + SWEEP_PAIRS) if fam == "geometric" else [None]
        for sample, seed in enumerate(seeds):
            if seed is not None:
                rng = np.random.default_rng(seed)
                u = frame(rng, 96, 24, False)
                v = frame(rng, 24, 24, False)
            for i, exponent in enumerate(np.linspace(1, 14, 27)):
                target = 10**exponent
                if seed is not None:
                    a = (u*np.geomspace(1, 1/target, 24)) @ v.T
                else:
                    mu = float(np.sqrt(24/(target*target-1)))
                    a = np.vstack((np.ones((1, 24)), mu*np.eye(24))) / np.sqrt(24+mu*mu)
                yield f"{fam}_{sample}_{i:02d}", a


def bounds():
    for si, (m, n) in enumerate(SHAPES):
        lim = parameters(m, n)[2]
        for ti in range(2):
            for ki, target in enumerate((100., .01*lim, .5*lim, .95*lim, 2*lim)):
                count = 1 if n == 100 else 200
                block = {}
                for i in range(count):
                    seed = ([20261111, 1000100, ti, ki] if n == 100
                            else [20261111, 1006000, si, ti, ki, i])
                    rng = np.random.default_rng(np.random.SeedSequence(seed))
                    u = frame(rng, m, n)
                    v = frame(rng, n, n)
                    s = np.geomspace(1, 1/target, n) if ti == 0 else np.r_[np.ones(n-1), 1/target]
                    block[f"r{i:03d}"] = (u*s) @ v.T
                yield f"bounds_{si}_{ti}_{ki}.npz", block


def rng_for(m, n, i, stream=0):
    return np.random.default_rng(np.random.SeedSequence(
        [MAIN_SEEDS[i % 4], 10092026, m, n, i // 4, stream]))


def families():
    for n in DIMENSIONS:
        yield 4*n, n, PRIMARY
    yield from EXTRA


def sweep_files():
    return [f"sweep_{i:03d}.npz" for i in range(0, SWEEP_PAIRS, 20)] + ["sweep_lauchli.npz"]


def sweep_blocks():
    from itertools import islice
    inputs = sweep()
    for filename in sweep_files():
        count = 27 if filename == "sweep_lauchli.npz" else 20 * 27
        block = dict(islice(inputs, count))
        assert len(block) == count
        yield filename, block
    assert next(inputs, None) is None


def sweep_inputs():
    for filename in sweep_files():
        with np.load(DATA/filename, allow_pickle=False) as block:
            for key in block.files:
                yield key, block[key]


def blocks():
    yield from sweep_blocks()
    yield from bounds()
    for m, n, size in families():
        yield f"frames_{m}_{n}.npz", {f"r{i:04d}": frame(rng_for(m, n, i), m, n)
                                          for i in range(size)}


def arrays_hash(arrays):
    h = hashlib.sha256()
    for name, a in sorted(arrays.items()):
        h.update(name.encode())
        h.update(str(a.shape).encode())
        h.update(a.astype("<f8", copy=False).tobytes("C"))
    return h.hexdigest()


def generate(directory, replace=False):
    directory = Path(directory)
    if directory.exists() and list(directory.glob("*.npz")) and not replace:
        raise FileExistsError("Use an empty folder to generate a second copy of the data")
    directory.mkdir(exist_ok=True, parents=True)
    hashes = {}
    for name, arrays in blocks():
        p = directory/name
        np.savez_compressed(p, **arrays)
        hashes[name] = dict(file=digest(p), arrays=arrays_hash(arrays), count=len(arrays))
        print("Generated", name, len(arrays), flush=True)
    write_json(directory/"inputs.json", hashes)


def bidiagonal(u, rho):
    a = u.copy()
    a[:, 1:] = u[:, 1:] - rho*u[:, :-1]
    return a


def modifiers(u, i):
    """Quantities used in the paired controls. Evaluate on the unperturbed input."""
    m, n = u.shape
    a = bidiagonal(u, 2.)
    z = rng_for(m, n, i, 1).standard_normal((m, n))
    coeff = [eps*np.linalg.norm(a)/np.linalg.norm(z) for eps in NOISE]
    return dict(z=z, coeff=coeff, perm=rng_for(m, n, i, 2).permutation(n),
                powers=rng_for(m, n, i, 3).integers(-12, 13, n),
                decimal=10**rng_for(m, n, i, 4).uniform(-3, 3, n),
                norms=np.linalg.norm(a, axis=0))


def controls():
    for n in (8, 16, 24, 32):
        with np.load(DATA/f"frames_{4*n}_{n}.npz") as f:
            data = [modifiers(f[f"r{i:04d}"], i) for i in range(AUXILIARY)]
        yield f"controls_{4*n}_{n}.npz", {k: np.stack([d[k] for d in data]) for k in data[0]}


@lru_cache(maxsize=4)
def _controls(m, n):
    # Store the perturbation directions and multipliers to avoid differences
    # between implementations of the norm, random sampler and power function.
    with np.load(DATA/f"controls_{m}_{n}.npz") as f:
        return dict(f)


def variant(u, i, kind, rho=2., noise=0.):
    """Apply the controls for stored frame i, with the indicated column order."""
    m, n = u.shape
    a = bidiagonal(u, rho)
    if noise or kind in VARIANTS:
        if rho != 2. or not (0 <= i < AUXILIARY):
            raise ValueError("The paired controls require rho=2 and a matching frame")
        c = _controls(m, n)
    if noise:
        a += c["coeff"][i, NOISE.index(noise)]*c["z"][i]
    if kind == "reverse":
        a = a[:, ::-1]
    elif kind == "permute":
        a = a[:, c["perm"][i]]
    elif kind == "odd_even":
        a = np.column_stack((a[:, 0::2], a[:, 1::2]))
    elif kind == "rotate":
        a = np.roll(a, -1, axis=1)
    elif kind == "powers_two":
        a = np.ldexp(a, c["powers"][i])
    elif kind == "decimal":
        a *= c["decimal"][i]
    elif kind == "unit":
        a /= c["norms"][i]
    elif kind != "forward":
        raise ValueError(kind)
    return np.ascontiguousarray(a)


def designs(m, n, i):
    if n in DIMENSIONS and m == 4*n:
        yield "primary", 2., 0., ORDERS
        if n in (8, 16, 24, 32) and i < AUXILIARY:
            for rho in RHOS:
                if rho != 2.:
                    yield "rho", rho, 0., ORDERS
            yield "variant", 2., 0., VARIANTS
            for eps in NOISE:
                yield "perturb", 2., eps, ORDERS
    else:
        yield "size", 2., 0., ORDERS
