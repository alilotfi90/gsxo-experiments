"""Run the three comparisons. All results come from freshly computed Q and R."""
import os
for _var in ["OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"]:
    os.environ[_var] = "1"

from concurrent.futures import ProcessPoolExecutor
import csv
import json
import math
from pathlib import Path

import numpy as np

from design import (DATA, RESULTS, MAIN_SEEDS, SPECTRA, SHAPES,
                    designs, digest, families, variant)
from accuracy import errors, parameters
from orthogonalize import METHODS, factor


def write_csv(path, rows):
    with path.open("w", encoding="utf8", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def read_csv(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream))


def measure(a, method, scale=None, keep=False):
    q, r, w = factor(a, method)
    e, f = errors(a, q, r)
    norm2 = lambda b: float(np.linalg.norm(b, 2))
    scale = norm2(a) if scale is None else scale
    gains = np.linalg.norm(a, axis=0)/np.linalg.norm(w, axis=0)
    result = dict(orth=norm2(e), rep=norm2(f)/scale,
                  norm_ratio=float(np.max(gains)), last_ratio=float(gains[-1]),
                  gram_cross=float(np.linalg.norm(e[:-1, -1])),
                  last_w=float(np.linalg.norm(w[:, -1])))
    if keep:
        return result, (q, r, w, e, f)
    return result


def sweep(out):
    rows = []
    with np.load(DATA/"sweep.npz", allow_pickle=False) as z:
        for key in sorted(z.files):
            family, sample, index = key.split("_")
            a = z[key]
            m, n = a.shape
            target = float(10.**(1 + int(index)/2))
            eta, beta, lim = parameters(m, n)
            sv = np.linalg.svd(a, compute_uv=False)
            k = float(sv[0]/sv[-1])
            for method in METHODS:
                vals, (q, r, w, e, f) = measure(a, method, sv[0], True)
                item = dict(key=key, family=family, sample=int(sample), index=int(index),
                            target=target, m=m, n=n, kappa=k, method=method,
                            **vals, scale=float(sv[0]), eta=eta, beta=beta, threshold=lim,
                            inside=int(k <= lim), first_residual=float(np.max(abs(f[0]))),
                            q11=q[0, 0], max_other_first=float(np.max(abs(q[0, 1:]))),
                            tail=float(np.linalg.norm(e[1:, 1:], 2)), q21=q[1, 0],
                            z_norm=float(np.linalg.norm(e[0, 1:])),
                            row2=float(np.linalg.norm(q[1, 1:])))
                if method == "GSXO" and k <= lim:
                    assert vals["orth"] <= 2.5*math.sqrt(n)*eta*k
                    assert vals["rep"] <= math.sqrt(n)*beta
                rows.append(item)
    write_csv(out/"sweep.csv", rows)
    return rows


def bound_block(p):
    _, si, ti, ki = p.stem.split("_")
    m, n = SHAPES[int(si)]
    eta, beta, lim = parameters(m, n)
    target = [100., .01*lim, .5*lim, .95*lim, 2*lim][int(ki)]
    rows = []
    with np.load(p, allow_pickle=False) as z:
        for key in z.files:
            a = z[key]
            sv = np.linalg.svd(a, compute_uv=False)
            k = float(sv[0]/sv[-1])
            vals, (q, r, w, e, f) = measure(a, "GSXO", sv[0], True)
            prefix = [float(np.max(abs(np.linalg.eigvalsh(e[:j, :j]))))
                      for j in range(1, n+1)]
            # Compare the denominators involving kappa(A_j) and kappa(A).
            kr = np.array([np.linalg.cond(a[:, :j], 2) for j in range(1, n+1)])
            base = np.array(prefix)/(2.5*eta*np.sqrt(np.arange(1, n+1)))
            rf = float(np.linalg.norm(f)/np.linalg.norm(a))
            rc = float(np.max(np.linalg.norm(f, axis=0)/np.linalg.norm(a, axis=0)))
            inside = k <= lim
            ratios = dict(orth_ratio=float(max(base/kr)), relaxed=float(max(base/k)),
                          f_ratio=rf/beta, s_ratio=vals["rep"]/(math.sqrt(n)*beta),
                          col_ratio=rc/beta)
            if inside:
                assert max(ratios.values()) <= 1
            row = dict(file=p.name, key=key, m=m, n=n, spectrum=SPECTRA[int(ti)],
                       index=int(ki), target=target, kappa=k, eta=eta, beta=beta,
                       threshold=lim, smallness=k/lim, inside=int(inside), **vals,
                       rf=rf, rc=rc, **{k: v if inside else "" for k, v in ratios.items()},
                       worst=int(np.argmax(base/kr)+1), relaxed_worst=int(np.argmax(base)+1))
            rows.append(row)
    return rows


def pair_block(args):
    m, n, start, stop = args
    rows = []
    with np.load(DATA/f"frames_{m}_{n}.npz", allow_pickle=False) as z:
        for i in range(start, stop):
            u = z[f"r{i:04d}"]
            for group, rho, eps, ordering in designs(m, n, i):
                for kind in ordering:
                    a = variant(u, i, kind, rho, eps)
                    sv = np.linalg.svd(a, compute_uv=False)
                    kappa = float(sv[0]/sv[-1])
                    row = dict(group=group, m=m, n=n, sample=i, stream=MAIN_SEEDS[i % 4],
                               rho=rho, noise=eps, order=kind, kappa=kappa,
                               inside=int(kappa <= parameters(m, n)[2]))
                    for method in ("GSXO", "MGS"):
                        vals, (q, r, w, e, f) = measure(a, method, sv[0], True)
                        if row["inside"] and method == "GSXO":
                            eta, beta, _ = parameters(m, n)
                            assert vals["orth"] <= 2.5*math.sqrt(n)*eta*kappa
                            assert vals["rep"] <= math.sqrt(n)*beta
                        # C is the strictly upper triangular part of Q^T Q.
                        # local measures max |C R0| for the prescribed R0.
                        # R0 is the ideal factor only in the original design.
                        strict = np.triu(e, 1)
                        step = strict[:, 1:] - rho*strict[:, :-1]
                        vals.update(local=float(np.max(np.abs(step))),
                                    cr=float(np.linalg.norm(strict@r, "fro")),
                                    last_alignment=float(abs(np.dot(u[:, -1], q[:, -1]))),
                                    last_cross=float(e[0, -1]))
                        row.update({method[0]+"_"+k: v for k, v in vals.items()})
                    rows.append(row)
    return rows


def stream_csv(path, batches):
    with path.open("w", encoding="utf8", newline="") as f:
        writer = None
        size = 0
        for rows in batches:
            if writer is None:
                writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
                writer.writeheader()
            size += len(rows)
            writer.writerows(rows)
            f.flush()
            if size % 1024 == 0:
                print(path.name, size, flush=True)
    print("Finished", path.name, size, flush=True)
    return size


def run(out, workers=4):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    meta = json.loads((DATA/"inputs.json").read_bytes())
    assert len(meta) == 57 and all(digest(DATA/k) == v["file"] for k, v in meta.items())
    assert len(sweep(out)) == 324
    tasks = [(m, n, i, min(i+32, size)) for m, n, size in families() for i in range(0, size, 32)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        count = stream_csv(out/"bounds.csv", pool.map(bound_block, sorted(DATA.glob("bounds*.npz"))))
        assert count == 6010
        count = stream_csv(out/"paired.csv", pool.map(pair_block, tasks))
        assert count == 58368


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    run(args.out, args.workers)
