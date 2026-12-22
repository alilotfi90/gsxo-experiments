"""Reevaluate on the actual binary64 data with exact integers and Arb balls.

The primary CSV retains routine binary64 norm and SVD estimates for comparison.
This second evaluation does not form binary64 Gram or residual products.
"""
from studies import (DATA, RESULTS, ProcessPoolExecutor, factor,
                     families, designs, variant, read_csv, write_csv, METHODS)
from pathlib import Path
from design import sweep_files, SWEEP_PAIRS
import hashlib
import numpy as np
from flint import arb, arb_mat, fmpz_mat, ctx
from accuracy import as_integer, diagnostics


def pars(m, n):
    u = arb(1)/2**53
    gamma = lambda i: i*u/(1-i*u)
    eta = n*(gamma(m)+(1+gamma(m))*gamma(3*n+1)/(1-gamma(n+1)))
    beta = arb(4)/3*arb(n).sqrt()*gamma(n)+arb(21)/10*u
    return eta, beta, 1/(10*arb(n).sqrt()*eta)


def spectrum(mat, positive):
    if not positive:
        # QR can reproduce several columns exactly. An identically zero row
        # and matching column of a symmetric error matrix contribute only a
        # zero eigenvalue. Remove them before isolating its nonzero spectrum.
        indices = [i for i in range(mat.nrows())
                   if mat[i, i] or any(mat[i, j] for j in range(mat.ncols()))]
        if not indices:
            return arb(0)
        if len(indices) < mat.nrows():
            mat = fmpz_mat([[mat[i, j] for j in indices] for i in indices])
    if mat.nrows() == 1:
        val = arb(mat[0, 0])
        return (val, val) if positive else abs(val)
    try:
        eig = arb_mat(mat).eig(multiple=True)
    except ValueError:
        # An independent eigensolver is useful when zero has multiplicity > 1.
        eig = arb_mat(mat).eig(multiple=True, algorithm="rump")
    if not all(t.imag.contains(0) and t.real.is_finite() for t in eig):
        raise ValueError("failed to enclose a real symmetric spectrum")
    lo = hi = eig[0].real
    for y in eig[1:]:
        lo, hi = lo.min(y.real), hi.max(y.real)
    if positive:
        if not lo > 0:
            raise ValueError("smallest singular value not resolved")
        return lo, hi
    return abs(lo).max(abs(hi))


def cut(mat, j):
    if j == mat.nrows():
        return mat
    return fmpz_mat([row[:j] for row in mat.tolist()[:j]])


def cond(A):
    lo, hi = spectrum(A, True)
    return (hi/lo).sqrt(), hi


def exact_input(a):
    ai, ea = as_integer(a)
    gram = ai.transpose()*ai
    k, largest = cond(gram)
    return gram, ea, k, largest


def values(a, method, inp, prefix):
    m, n = a.shape
    A, ea, k, largest = inp
    eta, beta, lim = pars(m, n)
    assert k < lim or k > lim
    q, r, w = factor(a, method)
    E, eg, F, ef = diagnostics(a, q, r)
    # All entries of E, F, A and H are exact integers before rescaling.
    H = F.transpose()*F
    rat = arb(2)**(ea-ef)
    orth = spectrum(E, False)/arb(2)**eg
    rep = (spectrum(H, False)/largest).sqrt()*rat
    result = dict(kappa=k, orth=orth, rep=rep, threshold=lim)
    if method == "GSXO" and k < lim:
        assert orth < 5*arb(n).sqrt()*eta*k/2 and rep < arb(n).sqrt()*beta
    if prefix and k < lim:
        rf = (arb(sum(H[j, j] for j in range(n))) /
              sum(A[j, j] for j in range(n))).sqrt()*rat
        rc = arb(0)
        for j in range(n):
            rc = rc.max(arb(H[j, j])/A[j, j])
        rc = rc.sqrt()*rat
        sharp, relaxed = arb(0), arb(0)
        for j in range(1, n+1):
            ell = spectrum(cut(E, j), False)/arb(2)**eg if j < n else orth
            kj = cond(cut(A, j))[0] if j < n else k
            base = 2*ell/(5*arb(j).sqrt()*eta)
            sharp, relaxed = sharp.max(base/kj), relaxed.max(base/k)
        result.update(orth_ratio=sharp, relaxed=relaxed, col_ratio=rc/beta,
                      f_ratio=rf/beta, s_ratio=rep/(arb(n).sqrt()*beta))
        assert all(t < 1 for name, t in result.items() if 'ratio' in name or name == 'relaxed')
    return result


def certify(calc, *args):
    for bits in (224, 320, 448, 640, 896):
        ctx.prec = bits
        try:
            result = calc(*args)
            acc = min((t.rel_accuracy_bits() for t in result.values() if t != 0),
                      default=bits)
            if acc >= 70:
                return dict(**{k: float(v) for k, v in result.items()},
                            bits=bits, min_accuracy=acc)
        except ValueError:
            continue
    raise ArithmeticError("insufficient precision in ball evaluation")


def single(a, method, prefix):
    return values(a, method, exact_input(a), prefix)


def comparison(a):
    inp = exact_input(a)
    result = {}
    for method in METHODS:
        v = values(a, method, inp, False)
        result.update(kappa=v["kappa"], threshold=v["threshold"])
        for error in ("orth", "rep"):
            result[method + "_" + error] = v[error]
    return result


def paired(a):
    inp = exact_input(a)
    g = values(a, "GSXO", inp, False)
    m = values(a, "MGS", inp, False)
    return dict(kappa=g["kappa"], G_orth=g["orth"], G_rep=g["rep"],
                M_orth=m["orth"], M_rep=m["rep"], threshold=g["threshold"])


def part(args):
    out, filename, first, stop = args
    tmp = out/f"{filename}_{first}_{stop}.csv"
    if tmp.exists():
        return tmp
    rows = []
    with np.load(DATA/filename, allow_pickle=False) as z:
        for i in range(first, stop):
            key = z.files[i]
            raw = z[key]
            if filename.startswith("bounds"):
                check = certify(single, raw, 'GSXO', True)
                row = dict(file=filename, key=key, **check)
                for name in ("orth_ratio", "relaxed", "col_ratio", "f_ratio", "s_ratio"):
                    row.setdefault(name, "")
                rows.append(row)
            elif filename.startswith("sweep_"):
                c = certify(comparison, raw)
                for method in METHODS:
                    rows.append(dict(key=key, method=method, kappa=c["kappa"],
                                     orth=c[method+"_orth"], rep=c[method+"_rep"],
                                     threshold=c["threshold"], bits=c["bits"],
                                     min_accuracy=c["min_accuracy"]))
            else:
                m, n = raw.shape
                assert key == f"r{i:04d}"
                for group, rho, eps, orders in designs(m, n, i):
                    for order in orders:
                        a = variant(raw, i, order, rho, eps)
                        check = certify(paired, a)
                        rows.append(dict(group=group, m=m, n=n, sample=i, rho=rho, noise=eps,
                                         order=order, input_sha256=hashlib.sha256(
                                             a.astype("<f8", copy=False).tobytes()).hexdigest(),
                                         **check))
    write_csv(tmp.with_suffix(".partial"), rows)
    tmp.with_suffix(".partial").replace(tmp)
    return tmp


def run(out=RESULTS, workers=4, kinds=("sweep", "bounds", "paired")):
    """Use a new output directory for a full independent run."""
    out = Path(out)
    work = out/"precision_parts"
    work.mkdir(parents=True, exist_ok=True)
    tasks = {}
    tasks["sweep"] = [(name, i, min(i+6, count)) for name in sweep_files()
                      for count in [27 if name == "sweep_lauchli.npz" else 540]
                      for i in range(0, count, 6)]
    tasks["bounds"] = [(p.name, i, min(i+10, count))
                       for p in sorted(DATA.glob("bounds*.npz"))
                       for count in [1 if p.name.startswith("bounds_3_") else 200]
                       for i in range(0, count, 10)]
    tasks["paired"] = [(f"frames_{m}_{n}.npz", i, min(i+8, size))
                       for m, n, size in families() for i in range(0, size, 8)]
    from concurrent.futures import as_completed
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for kind in kinds:
            todo = [pool.submit(part, (work, *t)) for t in tasks[kind]]
            for i, job in enumerate(as_completed(todo), 1):
                job.result()
                if i % 25 == 0 or i == len(todo):
                    print(kind, i, 'of', len(todo), flush=True)
            rows = [row for job in todo for row in read_csv(job.result())]
            if kind == "sweep":
                rows.sort(key=lambda r: (r["key"], METHODS.index(r["method"])))
            assert len(rows) == dict(bounds=6010, paired=58368, sweep=27*(SWEEP_PAIRS+1)*len(METHODS))[kind]
            write_csv(out/f"precise_{kind}.csv", rows)
            print(kind, len(rows), 'rows. Minimum accuracy',
                  min(int(r['min_accuracy']) for r in rows), flush=True)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--kinds", nargs="+", default=["sweep", "bounds", "paired"])
    args = p.parse_args()
    run(args.out, args.workers, args.kinds)
