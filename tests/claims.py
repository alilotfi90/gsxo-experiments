"""Regression tests for the values printed in the numerical section."""
import csv
import math
import os
from pathlib import Path
from statistics import median
import sys

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from flint import ctx
from precision import spectrum, cond, cut, exact_input, pars
from accuracy import diagnostics
from design import DATA, RESULTS
from orthogonalize import factor
from studies import read_csv, write_csv


def match(x, target, digits=3):
    if float(f"{x:.{digits}g}") != target:
        raise AssertionError((x, target, digits))


def maxima(data):
    """Check all leading blocks of the eight maximizing matrices from scratch."""
    ctx.prec = 224
    items = []
    groups = read_csv(data/"table.csv")
    checks = []
    for r in groups:
        file, key = r["orth_ratio_id"].split(":")
        with np.load(DATA/file) as z:
            a = z[key]
        q, u, _ = factor(a, "GSXO")
        g, eg, _, _ = diagnostics(a, q, u)
        G, _, _, _ = exact_input(a)
        eta = pars(*a.shape)[0]
        vals = []
        for j in range(1, a.shape[1]+1):
            e = spectrum(cut(g, j), False)/2**eg
            k = cond(cut(G, j))[0]
            score = 2*e/(5*eta*math.sqrt(j)*k)
            vals.append(float(score))
        order = np.argsort(vals)
        best = int(order[-1])+1
        assert best == int(r["j"])
        assert math.isclose(max(vals), float(r["orth_ratio"]), rel_tol=5e-15)
        checks.append(best)
        items.append(dict(input=r["orth_ratio_id"], argmax=best, ratio=max(vals),
                          next_largest=vals[order[-2]]))
    assert len(items) == 8 and checks.count(1) == 7
    write_csv(data/"checks"/"maximizers.csv", items)


def values(data):
    b = read_csv(data/"precise_bounds.csv")
    assert len(b) == 6010
    inside = [r for r in b if float(r["kappa"]) <= float(r["threshold"])]
    outside = [r for r in b if float(r["kappa"]) > float(r["threshold"])]
    assert len(inside) == 4808 and len(outside) == 1202
    assert max(float(r["orth_ratio"]) for r in inside) < .006
    match(max(float(r["rep"]) for r in outside), 1.71e-16)
    match(max(float(r["orth"]) for r in outside), 4.63e-4)
    tab = read_csv(data/"table.csv")
    assert len(tab) == 8
    for i, row in enumerate(tab):
        group = [r for r in inside if r["file"].startswith(f"bounds_{i//2}_{i%2}_")]
        assert len(group) == (800 if i < 6 else 4)
        for key in ("orth_ratio", "col_ratio", "f_ratio", "s_ratio", "relaxed"):
            assert max(float(r[key]) for r in group) == float(row[key])
    s = read_csv(data/"precise_sweep.csv")
    assert len(s) == 324 and len({r["key"] for r in s}) == 108
    for m, prefix, printed in ((96, "geometric", 4.53e10), (25, "lauchli", 7.82e10)):
        match(float(pars(m, 24)[2]), printed)
        for r in s:
            if r["key"].startswith(prefix):
                match(float(r["threshold"]), printed)
    tail = read_csv(data/"lauchli.csv")
    assert len(tail) == 11
    for row in tail:
        match(float(row["product"]), 4.8)
        match(float(row["z_over_mu"]), .979)
        assert float(row["block"]) < 1.3e-15
    raw = read_csv(data/"sweep.csv")
    q = [r for r in raw if r["family"] == "lauchli" and float(r["target"]) >= 1e9]
    assert len(q) == 33 and all(float(r["first_residual"]) == 0 for r in q)
    assert all(float(r["q11"]) == 1 and float(r["max_other_first"]) == 0
               for r in q if r["method"] == "GSXO")
    for r in read_csv(data/"comparison.csv"):
        group = [x for x in s if x["key"].startswith(r["family"]) and
                 x["key"].endswith(f"_{int(r['index']):02d}") and x["method"] == r["method"]]
        k = math.prod(float(x["kappa"]) for x in group)**(1/len(group))
        assert math.isclose(float(r["kappa"]), k, rel_tol=2e-14)
        for err in ("orth", "rep"):
            arr = [float(x[err]) for x in group]
            assert math.isclose(sum(arr)/len(arr), float(r[err]), rel_tol=3e-15)
            assert (min(arr), max(arr)) == (float(r[err+"_lo"]), float(r[err+"_hi"]))


def quantile(values, p):
    s = sorted(values)
    x = (len(s)-1)*p
    i = int(x)
    return s[i]+(s[i+1]-s[i])*(x-i)


def paired(data):
    extra = [r for r in read_csv(data/"distribution.csv") if r["n"] == "64"]
    assert len(extra) == 2 and all(int(r["inside"]) == 0 and int(r["count"]) == 128 for r in extra)
    rev64, = [r for r in extra if r["order"] == "reverse"]
    match(float(rev64["G_orth_p50"]), .93, 2)
    match(float(rev64["M_orth_p50"]), .87, 2)
    target = read_csv(data/"primary.csv")
    assert len(target) == 16
    with (data/"precise_paired.csv").open(encoding="utf8") as f:
        rows = [r for r in csv.DictReader(f) if r["group"] == "primary"]
    assert len(rows) == 16384
    for r in target:
        group = [v for v in rows if r["n"] == v["n"] and r["order"] == v["order"]]
        assert len(group) == len(set(v["sample"] for v in group)) == 1024
        for k in ("G_orth", "M_orth", "G_rep", "M_rep"):
            for p in (10, 50, 90):
                q = quantile([float(v[k]) for v in group], p/100)
                assert math.isclose(q, float(r[k+"_p"+str(p)]), rel_tol=5e-15)
        if int(r["n"]) != 32:
            continue
        rev = r["order"] == "reverse"
        loss = [float(v["M_orth"])/float(v["G_orth"]) for v in group]
        rep = [float(v["M_rep"])/float(v["G_rep"]) for v in group]
        match(median(loss), 1.21 if rev else 3.67e8)
        match(median(rep), 2.01 if rev else 3.18)
        assert sum(x > 1 for x in loss) == (710 if rev else 1024)
        assert sum(x < 1 for x in loss) == (314 if rev else 0)
        if rev:
            match(quantile(loss, .1), .68, 2)
            match(quantile(loss, .9), 2.47)
        for k in ("G_rep", "M_rep"):
            assert median(float(v[k]) for v in group) < 3e-16


def fixed_basis(data):
    with (data/"mechanism.csv").open(encoding="utf8") as f:
        rows = [r for r in csv.DictReader(f) if r["n"] == "32"]
    for order in ("forward", "reverse"):
        cases = [r for r in rows if r["order"] == order]
        rev = order == "reverse"
        if not rev:
            native = [r for r in cases if r["basis"] == "MGS" and
                      r["coefficients"] == "MGS" and r["subtraction"] == "sequential"]
            assert len(native) == 1024
            assert max(float(r["remainder"])/float(r["lead"]) for r in native) < 2.48e-8
        for m in ("MGS", "GSXO"):
            raw = [r for r in cases if r["basis"] == m and r["native"] == "1"]
            assert len(raw) == 1024
            match(median(float(r["w_norm"]) for r in raw), 4.03e-10 if rev else 1.)
            if rev and m == "GSXO":
                match(median(float(r["qtw"]) for r in raw), 2.93e-16)
                match(median(float(r["qtv"]) for r in raw), 7.27e-7)
            sub = [r for r in cases if r["basis"] == "MGS" and r["coefficients"] == m
                   and r["subtraction"] == "product"]
            assert len(sub) == 1024
            v = median(float(r["qtv"]) for r in sub)
            match(v, (1.05e-6 if rev else 8.38e-7) if m == "MGS"
                  else (7.47e-7 if rev else 6.74e-16))


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else RESULTS
    (folder/"checks").mkdir(exist_ok=True)
    if "--maxima" in sys.argv:
        maxima(folder)
    else:
        values(folder)
        fixed_basis(folder)
        paired(folder)
    print("Section 4 checks passed")
