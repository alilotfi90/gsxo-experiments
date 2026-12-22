"""Check intervention pairing, scale invariance and the effect of reversal."""
import csv
from pathlib import Path
import os
import sys
from collections import defaultdict
import hashlib

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from design import DATA, RESULTS, designs, families, variant, write_json
from studies import write_csv
from orthogonalize import factor


def run(out, checks):
    with (out/"precise_paired.csv").open(encoding="utf8") as f:
        by_input = list(csv.DictReader(f))
    if out.resolve() != RESULTS.resolve():
        with (RESULTS/"precise_paired.csv").open(encoding="utf8") as f:
            for fresh, saved in zip(by_input, csv.DictReader(f), strict=True):
                assert fresh["input_sha256"] == saved["input_sha256"]
    strata = defaultdict(list)
    counts = defaultdict(int)
    ratio_records = []
    it = iter(by_input)
    for m, n, count in families():
        with np.load(DATA/f"frames_{m}_{n}.npz") as frames:
            for i in range(count):
                u = frames[f"r{i:04d}"]
                for group, rho, noise, orders in designs(m, n, i):
                    base = variant(u, i, 'forward', rho, noise)
                    for order in orders:
                        row = next(it)
                        assert (int(row["m"]), int(row["n"]), int(row["sample"])) == (m, n, i)
                        assert row["order"] == order and float(row["rho"]) == rho
                        assert row["group"] == group and float(row["noise"]) == noise
                        a = variant(u, i, order, rho, noise)
                        assert row["input_sha256"] == hashlib.sha256(
                            a.astype("<f8", copy=False).tobytes()).hexdigest()
                        counts["inputs"] += 1
                        if order == "forward":
                            original = row
                        elif order == "reverse":
                            assert np.array_equal(base[:, ::-1].view('u8'), a.view('u8'))
                            assert abs(float(row["kappa"])/float(original["kappa"])-1) <= 1e-14
                            counts["reversals"] += 1
                            if group in ("primary", "size"):
                                strata[(m, n, group)].append(
                                    [float(row[k])/float(original[k]) for k in
                                     ("G_orth", "M_orth", "G_rep", "M_rep")])
                        if group == "primary" and order == "forward":
                            main = row
                        if order in ("permute", "rotate", "odd_even"):
                            assert sorted(x.tobytes() for x in a.T) == sorted(x.tobytes() for x in base.T)
                            assert abs(float(row["kappa"])/float(main["kappa"])-1) <= 1e-14
                            counts["other_permutations"] += 1
                        if order == "powers_two":
                            powers = np.frexp(a[0])[1] - np.frexp(base[0])[1]
                            for method in ("GSXO", "MGS"):
                                q, r, w = factor(base, method)
                                scaled = factor(a, method)
                                for b, c in zip((q, np.ldexp(r, powers), np.ldexp(w, powers)),
                                                scaled, strict=True):
                                    assert np.array_equal(b.view('u8'), c.view('u8'))
                                counts["scale_tests"] += 1
    assert next(it, None) is None
    for (m, n, group), items in strata.items():
        rec = dict(m=m, n=n, group=group, count=len(items))
        for key, x in zip(("G_orth", "M_orth", "G_rep", "M_rep"), np.array(items).T, strict=True):
            rec[key+"_decreased"] = int(np.sum(x < 1.))
            for p in (10, 50, 90):
                rec[key+f"_p{p}"] = float(np.quantile(x, p/100))
        ratio_records.append(rec)
    assert counts == dict(inputs=58368, reversals=26112, other_permutations=3072, scale_tests=2048)
    checks.mkdir(parents=True, exist_ok=True)
    write_csv(checks/"reverse_over_forward.csv", ratio_records)
    write_json(checks/"pairing.json", dict(counts))
    print(dict(counts))


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else RESULTS
    run(folder, Path(sys.argv[2]) if len(sys.argv) > 2 else folder/"checks")
