"""Direct SVD for the largest discrepancy in the condition-number estimates."""
import csv
import json
from pathlib import Path
import sys

import mpmath as mp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from design import DATA, RESULTS, variant


def compare(out, checks):
    with (out/"paired.csv").open(encoding="utf8") as a, \
         (out/"precise_paired.csv").open(encoding="utf8") as b:
        pairs = zip(csv.DictReader(a), csv.DictReader(b), strict=True)
        raw, ref = max(pairs, key=lambda t: abs(float(t[0]["kappa"])/float(t[1]["kappa"])-1))
    row = {k: ref[k] for k in ("m", "n", "sample", "rho", "noise", "order")}
    m, n, i = (int(row[k]) for k in ("m", "n", "sample"))
    with np.load(DATA/f"frames_{m}_{n}.npz") as f:
        a = variant(f[f"r{i:04d}"], i, row["order"], float(row["rho"]), float(row["noise"]))
    with mp.workdps(85):
        s = mp.svd_r(mp.matrix(a.tolist()), compute_uv=False)
        kappa = s[0]/s[n-1]
        row.update(digits=85, svd=mp.nstr(kappa, 40), ordinary=float(raw["kappa"]),
                   interval_estimate=float(ref["kappa"]))
        assert abs(float(kappa)/row["interval_estimate"]-1) <= 3e-16
    print(row)
    checks.mkdir(exist_ok=True, parents=True)
    (checks/"extreme.json").write_bytes((json.dumps(row, indent=2)+"\n").encode())


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else RESULTS
    compare(folder, Path(sys.argv[2]) if len(sys.argv) > 2 else folder/"checks")
