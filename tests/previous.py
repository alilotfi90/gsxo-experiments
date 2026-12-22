"""Recompute the earlier table where kappa(A) was used at every column."""
import csv
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]


def compare(out):
    with (out/"precise_bounds.csv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    expected = [
        (5.53e-4, 4.83e-2, 1.67e-2), (7.86e-4, 2.45e-2, 1.48e-2),
        (9.75e-5, 1.93e-2, 3.99e-3), (1.59e-4, 8.38e-3, 4.17e-3),
        (2.93e-5, 1.20e-2, 1.87e-3), (5.24e-5, 4.58e-3, 1.92e-3)]
    keys = ("relaxed", "f_ratio", "s_ratio")

    def maxima(records, fields):
        return tuple(float(f"{max(float(r[k]) for r in records):.3g}") for k in fields)

    eligible = [r for r in rows if float(r["kappa"]) <= float(r["threshold"])]
    common = [[], []]
    for i, target in enumerate(expected):
        batch = [r for r in eligible if r["file"].startswith(f"bounds_{i//2}_{i%2}_")]
        assert len(batch) == 800 and maxima(batch, keys) == target
        low = [r for r in batch if r["file"].endswith("_0.npz")]
        assert len(low) == 200
        common[i%2].append(maxima(low, ["orth"])[0])
    assert [(min(x), max(x)) for x in common] == [(1.55e-14, 1.96e-14), (2.24e-14, 2.52e-14)]
    large = [r for r in rows if r["file"].startswith("bounds_3_")]
    subset = [r for r in eligible if r in large]
    assert len(large) == 10 and len(subset) == 8
    assert maxima(subset, keys) == (7.24e-7, 2.17e-3, 1.17e-4)
    assert maxima(large, ["orth", "rep"]) == (2.58e-7, 1.74e-16)
    print("Earlier full-matrix comparisons reproduced")


if __name__ == "__main__":
    compare(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT/"results")
