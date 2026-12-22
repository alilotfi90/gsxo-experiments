"""Tables and paired statistics from high-precision measurements."""
from collections import defaultdict
from math import exp, log, sqrt
import numpy as np
from scipy.stats import binom
from scipy.special import ndtri
from studies import RESULTS, read_csv, write_csv, METHODS, SHAPES, SPECTRA
from design import write_json, SWEEP_PAIRS

NROWS = {"sweep": 27*(SWEEP_PAIRS+1)*len(METHODS), "bounds": 6010, "paired": 58368}
KEYS = {"sweep": ("key", "method"), "bounds": ("file", "key"),
        "paired": ("group", "m", "n", "sample", "rho", "noise", "order")}


def merged(folder, name):
    raw = read_csv(folder/f"{name}.csv")
    precise = read_csv(folder/f"precise_{name}.csv")
    assert len(raw) == len(precise) == NROWS[name]
    worst = defaultdict(float)
    seen = set()
    flips = 0
    for row, ref in zip(raw, precise, strict=True):
        key = tuple(row[k] for k in KEYS[name])
        assert key not in seen and key == tuple(ref[k] for k in KEYS[name])
        seen.add(key)
        assert int(ref["min_accuracy"]) >= 70
        for k in (set(row) & set(ref)) - set(KEYS[name]):
            if ref[k]:
                val = float(ref[k])
                assert np.isfinite(val) and val > 0
                worst[k] = max(worst[k], abs(float(row[k])/val-1))
        inside = int(float(ref["kappa"]) <= float(ref["threshold"]))
        flips += int(row["inside"]) != inside
        row.update(ref)
        row["inside"] = inside
    write_json(folder/f"accuracy_{name}.json", dict(rows=len(raw), changed_region=flips,
               min_accuracy_bits=min(int(r['min_accuracy']) for r in raw),
               max_relative_difference=dict(worst)))
    if name != "paired":
        assert flips == 0
    return raw


def sweep_summary(rows, out):
    summary = []
    for family, count in (("geometric", SWEEP_PAIRS), ("lauchli", 1)):
        for idx in range(27):
            group = [r for r in rows if r["family"] == family and int(r["index"]) == idx]
            assert len(group) == len(METHODS)*count
            for method in METHODS:
                s = [r for r in group if r["method"] == method]
                assert len(s) == count
                x = np.median([float(r["kappa"]) for r in s])
                point = dict(family=family, index=idx, method=method, kappa=x,
                             m=s[0]["m"], n=s[0]["n"])
                for k in ("orth", "rep"):
                    ar = [float(r[k]) for r in s]
                    lo, mid, hi = np.quantile(ar, [.1, .5, .9], method="linear")
                    point[k], point[k+"_lo"], point[k+"_hi"] = mid, lo, hi
                summary.append(point)
    write_csv(out/"comparison.csv", summary)
    tail = [r for r in rows if r["family"] == "lauchli" and float(r["target"]) >= 1e9]
    assert len(tail) == 33 and all(float(r["first_residual"]) == 0 for r in tail)
    diag = []
    for r in tail:
        if r["method"] != "GSXO":
            continue
        assert float(r["q11"]) == 1 and float(r["max_other_first"]) == 0
        assert float(r["tail"]) < 1.3e-15
        mu = sqrt(24/(float(r["target"])**2-1))
        diag.append(dict(target=r["target"], kappa=r["kappa"],
                         product=float(r["orth"])*float(r["kappa"]),
                         row2=r["row2"], block=r["tail"], z_over_mu=float(r["z_norm"])/mu,
                         q21_over_mu=float(r["q21"])/mu))
    assert len(diag) == 11
    write_csv(out/"lauchli.csv", diag)


def tex(x):
    mantissa, power = f"{x:.2e}".split("e")
    return "$"+mantissa+r"\times10^{"+str(int(power))+"}$"


def bound_summary(rows, out):
    groups = []
    lines = []
    for m, n in SHAPES:
        for i, spec in enumerate(SPECTRA):
            s = [r for r in rows if int(r["m"]) == m and r["spectrum"] == spec]
            eligible = [r for r in s if r["inside"]]
            assert (len(s), len(eligible)) == ((5, 4) if m == 1000 else (1000, 800))
            stats = dict(m=m, n=n, spectrum=spec, n_test=len(s), n_in=len(eligible))
            for k in ("orth_ratio", "col_ratio", "f_ratio", "s_ratio", "relaxed"):
                winner = max(eligible, key=lambda r: float(r[k]))
                stats[k] = float(winner[k])
                stats[k+"_id"] = winner["file"]+":"+winner["key"]
                assert 0 < stats[k] < 1
                if k == "orth_ratio":
                    stats["j"] = winner["worst"]
            assert stats["relaxed"] <= stats["orth_ratio"]
            groups.append(stats)
            size = "$"+str(m)+r"\times"+str(n)+"$" if not i else ""
            label = ("Geometric", "One small")[i]
            numbers = [tex(stats[k]) for k in ("orth_ratio", "col_ratio", "f_ratio", "s_ratio")]
            lines.append(" & ".join([size, label, *numbers])+r" \\")
    write_csv(out/"table.csv", groups)
    (out/"table_rows.tex").write_bytes(("\n".join(lines)+"\n").encode())
    counts = []
    for subset in (0, 1):
        for inside in (0, 1):
            s = [r for r in rows if (int(r["n"]) == 100) == subset and r["inside"] == inside]
            counts.append(dict(large=subset, eligible=inside, count=len(s),
                          max_orth=max(float(r["orth"]) for r in s),
                          max_rep=max(float(r["rep"]) for r in s)))
    write_csv(out/"regions.csv", counts)


def interval(wins, n):
    z = ndtri(.975)
    p, f = wins/n, z*z/n
    mid, radius = (p+f/2)/(1+f), z*sqrt((p*(1-p)+f/4)/n)/(1+f)
    return max(0., mid-radius), min(1., mid+radius)


def quantiles(v, key):
    ps = (1, 10, 25, 50, 75, 90, 99)
    values = np.quantile(v, np.array(ps)/100, method="linear")
    return {f"{key}_p{p:02d}": t for p, t in zip(ps, values, strict=True)}


def paired_stats(rows, tag):
    data = {k: np.asarray([float(r[k]) for r in rows]) for k in
            ("G_orth", "M_orth", "G_rep", "M_rep", "kappa", "G_last_w", "M_last_w",
             "G_last_ratio", "M_last_ratio", "G_norm_ratio", "M_norm_ratio")}
    n = len(rows)
    res = dict(**tag, count=n, inside=sum(int(r["inside"]) for r in rows))
    for key, ar in data.items():
        res.update(quantiles(ar, key))
    for k in ("orth", "rep"):
        g, m = data["G_"+k], data["M_"+k]
        assert np.all(g > 0) and np.all(m > 0)
        ratio = m/g
        res.update(quantiles(ratio, k+"_ratio"))
        order = np.sort(ratio)
        # Two-sided nonparametric interval using binomial order statistics.
        lo = max(0, int(binom.ppf(.025, n, .5))-1)
        res[k+"_median_lo"], res[k+"_median_hi"] = order[lo], order[n-lo-1]
        for method, wins in (("G", g < m), ("M", m < g)):
            key = method+"_"+k
            nw = int(wins.sum())
            res[key+"_wins"], res[key+"_frac"] = nw, nw/n
            res[key+"_lo"], res[key+"_hi"] = interval(nw, n)
        res[k+"_ties"] = int((g == m).sum())
    return res


def pair_summary(rows, out):
    groups, streams = defaultdict(list), defaultdict(list)
    pairs = {}
    kfields = ("group", "m", "n", "rho", "noise", "order")
    for r in rows:
        key = tuple(r[k] for k in kfields)
        groups[key].append(r)
        if r["group"] == "primary":
            streams[key+(r["stream"],)].append(r)
            if int(r["sample"]) < 256 and int(r["n"]) % 8 == 0:
                groups[("matched", *key[1:])].append(r)
        if r["order"] in ("forward", "reverse"):
            short = key[:-1]+(r["sample"],)
            if r["order"] == "forward":
                pairs[short] = r
            else:
                f = pairs.pop(short)
                assert abs(float(f["kappa"])/float(r["kappa"])-1) <= 1e-14
                assert f["inside"] == r["inside"]
    assert not pairs
    for fname, group, names in (("distribution", groups, kfields),
                                ("streams", streams, kfields+("stream",))):
        values = [paired_stats(ary, dict(zip(names, key, strict=True))) for key, ary in group.items()]
        write_csv(out/(fname+".csv"), values)
        if fname == "distribution":
            primary = [v for v in values if v["group"] == "primary"]
            assert len(primary) == 16 and all(v["count"] == 1024 for v in primary)
            write_csv(out/"primary.csv", primary)


def run(out=RESULTS):
    sweep_summary(merged(out, "sweep"), out)
    bound_summary(merged(out, "bounds"), out)
    pair_summary(merged(out, "paired"), out)


if __name__ == "__main__":
    run()
