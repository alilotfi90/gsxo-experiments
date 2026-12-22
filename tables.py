"""Markdown tables for the numerical report, generated from the paired summaries."""
from pathlib import Path
import csv
import sys


def table(header, rows):
    lines = [header, ["---"] + ["---:"]*(len(header)-1), *rows]
    return "\n".join("| " + " | ".join(map(str, row)) + " |" for row in lines)


def value(row, key):
    return f"{float(row[key]):.3g}".replace("e+0", "e").replace("e+", "e").replace("e-0", "e-")


def numbers(row, k):
    s = [value(row, k+"_ratio_p"+str(p)) for p in (10, 50, 90)]
    return s[1]+" ["+s[0]+", "+s[2]+"]"


def rates(row, k):
    return " / ".join(f"{float(row[m+'_'+k+'_frac'])*100:.2f}" for m in ("G", "M"))


def make(folder):
    with (folder/"distribution.csv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    with (folder/"streams.csv").open(encoding="utf8") as f:
        streams = list(csv.DictReader(f))
    tables = {}
    for k in ("orth", "rep"):
        data = []
        for r in rows:
            if r["group"] != "primary":
                continue
            data.append([r["n"], r["order"], value(r, "G_"+k+"_p50"), value(r, "M_"+k+"_p50"),
                         numbers(r, k), rates(r, k)])
        tables[k] = table(["n", "Order", "GSXO", "MGS", "MGS/GSXO [10%, 90%]",
                           "Smaller error G / M (%)"], data)
    matched = [r for r in rows if r["m"] == "128" and r["n"] == "32"]
    def row(label, r):
        return [label, value(r, "kappa_p50"), numbers(r, "orth"), rates(r, "orth"),
                numbers(r, "rep"), rates(r, "rep")]
    header = ["Change", "Median κ", "Loss ratio [10%, 90%]", "G / M (%)",
              "Residual ratio [10%, 90%]", "G / M (%)"]
    controls = [row(r["order"], r) for r in matched if r["group"] in ("matched", "variant")]
    tables["controls"] = table(header, controls)
    noise = [row(r["noise"]+" "+r["order"], r) for r in matched if r["group"] == "perturb"]
    tables["noise"] = table(header, noise)
    by_rho = [r for r in matched if r["group"] in ("matched", "rho")]
    coef = [row(r["rho"]+" "+r["order"], r)
            for r in sorted(by_rho, key=lambda r: (float(r["rho"]), r["order"]))]
    tables["rho"] = table(["ρ and order"]+header[1:], coef)
    extra = [[r["m"]+"×"+r["n"], r["order"], r["count"], value(r,"kappa_p50"),
              value(r,"G_orth_p50"), value(r,"M_orth_p50"), numbers(r, "orth"),
              rates(r, "orth"), numbers(r, "rep"), rates(r, "rep")]
             for r in rows if r["group"] == "size"]
    tables["extra"] = table(["Size", "Order", "N", "Median κ", "GSXO loss", "MGS loss"]+header[2:], extra)
    seeds = [[r["stream"], r["order"], r["G_orth_wins"], numbers(r, "orth"), numbers(r, "rep")]
             for r in streams if r["n"] == "32"]
    tables["seeds"] = table(["Seed", "Order", "GSXO smaller loss", header[2], header[4]], seeds)
    return tables


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent/"results"
    for name, data in make(folder).items():
        print("##", name)
        print(data, end="\n\n")
