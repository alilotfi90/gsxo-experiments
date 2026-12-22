"""Entry point for the Section 4 experiments."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "NUMBA_NUM_THREADS",
            "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

ROOT = Path(__file__).resolve().parent


def command(*args, cwd=ROOT):
    print(" ".join(str(a) for a in args), flush=True)
    subprocess.run(args, cwd=cwd, check=True)


def script(file, *args):
    command(sys.executable, "-B", file, *args)


def checksum():
    manifest = ROOT/"SHA256SUMS"
    if not manifest.exists():
        raise FileNotFoundError("Run from the extracted release, including SHA256SUMS")
    lines = manifest.read_text("utf8").splitlines()
    for item in lines:
        expected, relative = item.split("  ", 1)
        with (ROOT/relative).open("rb") as f:
            actual = hashlib.file_digest(f, "sha256").hexdigest()
        if actual != expected:
            raise ValueError(f"Checksum mismatch for {relative}")
    print("Verified", len(lines), "files", flush=True)


def inputs():
    import design
    original = json.loads((design.DATA/"inputs.json").read_text("utf8"))
    for name, data in design.blocks():
        if original[name]["arrays"] != design.arrays_hash(data):
            raise ValueError(f"Regeneration mismatch for {name}. Check the BLAS and QR library.")
        print("Regenerated", name, flush=True)
    import numpy as np
    for name, data in design.controls():
        with np.load(design.DATA/name) as saved:
            if design.arrays_hash(data) != design.arrays_hash(saved):
                raise ValueError(f"Regeneration mismatch for {name}. Check the math libraries.")
        print("Regenerated", name, flush=True)


def verify(out, quick):
    script("formal/audit.py", "--check-reports")
    if quick:
        script("tests/verify.py", "--quick")
    else:
        script("tests/verify.py", "--out", str(out/"checks"))
        script("tests/robustness.py", str(out))
        script("tests/extreme.py", str(out))
    comparison_checks(out, quick, out/"checks")
    script("tests/claims.py", str(out))
    script("tests/previous.py", str(out))


def comparison_checks(data, quick, checks):
    if not quick:
        script("tests/propagation.py", str(data))
        script("tests/sweep_precision.py", str(checks))


def prepare(out, workers, fresh):
    import summarize
    import tables
    if fresh:
        import studies
        import precision
        import mechanism
        import propagation
        studies.run(out, workers)
        precision.run(out, workers)
        mechanism.run(out)
        propagation.run(out)
    else:
        for name in ("sweep", "paired", "bounds", "precise_sweep", "precise_bounds",
                     "precise_paired", "mechanism", "mechanism_summary", "mechanism_pairs",
                     "propagation", "propagation_summary"):
            shutil.copyfile(ROOT/"results"/(name+".csv"), out/(name+".csv"))
    summarize.run(out)
    report = (ROOT/"NUMERICAL_REVIEW.md").read_text("utf8")
    for name, block in tables.make(out).items():
        if block not in report:
            raise ValueError(f"Supplementary table differs from the published values: {name}")
    if (out/"table_rows.tex").read_bytes() != (ROOT/"results/table_rows.tex").read_bytes():
        raise ValueError("Table differs from the published data")
    if fresh:
        script("tests/claims.py", str(out), "--maxima")
    verify(out, quick=not fresh)
    import plots
    plots.run(out, out.parent/"figures")
    print("Table and figures:", out/"table_rows.tex", out.parent/"figures", flush=True)


def main():
    if not __debug__:
        raise SystemExit("Run without -O so numerical assertions are checked")
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("stage", nargs="?", default="paper",
                     choices=["paper", "all", "check", "verify", "regenerate", "lean", "leap"])
    arg.add_argument("--workers", type=int, default=3)
    arg.add_argument("--output", type=Path, default=ROOT/"build")
    arg.add_argument("--leap-install", type=Path)
    opt = arg.parse_args()
    dest = opt.output.resolve()
    if dest == ROOT or any(dest.is_relative_to(ROOT/x) for x in
                           ("results", "data", "figures", "formal", "tests")):
        raise ValueError("Choose a separate output folder")
    out = dest/"results"
    out.mkdir(parents=True, exist_ok=True)
    checksum()
    script("tests/dependencies.py")
    if opt.stage in ("lean", "leap"):
        command("lake", "build", cwd=ROOT/"formal")
        script("tests/lean_compare.py", "--out", str(dest/"lean_compare.json"))
        if opt.stage == "leap":
            extra = ["--leap-install", str(opt.leap_install.resolve())] if opt.leap_install else []
            script("formal/audit.py", "--leap", "--out", str(dest/"audit"), *extra)
        return
    if opt.stage == "regenerate":
        inputs()
    elif opt.stage in ("paper", "all"):
        if opt.stage == "all" and (out/"precision_parts").exists():
            raise FileExistsError("Use a new --output for a fresh experiment")
        prepare(out, opt.workers, opt.stage == "all")
    else:
        script("formal/audit.py", "--check-reports")
        script("tests/claims.py", str(ROOT/"results"))
        script("tests/previous.py", str(ROOT/"results"))
        comparison_checks(ROOT/"results", opt.stage != "verify", out/"checks")
        if opt.stage == "verify":
            script("tests/verify.py", "--out", str(out/"checks"))
            script("tests/robustness.py", str(ROOT/"results"), str(out/"checks"))
            script("tests/extreme.py", str(ROOT/"results"), str(out/"checks"))
        else:
            script("tests/verify.py", "--quick")


if __name__ == "__main__":
    main()
