"""Check the statements and kernel dependencies of the numerical examples."""
from pathlib import Path
import argparse
import os
import subprocess
import hashlib
import re
import json
import tempfile

HERE = Path(__file__).resolve().parent
NAMESPACE = "Papers.GSXO.V10."
CORE = ["Kernel", "Solve", "Projection", "Factor"]
GROUPS = {
    "qr": (CORE, "gsxo_solves"),
    "family": (CORE + ["Bidiagonal", "Reverse"], "reversed_last"),
    "spectra": (["Spectra"], "lauchli_target"),
    "projection": (["Kernel", "Solve", "OnePass"], "mgs_computed_identity"),
}
STANDARD = {"Classical.choice", "propext", "Quot.sound"}


def combined(names):
    bodies = []
    imports = {}
    hashes = {}
    for mod in names:
        path = HERE/f"{mod}.lean"
        data = path.read_bytes()
        hashes[path.name] = hashlib.sha256(data).hexdigest()
        raw = data.decode("utf8").replace("\r\n", "\n")
        body = []
        for line in raw.splitlines():
            if line == "module":
                continue
            imp = re.fullmatch(r"(?:public )?import (.+)", line)
            if imp:
                lib = imp[1]
                if lib.startswith("Mathlib."):
                    imports["import "+lib] = True
                else:
                    assert lib in names[:names.index(mod)], (lib, mod)
                continue
            if line in ("@[expose] public section", "public section"):
                line = "section"
            body.append(line)
        bodies.append("\n".join(body))
    source = "\n".join(imports) + "\n\n" + "\n".join(bodies)
    stripped = re.sub(r"/-.*?-/|--[^\n]*", "", source, flags=re.S)
    assert not re.search(r"\b(sorry|admit|axiom|native_decide|unsafe|implemented_by|"
                         r"run_tac|run_elab|extern|implementedBy)\b", stripped)
    decls = [NAMESPACE+t for t in re.findall(r"^(?:theorem|lemma) (\w+)", source, re.M)]
    assert decls and len(decls) == len(set(decls))
    return source + "\n" + "\n".join("#check @"+d+"\n#print axioms "+d for d in decls)+"\n", decls, hashes


def check_reports(directory):
    """Compare the supplied verifier records with the current sources."""
    accepted = {}
    for key, (modules, target) in GROUPS.items():
        source, names, hashes = combined(modules)
        record = json.loads((directory/f"leap_{key}.json").read_bytes())
        assert record["group"] == key and record["target"] == NAMESPACE+target
        assert record["status"] == "PASS" and record["backend"] == "local LEAP"
        assert record["toolchain"] == (HERE/"lean-toolchain").read_text().strip()
        assert hashes == record["source_sha256"]
        assert hashlib.sha256(source.encode()).hexdigest() == record["bundle_sha256"]
        assert set(record["axioms"]) == set(names)
        for name, deps in record["axioms"].items():
            assert set(deps) <= STANDARD and accepted.get(name, deps) == deps
            accepted[name] = deps
    print("PASS", len(accepted), "distinct statements in saved LEAP records")


def audit(key, root, out, use_leap, leap_install):
    modules, target = GROUPS[key]
    source, decls, hashes = combined(modules)
    assert NAMESPACE+target in decls
    root, out = root.resolve(), out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, LEAN_PROJECT_DIR=str(root), LEAN_VERIFIER_BACKEND="local",
               PYTHONUTF8="1", LEAN_NUM_THREADS="2")
    with tempfile.TemporaryDirectory(prefix="gsxo_") as temp:
        path = Path(temp)/"Proof.lean"
        path.write_bytes(source.encode())
        if use_leap:
            if leap_install:
                suffix = "Scripts/lean_verifier_tool_bin.exe" if os.name == "nt" else "bin/lean_verifier_tool_bin"
                exe = str(leap_install/"venv"/suffix)
                env["LEAP_HOME"] = str(leap_install/"settings")
            else:
                exe = "lean_verifier_tool_bin"
            cmd = [exe, "--local", "--code_file", str(path), "--target_name",
                   NAMESPACE+target, "--timeout=1800", "--json_output"]
        else:
            cmd = ["lake", "env", "lean", "-j2", str(path)]
        p = subprocess.run(cmd, env=env, cwd=root, capture_output=True)
        text = p.stdout.decode("utf8", "replace")
        if use_leap:
            if not text:
                raise RuntimeError(p.stderr.decode(errors="replace")[-2000:])
            rep = json.loads(text)
            if p.returncode or not rep["is_valid"] or rep["is_infra_failure"] or rep["backend"] != "local":
                raise ValueError(str(rep.get("error_message", rep))[:3000])
            text = rep["info_messages"]
        elif p.returncode:
            raise ValueError(text[-3000:]+p.stderr.decode(errors="replace")[-500:])
    checked = {}
    for d in decls:
        found = re.search("'"+re.escape(d)+r"' depends on axioms:\s*\[([^\]]*)\]", text)
        if found:
            ax = sorted(t.strip() for t in found[1].split(",") if t.strip())
        elif "'"+d+"' does not depend on any axioms" in text:
            ax = []
        else:
            raise ValueError("no axiom report for "+d+" "+text[-500:])
        assert set(ax) <= STANDARD, (d, ax)
        checked[d] = ax
    if use_leap:
        assert set(rep["used_axioms"]) == set(checked[NAMESPACE+target])
    stem = ("leap_" if use_leap else "lean_")+key
    summary = dict(group=key, target=NAMESPACE+target, status="PASS",
                   backend="local LEAP" if use_leap else "Lean",
                   source_sha256=hashes, bundle_sha256=hashlib.sha256(source.encode()).hexdigest(),
                   toolchain=(HERE/"lean-toolchain").read_text().strip(), axioms=checked)
    (out/(stem+".json")).write_bytes((json.dumps(summary, indent=2)+"\n").encode())
    # Keep only theorem types and the dependency list, without machine-specific paths.
    lines = text.splitlines()
    start = next(i for i, line in enumerate(lines) if decls[0] in line)
    (out/(stem+".txt")).write_bytes(("\n".join(lines[start:])+"\n").encode())
    print("PASS", stem, len(checked), "declarations", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The audit requires Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=HERE)
    parser.add_argument("--out", type=Path, default=HERE/"reports")
    parser.add_argument("--groups", nargs="+", default=list(GROUPS), choices=list(GROUPS))
    parser.add_argument("--leap", action="store_true")
    parser.add_argument("--leap-install", type=Path)
    parser.add_argument("--check-reports", action="store_true",
                        help="check saved result records against local sources")
    args = parser.parse_args()
    if args.check_reports:
        check_reports(args.out)
    else:
        for key in args.groups:
            audit(key, args.root, args.out, args.leap, args.leap_install)
