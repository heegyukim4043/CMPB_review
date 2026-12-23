"""Offline replay of the supplied aggregate analyses and two supplementary checks."""
import csv
import hashlib
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent
CODE = ROOT / "Reproducibility"
DATA = ROOT / "Supplementary_Data"
RUNS = {
    "check_results": "results",
    "sensitivity": None,
    "robustness": "robustness",
    "alternatives": "alternatives",
    "reversal_sensitivity": "reversals",
    "check_figure_data": "figure_data",
    "check_contexts": "contexts",
    "configuration": "configuration",
    "check_extraction_robustness": "extraction_robustness",
    "check_S4": None,
    "check_supplement": None,
    "selection_sensitivity": None,
    "evidence_check": None,
}
ROUNDING = {
    "S4_paired_SD_scenarios_368.csv": {"lower_negative_d0", "lower_d1", "lower_I"},
    "Extra_shared_score_noise.csv": {"mean_rate_pct", "low_2_5_pct", "high_97_5_pct", "mc_se_of_mean_pct"},
    "selection_results.csv": {"mean_pct", "q025", "q975", "mean_strict_max"},
}


def require(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def check_files():
    manifest = (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    seen = set()
    for line in manifest:
        digest, name = line.split("  ", 1)
        path = (ROOT / name).resolve()
        require(ROOT in path.parents and path.is_file() and name not in seen, f"Bad entry {name}")
        require(hashlib.sha256(path.read_bytes()).hexdigest() == digest, f"File differs: {name}")
        seen.add(name)
    required = set()
    for folder, size in [(CODE, 56), (DATA, 49), (ROOT / "validation/extraction", 11)]:
        members = {f.relative_to(ROOT).as_posix() for f in folder.rglob("*")
                   if f.is_file() and f.suffix in {".csv", ".py", ".txt", ".json", ".md"}
                   and "synthetic_output" not in f.relative_to(ROOT).parts}
        require(len(members) == size, f"Check file count in {folder.name}: {len(members)} vs {size}")
        required.update(members)
    required.update({"README.md", "requirements.txt", "verify.py", ".gitattributes", ".gitignore",
                     "ledger_checks.py", "selection_recheck.py", "docs/reference_map.csv",
                     "docs/methods.md", "tests/test_guards.py"})
    require(seen == required, f"Manifest coverage differs, missing {sorted(required-seen)}, unexpected {sorted(seen-required)}")
    print(f"SHA-256 | all {len(seen)} required files matched", flush=True)


def csv_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as fp:
        return list(csv.reader(fp))


def compare_csv(actual, reference):
    a, b = csv_rows(actual), csv_rows(reference)
    require(a and b and a[0] == b[0] and len(a) == len(b), f"Header or row mismatch in {actual.name}")
    peak = 0.
    differences = 0
    for i, (x, y) in enumerate(zip(a, b), 1):
        require(len(x) == len(y) == len(a[0]), f"Ragged row {i} in {actual.name}")
        for key, lhs, rhs in zip(a[0], x, y):
            if lhs == rhs:
                continue
            message = f"{actual.name} row {i} field {key}: {lhs!r} vs {rhs!r}"
            require(key in ROUNDING.get(actual.name, set()), message)
            err = abs(float(lhs) - float(rhs))
            require(math.isfinite(err) and err <= 1e-8, message)
            differences += 1
            peak = max(peak, err)
    print(f"CSV | {actual.name} | rows {len(a)-1} | float differences {differences} | max {peak:.4g}")


def run(script, args, cwd):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1",
               PYTHONIOENCODING="utf-8", PYTHONOPTIMIZE="", PYTHONNOUSERSITE="1")
    env.pop("PYTHONPATH", None)
    p = subprocess.run([sys.executable, "-B", "-X", "utf8", str(script), *map(str, args)],
                       env=env, cwd=cwd, capture_output=True, encoding="utf-8")
    require(p.returncode == 0, f"{script.name} failed\n{p.stdout}\n{p.stderr}")
    if p.stderr:
        print(p.stderr, file=sys.stderr)
    return p.stdout


def replay(tmp):
    archive = tmp / "Review_Data_CSN_final.zip"
    with zipfile.ZipFile(archive, "x", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(DATA.rglob("*.csv")):
            z.write(p, p.relative_to(ROOT).as_posix())
    sets = {"s4": (CODE / "checks", 2), "s34": (CODE / "checks", 4),
            "v3": (DATA / "CMPB_V3", 3), "d43": (DATA, 2)}
    for k in sets:
        (tmp / k).mkdir()
    params = {
        "configuration": [DATA, tmp / "d43"],
        "check_extraction_robustness": [DATA, CODE / "data", "--out", tmp / "errors"],
        "check_S4": [archive, tmp / "s4"],
        "check_supplement": [archive, tmp / "s34"],
        "selection_sensitivity": [DATA / "D36_Component_contrasts.csv", tmp / "v3/selection_results.csv"],
    }
    for name, ref in RUNS.items():
        s = run(CODE / (name + ".py"), params.get(name, [DATA]), tmp / "v3")
        check = (CODE / f"verified_{ref}.txt") if ref else None
        if name == "evidence_check":
            check = CODE / "checks/evidence_log.txt"
        if name == "sensitivity":
            require("D32 validated: 43 scenarios" in s, "D32 count mismatch")
        if check is not None:
            require(s.splitlines() == check.read_text(encoding="utf-8-sig").splitlines(),
                    f"Reference text differs: {check.name}")
        print(f"PASS | {name} | {check.name if check else 'execution'}", flush=True)
    for sub, (folder, expected) in sets.items():
        outputs = sorted((tmp / sub).glob("*.csv"))
        require(len(outputs) == expected, f"{sub} file count differs")
        for x in outputs:
            compare_csv(x, folder / x.name)
    reference = ROOT / "validation/extraction"
    targets = sorted(p.name for p in reference.glob("*.csv"))
    require(len(targets) == 11 and sorted(p.name for p in (tmp / "errors").glob("*.csv")) == targets,
            "Extraction diagnostic files differ")
    for filename in targets:
        compare_csv(tmp / "errors" / filename, reference / filename)
    for name in ("ledger_checks", "selection_recheck"):
        print(run(ROOT / (name + ".py"), [], tmp).strip(), flush=True)


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    check_files()
    with tempfile.TemporaryDirectory(prefix="cmpb_replay_") as folder:
        replay(Path(folder))
    print("PASS | 13 original programs, 9 text comparisons, 22 CSV comparisons, 2 additional programs")
    print("Scope | aggregate reproducibility only. No external downloads or individual-level experiments.")
