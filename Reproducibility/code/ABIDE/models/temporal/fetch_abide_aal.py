"""Cache public ABIDE I preprocessed AAL ROI series for the fixed six-site pilot."""

import csv
import re
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.error import URLError
from urllib.request import urlopen

ROOT = "https://s3.amazonaws.com/fcp-indi/data/Projects/ABIDE_Initiative"
INPUT_DIR = Path(__file__).resolve().parent / "abide_pcp"
SITE_NAMES = ("NYU", "PITT", "UCLA_1", "UM_1", "USM", "YALE")
METADATA = "Phenotypic_V1_0b_preprocessed1.csv"
DERIVATIVE = "Outputs/cpac/filt_noglobal/rois_aal"
MAX_BYTES = 2_000_000


def cache(url, path):
    if path.is_file() and path.stat().st_size > 0:
        return
    for attempt in range(3):
        try:
            with urlopen(url, timeout=15) as response:
                payload = response.read(MAX_BYTES + 1)
            if not payload or len(payload) > MAX_BYTES:
                raise ValueError(f"Unexpected resource size for {path.name}")
            temporary = path.with_suffix(path.suffix + ".part")
            temporary.write_bytes(payload)
            temporary.replace(path)
            return
        except (URLError, TimeoutError):
            if attempt == 2:
                raise
            time.sleep(attempt + 1)


def records():
    with (INPUT_DIR / METADATA).open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.DictReader(handle)
        return [
            row for row in rows
            if row["SITE_ID"] in SITE_NAMES
            and row["DX_GROUP"] in {"1", "2"}
            and row["qc_rater_1"] == "OK"
            and re.fullmatch(r"[A-Za-z0-9_]+_\d+", row["FILE_ID"])
        ]


def series_path(record):
    return INPUT_DIR / (record["FILE_ID"] + "_rois_aal.1D")


def fetch_series(record):
    path = series_path(record)
    try:
        cache(f"{ROOT}/{DERIVATIVE}/{path.name}", path)
        return None
    except (URLError, TimeoutError, ValueError) as error:
        return record["SITE_ID"], type(error).__name__, str(error)


def main():
    INPUT_DIR.mkdir(exist_ok=True)
    cache(f"{ROOT}/{METADATA}", INPUT_DIR / METADATA)
    candidates = records()
    assert len({r["SUB_ID"] for r in candidates}) == len(candidates)
    assert len({r["FILE_ID"] for r in candidates}) == len(candidates)
    with ThreadPoolExecutor(max_workers=14) as executor:
        failures = [problem for problem in executor.map(fetch_series, candidates) if problem]
    print(f"Public AAL derivatives cached: {len(candidates) - len(failures)}/{len(candidates)}")
    for problem in failures:
        print(problem)
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
