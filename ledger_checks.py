"""Independent, aggregate-only checks for the frozen review tables.

Run from this directory with Python 3.9+ and NumPy. No author scripts are imported.
"""
from collections import Counter, defaultdict
from decimal import Decimal as D
from pathlib import Path
from statistics import mean, median
import csv
import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "Supplementary_Data"


def read(file):
    with file.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def table(n):
    path, = DATA.glob(f"D{n:02}_*.csv")
    return read(path)


def check(actual, expected, label):
    if actual != expected:
        raise ValueError(f"{label} | expected {expected!r}, found {actual!r}")


def keyed(rows, field):
    result = {row[field]: row for row in rows}
    check(len(result), len(rows), field)
    return result


def report_weight(rows, field):
    by = defaultdict(list)
    for q in rows:
        by[q["screen_id"]].append(D(q[field]) > 0)
    return len(by), round(100 * mean(mean(v) for v in by.values()), 1)


def check_ledgers():
    criteria = keyed(table(9), "criterion_id")
    domains = {"A": [8, 0, 1, 1], "B": [5, 1, 3, 0], "C": [2, 0, 5, 3],
               "D": [2, 0, 6, 1], "E": [1, 0, 7, 3]}
    check(len(criteria), 49, "D09 criteria")
    coverage = Counter()
    for criterion, row in criteria.items():
        prior = [v for k, v in row.items() if k not in {"criterion", "criterion_id", "This_review"}]
        check(len(prior), 9, criterion)
        check(set(prior + [row["This_review"]]) <= {"○", "△", "×"}, True, criterion)
        coverage[criterion[0], "○" in prior, row["This_review"] == "○"] += 1
    for key, totals in domains.items():
        check([coverage[key, p, t] for p in (True, False) for t in (True, False)], totals, "D09 " + key)
    print("D09 direct coverage | both 18, prior only 1, review only 22, neither 8")
    reports = keyed(table(1), "screen_id")
    check(len(reports), 488, "D01 reports")
    check(sum(int(q["primary_report"]) for q in reports.values()), 260, "contributing")
    flags = keyed(table(42), "screen_id")
    check(flags.keys(), reports.keys(), "D42 coverage")
    for col, n, m in [("candidate", 396, 8), ("table_screen", 287, 12)]:
        flagged = [v for v in flags.values() if v[col] == "1"]
        check((len(flagged), sum(int(v["original_D36"]) for v in flagged)), (n, m), col)
    check(sum(q["basis"] == "No individual rationale recovered" for q in table(27)), 83, "D27")
    check(sum(q["trace_scope"] == "Search only for this question" and q["cue_followup"] == "0"
              and not q["second_pass"] for q in table(31)), 1125, "search only")
    print("Coverage | 488 reports, 260 contributing, 396/287 flagged before/after refinement")
    review_fields = [(6, "evidence_level"), (7, "assessor"), (21, "independent_review"), (24, "review")]
    pending = [{q["screen_id"] for q in table(i) if "pending" in q[col].lower()}
               for i, col in review_fields]
    check([len(group) for group in pending], [20, 25, 5, 6], "assessment review flags")
    records = set.union(*pending)
    check(len(records), 53, "unique pending assessment records")
    separate = {q["screen_id"] for q in table(24) if "no page-by-page" in q["review"].lower()
                and "independent adjudication" in q["review"].lower()}
    check(separate - records, {"B1634"}, "separate version check")
    status = Counter(q["decision"] for q in table(23) if q["screen_id"] in records | separate)
    check(status, Counter(Excluded=42, Uncertain=8, Eligible=4), "D23 status of flagged records")
    print("Assessment flags | 53 unique pending records and 1 separate unadjudicated version check")

    raw = keyed(table(3), "unit_key")
    check(sum(q["in_inventory"] == "1" for q in raw.values()), 1776, "inventory")
    arithmetic = 0
    for k, q in raw.items():
        if q["rq"] not in {"RQ1", "RQ2", "RQ3"}:
            continue
        a, b = D(q["value1"]), D(q["value2"])
        delta = D(q["joint"]) - max(a, b) if q["rq"] == "RQ3" else b - a
        check(D(q["difference"]), delta, k)
        arithmetic += 1
    check(arithmetic, 1318, "D03 arithmetic")
    rq1, temporal, fusion, rq4 = table(12), table(13), table(14), table(16)
    linked = set()
    for source, field in [(rq1, "delta_pp"), (temporal, "difference"), (fusion, "delta_pp")]:
        for q in source:
            k = q["unit_key"]
            if k not in raw:
                continue
            check((q["screen_id"], D(q[field])), (raw[k]["screen_id"], D(raw[k]["difference"])), k)
            linked.add(k)
    check(len(linked), 1298, "D12-D14 links")
    check(len(rq1), 833, "graph comparisons")
    check(median(abs(D(q["delta_pp"])) for q in rq1), D("2.40"), "RQ1 median")
    check(sum(q["explicit_pairing"] == "1" and q["single_factor"] == "Yes" for q in rq1), 3, "RQ1 both")
    rq2 = [q for q in temporal if q["temporal_primary"] == "1"]
    check((len(rq2), sum(D(q["difference"]) > 0 for q in rq2)), (342, 303), "RQ2")
    check(report_weight(rq2, "difference"), (51, 93.3), "RQ2 equally weighted")
    additions = {q["unit_key"] for q in rq2 if "CTX" in q["unit_key"]}
    check(len(additions), 95, "RQ2 added comparisons")

    rq3 = [q for q in fusion if q["primary"] == "1"]
    gains, losses = Counter(), Counter()
    for q in rq3:
        k = q["unit_key"]
        a, b, c = [D(q[f]) for f in ("structural_pct", "functional_pct", "fusion_pct")]
        check((a, b, c), tuple(D(raw[k][f]) for f in ("value1", "value2", "joint")), k)
        check(c - max(a, b), D(q["delta_pp"]), k)
        check(q["doi"].lower(), reports[q["screen_id"]]["doi"].lower(), k)
        gains[q["matched"]] += c > max(a, b)
        losses[q["screen_id"]] += c < max(a, b)
    check((len(rq3), sum(q["matched"] == "1" for q in rq3), gains["1"], gains["0"]),
          (71, 65, 44, 6), "fusion")
    check(losses.most_common(2), [("B1875", 10), ("B0330", 9)], "concentration")
    check(report_weight(rq3, "delta_pp"), (19, 88.7), "RQ3 equally weighted")
    check((len(rq4), sum(int(q["perturbation"]) > 0 and int(q["refits"]) > 0 for q in rq4)),
          (98, 1), "RQ4")
    print("Arithmetic | 1318 rows, 1298 linked across tables")
    print("RQ1-RQ4 | 2.40 pp, 303/342, 50/71, 1/98 | report means for RQ2/RQ3 93.3% / 88.7%")

    grids = table(36)
    index = keyed(table(37), "screen_id")
    check(set(index), {k for k, v in flags.items() if v["original_D36"] == "1"}, "D36 screens")
    counts = Counter()
    reversals = Counter()
    gain_counts = Counter()
    distinct = {}
    ids = []
    full_ids = set()
    pairs = 0
    strict = 0
    strict_rev = 0
    t = keyed(rq2, "unit_key")
    for q in grids:
        sid, cid = q["screen_id"], q["contrast_id"]
        check(q["doi"].lower(), reports[sid]["doi"].lower(), cid)
        check(q["doi"].lower(), index[sid]["doi"].lower(), cid)
        counts[sid] += 1
        positions = []
        for z in ("00", "10", "01", "11"):
            key = (sid, q["location"], q["task"], q["y" + z + "_row"])
            pos, value = distinct.setdefault(key, (len(distinct), D(q["y" + z])))
            check(value, D(q["y" + z]), cid + z)
            positions.append(pos)
        check(len(set(positions)), 4, cid)
        ids.append(positions)
        full_ids.add(positions[3])
        a, b, c, e = [D(q["y" + z]) for z in ("00", "10", "01", "11")]
        d0, d1 = b - a, e - c
        check((d0, d1, d1 - d0), tuple(D(q[k]) for k in ("d0_pp", "d1_pp", "I_pp")), cid)
        rev = d1 > 0 > d0
        check((d1 > 0, rev), (bool(int(q["positive_full"])), bool(int(q["reversal"]))), cid)
        gain_counts[sid] += d1 > 0
        reversals[sid] += rev
        strict += e > max(a, b, c)
        strict_rev += rev and e > max(a, b, c)
        links = 0
        for bg, scores in [("0", (a, b)), ("1", (c, e))]:
            u = q[f"d{bg}_RQ2_unit_key"]
            if u:
                check(t[u]["screen_id"], sid, cid)
                check((D(t[u]["value1"]), D(t[u]["value2"])), scores, cid)
                links += 1
        check(links in (0, 2), True, cid)
        pairs += links == 2
    for k, v in index.items():
        check((counts[k], gain_counts[k], reversals[k]),
              tuple(int(v[c]) for c in ("contrasts", "positive_full", "reversals")), k)
    check((len(index), len(grids), len(distinct), len(full_ids)), (12, 113, 312, 55), "score units")
    check((pairs, len(additions & {q["d0_RQ2_unit_key"] for q in grids})), (108, 75), "RQ2 reuse")
    check((sum(gain_counts.values()), sum(reversals.values()), sum(n > 0 for n in reversals.values()),
           strict, strict_rev), (110, 17, 5, 109, 17), "reversal and strict maxima")
    counts = Counter(frozenset(i) for i in ids)
    check(Counter(counts.values()), Counter({1: 97, 2: 8}), "score sets")
    a = np.zeros((len(ids), len(distinct)))
    for v, keys in zip(a, ids):
        v[keys] = [1, -1, -1, 1]
    check(int(np.linalg.matrix_rank(a)), 105, "rank")
    print("Component analysis | 312 scores, 55 distinct full scores, 113 contrasts, rank 105")
    print("Reversals | 17/110 in 5 reports, 17/109 with a strict maximum, 108 pairs of RQ2 links")


if __name__ == "__main__":
    check_ledgers()
