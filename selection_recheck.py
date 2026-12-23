"""Recompute the A/B/C and strict-maximum series from D36.

The reference RNG streams and score ordering are preserved. Local effects
use a direct average of the two slopes. Joint fitting uses an orthonormal
row-space basis. The maximum count is an additional descriptive diagnostic.
"""
import numpy as np
from ledger_checks import DATA, ROOT, read, table, check


def reversal_percentage(base_effect, err):
    # In a locally additive model the component slope is the same under both backgrounds.
    d0 = base_effect + (err[:, :, 1] - err[:, :, 0])
    d1 = base_effect + (err[:, :, 3] - err[:, :, 2])
    eligible = d1 > 0
    if not eligible.any(axis=1).all():
        raise ValueError("Empty gain denominator")
    return (eligible & (d0 < 0)).sum(axis=1) * 100 / eligible.sum(axis=1)


def check_noise_series(v, pos, fitted):
    entries = read(ROOT / "Reproducibility/checks/Extra_shared_score_noise.csv")
    refs = {(q["model"][0], float(q["cell_sd_pp"])): q for q in entries}
    check((len(entries), len(refs)), (21, 21), "A/B/C reference keys")
    x = v[pos]
    local_effect = ((x[:, 1] - x[:, 0]) + (x[:, 3] - x[:, 2])) / 2
    joint_effect = fitted[pos[:, 1]] - fitted[pos[:, 0]]
    for sd in (.25, .5, .75, 1., 1.5, 2., 3.):
        rng = np.random.default_rng(20261221)
        rates = {m: [] for m in "ABC"}
        for _ in range(40):
            e = rng.standard_normal((500, len(pos), 4)) * sd
            shared = rng.standard_normal((500, len(v)))[:, pos] * sd
            rates["A"].append(reversal_percentage(local_effect, e))
            rates["B"].append(reversal_percentage(local_effect, shared))
            rates["C"].append(reversal_percentage(joint_effect, shared))
        for model, blocks in rates.items():
            values = np.concatenate(blocks)
            q = refs[model, sd]
            check((int(q["simulations"]), int(q["seed"])), (len(values), 20261221), "noise series")
            observed = [values.mean(), *np.quantile(values, [.025, .975]),
                        values.std(ddof=1) / np.sqrt(len(values))]
            expected = [float(q[f]) for f in ("mean_rate_pct", "low_2_5_pct", "high_97_5_pct", "mc_se_of_mean_pct")]
            np.testing.assert_allclose(observed, expected, rtol=0, atol=1e-9)
        if sd == 2:
            print("SD 2 pp | " + " | ".join(f"{k} {np.mean(vs):.6f}%" for k, vs in rates.items()))
    print("A/B/C | 21 reference rows reproduced by direct component slopes")


def run():
    slots, values, coordinates = {}, [], []
    for row in table(36):
        coords = []
        for label in ["y00", "y10", "y01", "y11"]:
            key = tuple(row[k] for k in ["screen_id", "location", "task", label + "_row"])
            if key not in slots:
                slots[key] = len(values)
                values.append(float(row[label]))
            coord = slots[key]
            check(values[coord], float(row[label]), str(key))
            coords.append(coord)
        coordinates.append(coords)
    v = np.array(values)
    pos = np.array(coordinates)
    design = np.zeros((len(pos), len(v)))
    for i, p in enumerate(pos):
        design[i, p] = [1., -1., -1., 1.]
    _, singular, basis = np.linalg.svd(design, full_matrices=False)
    rows = basis[singular > 1e-10]
    check(rows.shape, (105, 312), "rank and source count")
    fitted = v - rows.T @ (rows @ v)
    np.testing.assert_allclose(design @ fitted, 0, atol=1e-9)
    check_noise_series(v, pos, fitted)
    seed = 20261222
    rng = np.random.default_rng(seed)
    reference = read(DATA / "CMPB_V3" / "selection_results.csv")
    lookup = {(float(q["sd_pp"]), q["rule"]): q for q in reference}
    levels = [.25, .5, .75, 1., 1.5, 2., 3.]
    check(len(lookup), 14, "stored scenarios")
    # Common standard normal draws across SDs, streamed to limit memory.
    samples = {sd: [] for sd in levels}
    for _ in range(100):
        z = rng.standard_normal((200, 312))
        for sd in levels:
            m = fitted + sd * z
            a, b, c, e = (m[:, j] for j in pos.T)
            full = e > c
            lower = b < a
            best = full & (e > a) & (e > b)
            n = full.sum(axis=1)
            k = best.sum(axis=1)
            if (k == 0).any():
                raise ValueError("Undefined conditional rate")
            samples[sd].append(np.column_stack([100 * (full & lower).sum(1) / n,
                                                100 * (best & lower).sum(1) / k, k]))
    for sd in levels:
        arr = np.vstack(samples[sd])
        for i, rule in enumerate(["positive_full", "full_strict_max"]):
            q = lookup[sd, rule]
            check(len(arr), int(q["draws"]), rule)
            observed = [np.mean(arr[:, i]), *np.quantile(arr[:, i], [.025, .975]), arr[:, 2].mean()]
            expected = [float(q[f]) for f in ["mean_pct", "q025", "q975", "mean_strict_max"]]
            np.testing.assert_allclose(observed, expected, rtol=0, atol=1e-9)
        print(f"SD {sd:4.2f} pp | positive {arr[:, 0].mean():6.3f}% | strict {arr[:, 1].mean():6.3f}%"
              f" | mean strict count {arr[:, 2].mean():7.3f} | draws with >=109 strict {int((arr[:, 2]>=109).sum())}/20000")
    print("Selection | 14 rows reproduced by row-space projection")


if __name__ == "__main__":
    run()
