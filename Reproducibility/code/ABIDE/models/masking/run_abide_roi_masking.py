"""Evaluate strength-matched replacement of selected ROIs on fixed held-out ABIDE models."""

import csv
import hashlib
import json
import sys
from io import StringIO
from pathlib import Path

import numpy as np
import torch
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
ABIDE = HERE.parent / "temporal"
sys.path.insert(0, str(ABIDE))
from run_adjacency_comparison import (  # noqa: E402
    FRAMES, INPUT_DIR, NODE_FEATURES, ROI_COUNT, SEEDS, SITE_NAMES, WINDOWS, correlation, fit, write_rows,
)


DATE = "2026-12-10"
OLD = "2026-12-09"
SIZES = (6, 12, 23)
FRACTIONS = (0, 0.5, 1)
MASK_DRAWS = 24
BOOTSTRAP_DRAWS = 4000


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def load_verified_graphs():
    original = json.loads((ABIDE / f"ABIDE_Order_Results_{OLD}.json").read_text(encoding="utf-8"))
    manifest, predictions = [
        ABIDE / f"ABIDE_{stem}_{OLD}.csv" for stem in ("Input_Manifest", "HeldOut_Predictions")
    ]
    for path in (manifest, predictions):
        assert digest(path) == original["output_sha256"][path.name], path
    assert digest(ABIDE / "run_adjacency_comparison.py") == original["analysis_script_sha256"]
    people = [row for row in read_rows(manifest) if row["status"] == "included"]
    saved = {int(row["analysis_index"]): row for row in read_rows(predictions)}
    graphs = []
    for idx, row in enumerate(people):
        path = INPUT_DIR / row["file"]
        raw = path.read_bytes()
        assert hashlib.sha256(raw).hexdigest() == row["sha256"], path
        header, _, values = raw.decode("utf-8-sig").partition("\n")
        roi_ids = [int(value.lstrip("#")) for value in header.split() if value != "#"]
        assert sorted(roi_ids) == original["roi_ids"], path
        series = np.loadtxt(StringIO(values), dtype=np.float32, ndmin=2)
        assert series.shape == (int(row["frames"]), ROI_COUNT) and len(series) >= FRAMES, path
        data = series[:FRAMES, [roi_ids.index(i) for i in original["roi_ids"]]]
        graphs.append(correlation(data))
        assert (saved[idx]["site"], int(saved[idx]["label"])) == (row["site"], int(row["label"] == "1"))
    assert len(graphs) == len(saved) == original["participant_count"] == 506
    basis = np.linalg.qr(np.random.default_rng(41001).normal(size=(ROI_COUNT, NODE_FEATURES)))[0]
    return np.stack(graphs), basis.astype(np.float32), people, saved, original


def as_static_sequence(message):
    return message[:, None].expand(-1, WINDOWS, -1, -1)


def rank_rois(models, graph, basis, pooled):
    rankings, predictions, gradients = [], [], []
    for model in models:
        message = pooled.detach().requires_grad_(True)
        probability = model(as_static_sequence(message)).sigmoid()
        gradient = torch.autograd.grad(probability.sum(), message)[0].detach().numpy()
        gradients.append(gradient)
        predictions.append(probability.detach().numpy())
    for gradient in [*gradients, np.mean(gradients, axis=0)]:
        effect = (gradient @ basis.T) * graph
        roi_influence = np.abs(effect.sum(axis=1) + effect.sum(axis=2))
        rankings.append(np.argsort(-roi_influence, axis=1, kind="stable"))
    return np.mean(predictions, axis=0, dtype=np.float64), rankings


def masks_for_participant(graph, ranking, participant_index):
    rng = np.random.default_rng(50311 + participant_index)
    strength_order = np.argsort(np.abs(graph).sum(axis=1), kind="stable")
    high_strength = np.zeros(ROI_COUNT, dtype=bool)
    high_strength[strength_order[ROI_COUNT // 2:]] = True
    keep = np.ones((len(SIZES), len(FRACTIONS), MASK_DRAWS, ROI_COUNT), dtype=np.float32)
    for size_idx, k in enumerate(SIZES):
        target = ranking[:k]
        pool = ranking[k:]
        keep[size_idx, 0][:, target] = 0
        for draw in range(MASK_DRAWS):
            ordered = rng.permutation(target)
            replacement = np.empty(k, dtype=int)
            for strength in (False, True):
                positions = high_strength[ordered] == strength
                candidates = pool[high_strength[pool] == strength]
                replacement[positions] = rng.choice(candidates, int(positions.sum()), replace=False)
            keep[size_idx, 1, draw, np.r_[replacement[:k // 2], ordered[k // 2:]]] = 0
            keep[size_idx, 2, draw, replacement] = 0
        assert np.all((1 - keep[size_idx]).sum(axis=-1) == k)
        assert np.all((1 - keep[size_idx][..., high_strength]).sum(axis=-1) == high_strength[target].sum())
    return keep


@torch.inference_mode()
def apply_masks(models, graph, basis, keep):
    flat = keep.reshape(-1, ROI_COUNT)
    sequences = (((flat[:, None, :] * graph) @ basis) * flat[:, :, None])
    inputs = as_static_sequence(torch.from_numpy(sequences))
    predictions = [model(inputs).sigmoid().numpy() for model in models]
    return np.mean(predictions, axis=0, dtype=np.float64).reshape(keep.shape[:-1])


def equal_site_bootstrap(values, labels, sites):
    """Use identical site/diagnosis-stratified participant draws across all columns."""
    rng = np.random.default_rng(57037)
    observations = np.zeros(values.shape[1])
    bootstrap = np.zeros((BOOTSTRAP_DRAWS, values.shape[1]))
    for site in SITE_NAMES:
        selection = sites == site
        total = int(selection.sum())
        observations += values[selection].mean(axis=0)
        for label in (0, 1):
            members = values[selection & (labels == label)]
            n = len(members)
            draws = rng.multinomial(n, np.full(n, 1 / n), size=BOOTSTRAP_DRAWS)
            bootstrap += (draws @ members) / total
    return observations / len(SITE_NAMES), bootstrap / len(SITE_NAMES)


def summarize(masked, baseline, overlap, labels, sites):
    change = 100 * np.abs(masked - baseline[:, None, None, None]).mean(axis=-1)
    contrast = change[:, :, 0] - change[:, :, 2]
    main = contrast.mean(axis=1)
    values = np.column_stack([main, contrast, change.reshape(len(change), -1), overlap])
    estimates, draws = equal_site_bootstrap(values, labels, sites)
    intervals = np.quantile(draws, [0.025, 0.975], axis=0).T
    p = (1 + np.count_nonzero(np.abs(draws[:, 0] - estimates[0]) >= abs(estimates[0]))) / (1 + len(draws))
    dose_rows = []
    for k_idx, k in enumerate(SIZES):
        for f_idx, fraction in enumerate(FRACTIONS):
            idx = 1 + len(SIZES) + k_idx * len(FRACTIONS) + f_idx
            aucs = [roc_auc_score(labels[sites == site], masked[sites == site, k_idx, f_idx, m])
                    for site in SITE_NAMES for m in range(MASK_DRAWS)]
            dose_rows.append({
                "masked_rois": k, "random_replacements": (0, k // 2, k)[f_idx],
                "nominal_replacement_fraction": fraction, "mean_absolute_probability_change_pp": estimates[idx],
                "conditional_ci_low_pp": intervals[idx, 0], "conditional_ci_high_pp": intervals[idx, 1],
                "equal_site_mean_auroc_over_mask_draws": float(np.mean(aucs)),
            })
    summary = {
        "participants": len(labels), "sites": list(SITE_NAMES), "baseline_equal_site_auroc": float(np.mean([
            roc_auc_score(labels[sites == site], baseline[sites == site]) for site in SITE_NAMES
        ])),
        "mask_repeats": MASK_DRAWS, "bootstrap_draws": BOOTSTRAP_DRAWS, "model_fit_seeds": list(SEEDS),
        "primary_selected_minus_random_probability_change_pp": estimates[0],
        "primary_conditional_95pct_bootstrap_ci_pp": intervals[0].tolist(), "primary_centered_bootstrap_p": p,
        "by_roi_count": [{
            "masked_rois": k, "selected_minus_random_probability_change_pp": estimates[1 + idx],
            "conditional_95pct_bootstrap_ci_pp": intervals[1 + idx].tolist(),
            "two_seed_rank_jaccard_on_same_test_participants": estimates[-len(SIZES) + idx],
            "two_seed_jaccard_conditional_95pct_ci": intervals[-len(SIZES) + idx].tolist(),
        } for idx, k in enumerate(SIZES)],
        "primary_site_means_pp": {site: float(main[sites == site].mean()) for site in SITE_NAMES},
    }
    return dose_rows, summary


def main():
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    graphs, basis, people, saved, original = load_verified_graphs()
    pooled = torch.from_numpy(np.stack([graph @ basis for graph in graphs]))
    inputs = as_static_sequence(pooled)
    sites = np.array([row["site"] for row in people])
    labels = np.array([int(row["label"] == "1") for row in people])
    y = torch.from_numpy(labels).float()
    masked = np.empty((len(labels), len(SIZES), len(FRACTIONS), MASK_DRAWS))
    baseline = np.empty(len(labels))
    overlap = np.empty((len(labels), len(SIZES)))
    for site in SITE_NAMES:
        test, train = np.flatnonzero(sites == site), np.flatnonzero(sites != site)
        assert len(test) and len(train) and set(labels[test]) == {0, 1}
        models = [fit(inputs, y, train, "pooled_pearson", seed) for seed in SEEDS]
        baseline[test], (rank_a, rank_b, rank_combined) = rank_rois(models, graphs[test], basis, pooled[test])
        np.testing.assert_allclose(baseline[test], [float(saved[i]["pooled_pearson"]) for i in test], atol=2e-5, rtol=0)
        for j, i in enumerate(test):
            for k_idx, k in enumerate(SIZES):
                first, second = set(rank_a[j, :k]), set(rank_b[j, :k])
                overlap[i, k_idx] = len(first & second) / len(first | second)
            keep = masks_for_participant(graphs[i], rank_combined[j], int(i))
            masked[i] = apply_masks(models, graphs[i], basis, keep)
        print(f"{site}: {len(test)} participants, intact predictions reproduced", flush=True)
    assert np.isfinite(masked).all() and np.isfinite(overlap).all()
    dose, summary = summarize(masked, baseline, overlap, labels, sites)
    assert abs(summary["baseline_equal_site_auroc"] - original["macro_auc"]["pooled_pearson"]) < .001
    summary["maximum_absolute_intact_score_reproduction_error"] = max(
        abs(baseline[i] - float(saved[i]["pooled_pearson"])) for i in range(len(labels))
    )
    dose_path = HERE / f"ABIDE_RQ4_Perturbation_Curve_{DATE}.csv"
    data_path = HERE / f"ABIDE_RQ4_Heldout_Mask_Predictions_{DATE}.npz"
    write_rows(dose_path, dose)
    np.savez_compressed(data_path, baseline=baseline, masked=masked, internal_jaccard=overlap,
                        sites=sites, labels=labels, masked_rois=SIZES, nominal_replacement_fraction=FRACTIONS)
    plan = HERE / f"ABIDE_RQ4_Analysis_Plan_{DATE}.md"
    summary["sha256"] = {path.name: digest(path) for path in (dose_path, data_path, plan, Path(__file__))}
    (HERE / f"ABIDE_RQ4_Perturbation_Results_{DATE}.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
