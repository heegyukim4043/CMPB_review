"""Recheck ROI masking using a training-mean fill and an inclusive random control."""

import json
from math import comb
from pathlib import Path

import numpy as np
import torch

import run_abide_roi_masking as original


HERE = Path(__file__).resolve().parent
DATE = original.DATE
MASK_TYPES = ("zero", "training_site_excluded_mean")
POOLS = ("outside_top_k", "all_strength_matched_rois")


def inclusive_keep(graph, ranking, index):
    rng = np.random.default_rng(74011 + index)
    order = np.argsort(np.abs(graph).sum(axis=1), kind="stable")
    strata = (order[:original.ROI_COUNT // 2], order[original.ROI_COUNT // 2:])
    result = np.ones((len(original.SIZES), original.MASK_DRAWS, original.ROI_COUNT), dtype=np.float32)
    for i, k in enumerate(original.SIZES):
        targets = ranking[:k]
        for stratum in strata:
            quota = int(np.isin(targets, stratum).sum())
            for draw in range(original.MASK_DRAWS):
                result[i, draw, rng.choice(stratum, quota, replace=False)] = 0
            assert np.all(np.count_nonzero(result[i][:, stratum] == 0, axis=-1) == quota)
        assert np.all(np.count_nonzero(result[i] == 0, axis=-1) == k)
    return result


@torch.inference_mode()
def replace_with_mean(models, graph, train_mean, basis, keep):
    flat = keep.reshape(-1, original.ROI_COUNT)
    # The outer mask keeps all unmasked edges and replaces incident edges once.
    unmasked_deviation = ((flat[:, None, :] * (graph - train_mean)) @ basis) * flat[:, :, None]
    messages = unmasked_deviation + train_mean @ basis
    inputs = original.as_static_sequence(torch.from_numpy(messages))
    predictions = [model(inputs).sigmoid().numpy() for model in models]
    return np.mean(predictions, axis=0, dtype=np.float64).reshape(keep.shape[:-1])


def random_jaccard(k):
    n = original.ROI_COUNT
    return sum(comb(k, i) * comb(n - k, k - i) / comb(n, k) * i / (2 * k - i)
               for i in range(k + 1))


def summarize(probabilities, baseline, labels, sites):
    # Probabilities have participant, intervention, K, selection group and draw axes.
    response = 100 * np.abs(probabilities - baseline[:, None, None, None, None]).mean(axis=-1)
    contrasts = response[:, :, :, 0, None] - response[:, :, :, 1:]
    estimands = np.concatenate((contrasts, contrasts.mean(axis=2, keepdims=True)), axis=2)
    estimate, draws = original.equal_site_bootstrap(estimands.reshape(len(labels), -1), labels, sites)
    estimate = estimate.reshape(estimands.shape[1:])
    bounds = np.quantile(draws, [0.025, 0.975], axis=0).reshape((2, *estimate.shape))
    rows = []
    for mi, mask_type in enumerate(MASK_TYPES):
        for ki, k in enumerate((*original.SIZES, "all_doses")):
            for ri, pool in enumerate(POOLS):
                rows.append({
                    "intervention": mask_type, "masked_rois": k, "random_candidate_pool": pool,
                    "selected_minus_random_absolute_probability_change_pp": estimate[mi, ki, ri],
                    "conditional_ci_low_pp": bounds[0, mi, ki, ri],
                    "conditional_ci_high_pp": bounds[1, mi, ki, ri],
                })
    return rows


def main():
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    graphs, basis, people, saved, _ = original.load_verified_graphs()
    pooled = torch.from_numpy(np.stack([graph @ basis for graph in graphs]))
    inputs = original.as_static_sequence(pooled)
    labels = np.array([int(row["label"] == "1") for row in people])
    sites = np.array([row["site"] for row in people])
    y = torch.from_numpy(labels).float()
    n = len(labels)
    previous_path = HERE / f"ABIDE_RQ4_Heldout_Mask_Predictions_{DATE}.npz"
    previous_stats = json.loads((HERE / f"ABIDE_RQ4_Perturbation_Results_{DATE}.json").read_text(encoding="utf-8"))
    assert original.digest(previous_path) == previous_stats["sha256"][previous_path.name]
    with np.load(previous_path, allow_pickle=False) as data:
        last_baseline = data["baseline"]
        last_masks = data["masked"][:, :, [0, 2], :]
        overlap = data["internal_jaccard"]
        np.testing.assert_array_equal(sites, data["sites"])
        np.testing.assert_array_equal(labels, data["labels"])
    probabilities = np.empty((n, len(MASK_TYPES), len(original.SIZES), 3, original.MASK_DRAWS))
    baseline = np.empty(n)
    for site in original.SITE_NAMES:
        test, train = np.flatnonzero(sites == site), np.flatnonzero(sites != site)
        assert len(test) and len(train) and set(labels[test]) == {0, 1}
        train_mean = graphs[train].mean(axis=0)
        models = [original.fit(inputs, y, train, "pooled_pearson", seed) for seed in original.SEEDS]
        baseline[test], (_, _, rankings) = original.rank_rois(models, graphs[test], basis, pooled[test])
        np.testing.assert_array_equal(baseline[test], last_baseline[test])
        for j, i in enumerate(test):
            keep = original.masks_for_participant(graphs[i], rankings[j], int(i))[:, [0, 2], :, :]
            included = inclusive_keep(graphs[i], rankings[j], int(i))
            keep = np.concatenate((keep, included[:, None, :, :]), axis=1)
            probabilities[i, 0] = original.apply_masks(models, graphs[i], basis, keep)
            probabilities[i, 1] = replace_with_mean(models, graphs[i], train_mean, basis, keep)
        print(f"{site}: fixed scores verified and both masking baselines tested", flush=True)
    np.testing.assert_allclose(probabilities[:, 0, :, :2], last_masks, atol=1e-6, rtol=0)
    assert np.all(np.isfinite(probabilities))
    rows = summarize(probabilities, baseline, labels, sites)
    expected = np.array([random_jaccard(k) for k in original.SIZES])
    observed = np.mean([overlap[sites == site].mean(axis=0) for site in original.SITE_NAMES], axis=0)
    overlap_rows = [
        {"masked_rois": k, "observed_same_participant_two_seed_jaccard": float(obs),
         "expected_under_independent_uniform_selection": float(exp), "observed_over_uniform_expectation": float(obs / exp)}
        for k, obs, exp in zip(original.SIZES, observed, expected)
    ]
    table = HERE / f"ABIDE_RQ4_Mask_Sensitivity_{DATE}.csv"
    chance = HERE / f"ABIDE_RQ4_Jaccard_Null_{DATE}.csv"
    record = HERE / f"ABIDE_RQ4_Sensitivity_Predictions_{DATE}.npz"
    original.write_rows(table, rows)
    original.write_rows(chance, overlap_rows)
    np.savez_compressed(record, probabilities=probabilities, baseline=baseline, labels=labels, sites=sites,
                        masked_rois=original.SIZES, intervention=MASK_TYPES,
                        selection=("top_k", *POOLS))
    summary = {
        "participants": n, "sites": list(original.SITE_NAMES), "baseline_auroc": previous_stats["baseline_equal_site_auroc"],
        "repeated_masks_per_random_condition": original.MASK_DRAWS, "bootstrap_draws": original.BOOTSTRAP_DRAWS,
        "primary_predictions_reproduced": True,
        "joint_dose_estimates": [r for r in rows if r["masked_rois"] == "all_doses"],
        "jaccard_expectations": overlap_rows,
        "sha256": {p.name: original.digest(p) for p in (table, chance, record, Path(__file__),
                    HERE / f"ABIDE_RQ4_Mask_Sensitivity_Plan_{DATE}.md")},
    }
    (HERE / f"ABIDE_RQ4_Mask_Sensitivity_Results_{DATE}.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary["joint_dose_estimates"], indent=2), flush=True)


if __name__ == "__main__":
    main()
