"""Run paired static, shuffled and ordered FC comparisons on held-out ABIDE sites."""

import csv
import hashlib
import json
from collections import Counter
from io import StringIO
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import torch
from sklearn.metrics import balanced_accuracy_score, roc_auc_score
from torch import nn

from fetch_abide_aal import INPUT_DIR, METADATA, SITE_NAMES, records, series_path

HERE = Path(__file__).resolve().parent
WINDOWS = 6
WINDOW_LENGTH = 18
FRAMES = WINDOWS * WINDOW_LENGTH
ROI_COUNT = 116
NODE_FEATURES = 12
EPOCHS = 28
SEEDS = (104729, 130363)
SHUFFLES = 16
BOOTSTRAPS = 2000
ARMS = ("ordered", "shuffled", "window_mean", "pooled_pearson")
PERTURBED = "ordered_model_shuffled_test"
METHODS = (*ARMS, PERTURBED)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def correlation(series):
    centered = series - series.mean(axis=-2, keepdims=True)
    norm = np.linalg.norm(centered, axis=-2, keepdims=True)
    if np.any(norm <= 1e-8):
        raise ValueError("zero_variance_roi")
    unit = centered / norm
    adjacency = unit.swapaxes(-1, -2) @ unit
    indices = np.arange(adjacency.shape[-1])
    adjacency[..., indices, indices] = 0.0
    return adjacency


def load_inputs():
    generator = np.random.default_rng(41001)
    basis = np.linalg.qr(generator.normal(size=(ROI_COUNT, NODE_FEATURES)))[0].astype(np.float32)
    samples, pooled, people, manifest = [], [], [], []
    atlas_ids = None
    for row in records():
        path = series_path(row)
        item = {"site": row["SITE_ID"], "label": row["DX_GROUP"],
                "subject_id": row["SUB_ID"], "file": path.name, "sha256": "",
                "frames": "", "status": "included"}
        try:
            raw = path.read_bytes()
            item["sha256"] = hashlib.sha256(raw).hexdigest()
            header, _, text = raw.decode("utf-8-sig").partition("\n")
            if not header.lstrip().startswith("#"):
                raise ValueError("unrecognized_roi_header")
            roi_ids = [int(v.lstrip("#")) for v in header.split() if v != "#"]
            if len(roi_ids) != ROI_COUNT or len(set(roi_ids)) != ROI_COUNT:
                raise ValueError("unexpected_roi_count")
            if atlas_ids is None:
                atlas_ids = sorted(roi_ids)
            if sorted(roi_ids) != atlas_ids:
                raise ValueError("unmatched_roi_atlas")
            series = np.loadtxt(StringIO(text), dtype=np.float32, ndmin=2)
            item["frames"] = len(series)
            if series.shape != (len(series), ROI_COUNT):
                raise ValueError("roi_data_header_mismatch")
            if len(series) < FRAMES:
                raise ValueError("fewer_than_108_frames")
            data = series[:FRAMES, [roi_ids.index(i) for i in atlas_ids]]
            if not np.all(np.isfinite(data)):
                raise ValueError("nonfinite_timeseries")
            windowed = correlation(data.reshape(WINDOWS, WINDOW_LENGTH, ROI_COUNT)) @ basis
            static = correlation(data) @ basis
        except FileNotFoundError:
            item["status"] = "download_missing"
        except ValueError as error:
            item["status"] = str(error)
        else:
            samples.append(windowed)
            pooled.append(static)
            people.append(row)
        manifest.append(item)
    assert people, "No validated AAL series"
    assert all(row["status"] != "download_missing" for row in manifest), "Complete the public cache first"
    assert len({row["SUB_ID"] for row in people}) == len(people), "Subject overlap"
    return np.stack(samples), np.stack(pooled), people, manifest, atlas_ids


class GraphGRU(nn.Module):
    def __init__(self):
        super().__init__()
        self.node_map = nn.Sequential(nn.Linear(NODE_FEATURES, 8), nn.GELU())
        self.graph_map = nn.Sequential(nn.Linear(ROI_COUNT * 8, 48), nn.LayerNorm(48), nn.GELU())
        self.temporal = nn.GRU(48, 24, batch_first=True)
        self.output = nn.Linear(24, 1)

    def forward(self, message):
        nodes = self.node_map(message)
        graph = self.graph_map(nodes.flatten(start_dim=2))
        _, state = self.temporal(graph)
        return self.output(state[-1]).squeeze(-1)


def shuffled_windows(x, rng):
    index = rng.random((len(x), WINDOWS)).argsort(axis=1)
    return x[np.arange(len(x))[:, None], index]


def select_input(x, pooled, arm):
    if arm == "window_mean":
        return x.mean(dim=1, keepdim=True).expand_as(x)
    if arm == "pooled_pearson":
        return pooled.unsqueeze(1).expand_as(x)
    return x


def fit(x, label, train, arm, seed):
    torch.manual_seed(seed)
    order_rng = np.random.default_rng(seed + 1)
    shuffle_rng = np.random.default_rng(seed + 2)
    model = GraphGRU()
    optimizer = torch.optim.AdamW(model.parameters(), lr=0.001, weight_decay=0.01)
    positives = label[train].sum()
    loss_fn = nn.BCEWithLogitsLoss(pos_weight=(len(train) - positives) / positives)
    model.train()
    for _ in range(EPOCHS):
        order = order_rng.permutation(train)
        for batch in np.array_split(order, (len(order) + 31) // 32):
            message = x[batch]
            if arm == "shuffled":
                message = shuffled_windows(message, shuffle_rng)
            loss = loss_fn(model(message), label[batch])
            optimizer.zero_grad(set_to_none=True)
            loss.backward()
            optimizer.step()
    return model.eval()


@torch.inference_mode()
def predict(model, message, shuffle_seed=None):
    if shuffle_seed is None:
        return model(message).sigmoid().numpy().astype(np.float64)
    rng = np.random.default_rng(shuffle_seed)
    predictions = [model(shuffled_windows(message, rng)).sigmoid().numpy() for _ in range(SHUFFLES)]
    return np.mean(predictions, axis=0, dtype=np.float64)


def input_control_check():
    rng = np.random.default_rng(9649)
    centers = rng.integers(-16, 17, 256) / 128
    signs = np.array([-1, -1, -1, 1, 1, 1], dtype=np.float64)
    rotation = rng.integers(WINDOWS, size=len(centers))
    blocks = (rotation[:, None] + np.arange(WINDOWS)) % WINDOWS
    # Each row contains the same 3 low and 3 high correlations in a different order.
    block_signs = signs[blocks]
    alternate_signs = np.where((np.arange(WINDOWS) + rotation[:, None]) % 2 == 0, 1, -1)
    group_labels = np.repeat([0, 1], len(centers))
    raw = centers[:, None] + 0.25 * signs
    permutation = rng.random(raw.shape).argsort(axis=1)
    mixed = np.take_along_axis(raw, permutation, axis=1)
    ordered = [centers[:, None] + 0.25 * block_signs, centers[:, None] + 0.25 * alternate_signs]
    varying = [centers[:, None] + v * signs for v in (0.125, 0.375)]
    for arm in ordered:
        assert np.array_equal(np.sort(arm, axis=1), raw)
    assert np.array_equal(varying[0].mean(axis=1), varying[1].mean(axis=1))
    jumps = lambda x: np.square(np.diff(x, axis=1)).mean(axis=1)
    return {
        "order_only": {
            "ordered_transition_score_auc": roc_auc_score(group_labels, np.concatenate([jumps(x) for x in ordered])),
            "shuffled_transition_score_auc": roc_auc_score(group_labels, np.tile(jumps(mixed), 2)),
            "static_mean_score_auc": roc_auc_score(group_labels, np.tile(raw.mean(axis=1), 2)),
        },
        "dispersion_only": {
            "ordered_window_variance_score_auc": roc_auc_score(group_labels, np.concatenate([x.var(axis=1) for x in varying])),
            "shuffled_window_variance_score_auc": roc_auc_score(group_labels, np.concatenate([
                np.take_along_axis(x, permutation, axis=1).var(axis=1) for x in varying
            ])),
            "static_mean_score_auc": roc_auc_score(group_labels, np.tile(varying[0].mean(axis=1), 2)),
        },
    }


def bootstrap_auc(y, scores, site):
    rng = np.random.default_rng(13007 + SITE_NAMES.index(site))
    positive, negative = (y == 1), (y == 0)
    p, n = int(positive.sum()), int(negative.sum())
    assert p > 0 and n > 0, site
    wp = rng.multinomial(p, np.repeat(1 / p, p), size=BOOTSTRAPS)
    wn = rng.multinomial(n, np.repeat(1 / n, n), size=BOOTSTRAPS)
    matrix = scores[positive].T[:, :, None] - scores[negative].T[:, None, :]
    kernels = (matrix > 0) + 0.5 * (matrix == 0)
    return np.stack([((wp @ a) * wn).sum(axis=1) / (p * n) for a in kernels], axis=1)


def pct_interval(samples):
    return [float(v) for v in np.quantile(samples, [0.025, 0.975])]


def write_rows(path, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        out = csv.DictWriter(handle, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def plot_results(site_rows, summary):
    plt.rcParams.update({"font.family": ["Malgun Gothic", "DejaVu Sans"], "axes.spines.top": False,
                         "axes.spines.right": False, "axes.unicode_minus": False, "font.size": 10,
                         "svg.fonttype": "none"})
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.2, 5.1))
    fig.subplots_adjust(left=0.13, right=0.96, top=0.77, bottom=0.19, wspace=0.46)
    fig.text(0.065, 0.95, "Temporal order and classification with the same FC windows", fontsize=18,
             fontweight="bold", va="top", color="#183248")
    fig.text(0.065, 0.855, f"ABIDE I {summary['participant_count']} participants · leave-one-site-out testing · fixed architecture",
             color="#526579")
    fig.text(0.065, 0.035, "Light points show sites. Horizontal lines show 95% intervals conditional on the observed sites.",
             fontsize=8.5, color="#526579")
    colors = ("#245b91", "#097c77", "#b55b17", "#7e658e")
    y_labels = ("Ordered windows", "Shuffled windows", "Mean window graph", "Static Pearson (108 time points)")
    for i, arm in enumerate(ARMS):
        dot = [r["auroc"] for r in site_rows if r["arm"] == arm]
        a.scatter(dot, [i] * len(dot), color=colors[i], s=21, alpha=0.36)
        mean = summary["macro_auc"][arm]
        low, high = summary["macro_auc_ci"][arm]
        a.errorbar(mean, i, xerr=[[mean - low], [high - mean]], fmt="o", color=colors[i],
                   capsize=4, linewidth=1.6, markersize=7)
    a.axvline(0.5, ls="--", color="#8c99a5", lw=1, zorder=0)
    a.set_yticks(range(len(y_labels)), y_labels)
    a.invert_yaxis()
    a.set_xlabel("Test site AUROC")
    a.set_title("A   Classification with four inputs", loc="left", fontweight="bold")
    lookup = {(r["site"], r["arm"]): r["auroc"] for r in site_rows}
    for i, name in enumerate(SITE_NAMES):
        vals = [lookup[name, "ordered"] - lookup[name, "shuffled"],
                lookup[name, "shuffled"] - lookup[name, "window_mean"]]
        for j, v in enumerate(vals):
            b.scatter(v, i + (-0.16, 0.16)[j], color=colors[j], marker=("o", "s")[j], s=29,
                      label=("Ordered − shuffled", "Shuffled − window mean")[j] if i == 0 else None)
    for j, name in enumerate(("order", "window_information")):
        mean = summary["contrasts"][name]["mean_auc_diff"]
        low, high = summary["contrasts"][name]["paired_ci"]
        b.errorbar(mean, len(SITE_NAMES) + (-0.16, 0.16)[j],
                   xerr=[[mean - low], [high - mean]], fmt=("o", "s")[j],
                   color=colors[j], capsize=3, markersize=6, linewidth=1.5)
    b.axvline(0, ls="--", color="#8c99a5", lw=1)
    b.set_yticks(range(len(SITE_NAMES) + 1), [*SITE_NAMES, "Mean"])
    b.invert_yaxis()
    b.set_xlabel("Within-site AUROC difference")
    b.set_title("B   Order and window information", loc="left", fontweight="bold")
    b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.23), ncol=2, frameon=False, fontsize=8.5)
    for ext in ("png", "svg"):
        fig.savefig(HERE / f"Fig_RQ2_Independent_FC_Order_2026-12-09.{ext}", dpi=200, facecolor="white")
    plt.close(fig)


def main():
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    controls = input_control_check()
    assert controls["order_only"] == {
        "ordered_transition_score_auc": 1.0, "shuffled_transition_score_auc": 0.5,
        "static_mean_score_auc": 0.5,
    }
    assert controls["dispersion_only"] == {
        "ordered_window_variance_score_auc": 1.0, "shuffled_window_variance_score_auc": 1.0,
        "static_mean_score_auc": 0.5,
    }
    windows, pooled, people, manifest, atlas_ids = load_inputs()
    y = np.array([row["DX_GROUP"] == "1" for row in people], dtype=np.int64)
    sites = np.array([row["SITE_ID"] for row in people])
    windows, pooled = torch.from_numpy(windows), torch.from_numpy(pooled)
    labels = torch.from_numpy(y).float()
    inputs = {arm: select_input(windows, pooled, arm) for arm in ARMS}
    metrics, seeds, predictions, boot = [], [], [], []
    for site_index, site in enumerate(SITE_NAMES):
        test, train = np.flatnonzero(sites == site), np.flatnonzero(sites != site)
        assert len(test) and set(y[test]) == {0, 1} and set(train).isdisjoint(test)
        test_seed = 71191 + site_index
        fold = {arm: [] for arm in METHODS}
        for arm in ARMS:
            for seed in SEEDS:
                x = inputs[arm]
                model = fit(x, labels, train, arm, seed)
                p = predict(model, x[test], test_seed if arm == "shuffled" else None)
                fold[arm].append(p)
                seeds.append({"site": site, "arm": arm, "seed": seed,
                              "auroc": float(roc_auc_score(y[test], p))})
                if arm == "ordered":
                    fold[PERTURBED].append(predict(model, x[test], test_seed))
        values = np.stack([np.mean(fold[arm], axis=0) for arm in METHODS], axis=1)
        for person_index, scores in zip(test, values):
            predictions.append({"analysis_index": int(person_index), "site": site,
                                "label": int(y[person_index]), **dict(zip(METHODS, map(float, scores)))})
        for arm, p in zip(METHODS, values.T):
            site_auc = roc_auc_score(y[test], p)
            metrics.append({"site": site, "arm": arm, "train_n": len(train), "test_n": len(test),
                            "positive_n": int(y[test].sum()), "auroc": float(site_auc),
                            "balanced_accuracy": float(balanced_accuracy_score(y[test], p >= 0.5))})
        boot.append(bootstrap_auc(y[test], values, site))
        print(site, len(test), [round(row["auroc"], 3) for row in metrics[-len(METHODS):]], flush=True)

    means = np.array([np.mean([r["auroc"] for r in metrics if r["arm"] == arm]) for arm in METHODS])
    bootstrap = np.mean(boot, axis=0)
    contrast_defs = {"order": (0, 1), "window_information": (1, 2), "total_vs_window_mean": (0, 2),
                     "total_vs_pooled": (0, 3), "fixed_model_order_sensitivity": (0, 4)}
    contrasts = {key: {"mean_auc_diff": float(means[i] - means[j]),
                       "paired_ci": pct_interval(bootstrap[:, i] - bootstrap[:, j])}
                 for key, (i, j) in contrast_defs.items()}
    assert sum(r["test_n"] for r in metrics if r["arm"] == "ordered") == len(people)
    assert sorted(r["analysis_index"] for r in predictions) == list(range(len(people)))
    counts = Counter(row["status"] for row in manifest)
    assert counts["included"] == len(people)
    summary = {
        "participant_count": len(people), "inputs_by_status": dict(counts),
        "sites": {site: {"n": int((sites == site).sum()), "asd": int(y[sites == site].sum())} for site in SITE_NAMES},
        "parameter_count": sum(p.numel() for p in GraphGRU().parameters()),
        "windows": WINDOWS, "frames_per_window": WINDOW_LENGTH, "roi_ids": atlas_ids,
        "epochs": EPOCHS, "train_seeds": SEEDS, "test_shuffle_draws": SHUFFLES, "bootstrap_draws": BOOTSTRAPS,
        "macro_auc": dict(zip(METHODS, map(float, means))),
        "macro_auc_ci": {arm: pct_interval(bootstrap[:, i]) for i, arm in enumerate(METHODS)},
        "contrasts": contrasts, "constructed_input_controls": controls,
        "metadata_sha256": sha256(INPUT_DIR / METADATA),
        "analysis_script_sha256": sha256(Path(__file__)),
        "python_packages": {"numpy": np.__version__, "torch": torch.__version__},
    }
    write_rows(HERE / "ABIDE_Input_Manifest_2026-12-09.csv", manifest)
    write_rows(HERE / "ABIDE_Site_Results_2026-12-09.csv", metrics)
    write_rows(HERE / "ABIDE_Seed_Results_2026-12-09.csv", seeds)
    write_rows(HERE / "ABIDE_HeldOut_Predictions_2026-12-09.csv", predictions)
    plot_results(metrics, summary)
    artifacts = ["ABIDE_Input_Manifest_2026-12-09.csv", "ABIDE_Site_Results_2026-12-09.csv",
                 "ABIDE_Seed_Results_2026-12-09.csv", "ABIDE_HeldOut_Predictions_2026-12-09.csv",
                 "Fig_RQ2_Independent_FC_Order_2026-12-09.png",
                 "Fig_RQ2_Independent_FC_Order_2026-12-09.svg"]
    summary["output_sha256"] = {name: sha256(HERE / name) for name in artifacts}
    (HERE / "ABIDE_Order_Results_2026-12-09.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({k: summary[k] for k in ("participant_count", "inputs_by_status", "macro_auc", "contrasts")},
                     indent=2), flush=True)


if __name__ == "__main__":
    main()
