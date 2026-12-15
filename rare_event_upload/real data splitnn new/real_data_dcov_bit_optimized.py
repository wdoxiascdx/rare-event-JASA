"""Two-stage BIT screening and SplitNN, 100 stratified 80/20 splits, 30 epochs.

Run beside features_preprocessed.csv with --device cuda --threads 18.
Use --report RUN_FOLDER to summarize existing results without training.
"""

import argparse
import hashlib
import json
import math
import os
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from itertools import combinations
from io import BytesIO
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile, ZIP_DEFLATED

# Parallelize across groups, with one numerical thread per worker.
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
from scipy.spatial.distance import cdist, pdist
from scipy.stats import norm
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import train_test_split
from torch import nn

SEED = 20261126
SPLITS = range(1, 101)
METHODS = ("BIT_s5", "BIT_s10", "BIT_s15", "BIT_2logn")
K_VALUES = (60, 80, 100, 120, 140)
GROUP_SIZE, ALPHA = 50, 0.05
GROUP_SIZES, GROUPINGS = (25, 50, 100), range(1, 6)
EPOCHS, BATCH_SIZE, LR = 30, 512, 0.0001
CONTEXT = {"CITY", "MERCHANTMCCCODE", "MERENTITYMANAGEMENT"}
BLOCK = 1024


def seed(*keys):
    key = json.dumps([SEED, *keys], separators=(",", ":"))
    return int.from_bytes(hashlib.sha256(key.encode()).digest()[:4], "little")


def rng(*keys):
    return np.random.default_rng(seed(*keys))


def read_data(path):
    df = pd.read_csv(path, dtype=np.float64, encoding="utf-8-sig")
    y = df.pop("Y")
    if not y.isin([0, 1]).all():
        raise ValueError("Y must be binary.")
    exclude = {"cash_cnt", "cash_ratio", "MERCHANTID", "BSMERGISADDR"}
    cols = [c for c in df if c not in exclude and not c.endswith(("__missing", "=__MISSING__"))]
    return df[cols], y.to_numpy(dtype=np.int64)


def split_rows(y, split):
    train, test = train_test_split(np.arange(len(y)), test_size=0.20, stratify=y,
                                   random_state=seed("outer_split", split))
    return np.sort(train), np.sort(test)


def build_features(train):
    """Use training values alone to remove constant and duplicate columns."""
    seen = set()

    def keep(x):
        if np.ptp(x) == 0:
            return False
        key = hashlib.sha256(np.ascontiguousarray(x)).digest()
        if key in seen:
            return False
        seen.add(key)
        return True

    names = [c for c in train if keep(train[c].to_numpy())]
    base = np.asfortranarray(train[names].to_numpy())
    # Column -1 is a unit column, so main effects and products share one formula.
    base = np.column_stack((base, np.ones(len(train))))
    pairs = [(i, -1) for i in range(len(names))]
    numeric = {i for i, name in enumerate(names) if "=" not in name}
    context = {i for i, name in enumerate(names) if "=" in name and name.split("=")[0] in CONTEXT}
    for i, j in combinations(range(len(names)), 2):
        if ((i in numeric and j in numeric) or (i in context and j in numeric)
                or (i in numeric and j in context)):
            if keep(base[:, i] * base[:, j]):
                pairs.append((i, j))
    return base, np.asarray(pairs, dtype=np.int64), names


def expand(base, pairs, rows=None):
    i, j = pairs.T
    idx = slice(None) if rows is None else rows[:, None]
    return base[idx, i] * base[idx, j]


# Groupwise BIT and marginal ranking
def sample_controls(y, split, method):
    controls = np.flatnonzero(y == 0)
    cases = np.flatnonzero(y == 1)
    s = 2 * math.log(len(y)) if method == "BIT_2logn" else int(method[5:])
    target = math.floor(s * len(cases))
    if len(cases) < 2 or target >= len(controls):
        raise ValueError(f"Insufficient training cases or controls for {method}.")
    draw = rng("control_sampling", split, method).random(len(controls))
    chosen = controls[draw < target / len(controls)]
    m = len(chosen)
    if m < 2:
        raise ValueError("BIT sampled fewer than two controls.")
    return chosen, cases, s, m * (m - 1) / (target * (target - 1))


def within(x):
    """Visit each unordered pair once, keeping only one distance block in memory."""
    for i in range(0, len(x), BLOCK):
        a = x[i:i + BLOCK]
        for j in range(i, len(x), BLOCK):
            yield i, j, pdist(a) if i == j else cdist(a, x[j:j + BLOCK])


def nonzero_rows(x):
    """Keep nonzero rows and count copies of the zero vector within this group."""
    a = np.ascontiguousarray(x[np.any(x != 0, axis=1)])
    count = len(x) - len(a)
    return a, count, np.linalg.norm(a, axis=1).sum()


def dcov(x, y):
    # Every zero-to-v distance equals ||v||. Count those pairs exactly, using
    # the original sample sizes in the U-statistic and in the BIT correction.
    m, n = len(x), len(y)
    x, zeros_x, norm_x = nonzero_rows(x)
    y, zeros_y, norm_y = nonzero_rows(y)
    a = zeros_x * norm_x + math.fsum(d.sum() for _, _, d in within(x))
    b = zeros_y * norm_y + math.fsum(d.sum() for _, _, d in within(y))
    cross = zeros_y * norm_x + zeros_x * norm_y
    cross += math.fsum(cdist(x[i:i + BLOCK], y[j:j + BLOCK]).sum()
                       for i in range(0, len(x), BLOCK) for j in range(0, len(y), BLOCK))
    return 4 * cross / (m * n) - 4 * a / (m * (m - 1)) - 4 * b / (n * (n - 1))


def xi_hat(x, y):
    n = len(x)
    means = np.zeros(n)
    for i in range(0, n, BLOCK):
        for j in range(0, len(y), BLOCK):
            means[i:i + BLOCK] += cdist(x[i:i + BLOCK], y[j:j + BLOCK]).sum(axis=1)
    means /= len(y)
    count = n * (n - 1) // 2
    total, scale = 0.0, means.max()
    for _, _, d in within(x):
        total += d.sum()
        scale = max(scale, d.max(initial=0))
    offset = total / count - 2 * means.mean()
    squares = peak = 0.0
    for i, j, d in within(x):
        a = means[i:i + BLOCK]
        if i == j:
            left, right = np.triu_indices(len(a), 1)
            z = a[left] + a[right] - d + offset
        else:
            z = a[:, None] + means[None, j:j + BLOCK] - d + offset
        squares += np.square(z).sum()
        peak = max(peak, np.abs(z).max(initial=0))
    return 0.0 if peak <= 64 * np.finfo(float).eps * scale else 4 * squares / count


def calibrate(base, pairs, first_draw, split, size, grouping, group):
    """Retry a zero variance estimate on larger, disjoint training samples."""
    used = draw = first_draw
    n1 = len(draw) // 2
    for attempt in range(5):
        if attempt:
            pool = np.setdiff1d(np.arange(len(base)), used, assume_unique=True)
            q = min(n1 * 2**attempt, len(pool) // 2)
            if q < 2:
                return xi, attempt - 1, len(i)
            draw = rng("variance_retry", split, size, grouping, group, attempt).choice(
                pool, 2 * q, replace=False)
            used = np.concatenate((used, draw))
        i, j = np.split(draw, 2)
        xi = xi_hat(expand(base, pairs, i), expand(base, pairs, j))
        if xi > 0:
            break
    return xi, attempt, len(i)


def marginal(x, y, pairs, factor):
    """Sorted columns and prefix sums give the exact univariate distance sums."""
    x, y = expand(x, pairs), expand(y, pairs)
    x.sort(axis=0)
    y.sort(axis=0)
    m, n = len(x), len(y)
    wx, wy = 2.0 * np.arange(m) - m + 1, 2.0 * np.arange(n) - n + 1
    prefix = np.vstack((np.zeros(x.shape[1]), x.cumsum(axis=0)))
    scores = []
    for a, b, sums in zip(x.T, y.T, prefix.T):
        j = np.searchsorted(a, b)
        cross = ((2 * j - m) * b + sums[-1] - 2 * sums[j]).sum()
        value = 4 * cross / (m * n) - 4 * (wx @ a) / (m * (m - 1)) - 4 * (wy @ b) / (n * (n - 1))
        scores.append(factor * value)
    return scores


def screen(base, y, pairs, split, size, grouping, pool, folder, train_rows):
    """All row positions used in this function are local to the training sample."""
    start = perf_counter()
    critical = norm.isf(ALPHA)
    order = np.arange(len(pairs))
    if grouping:
        order = rng("groups", split, size, grouping).permutation(order)
    groups = [order[i:i + size] for i in range(0, len(order), size)]
    n1 = int(y.sum())
    draw = rng("pooled_variance", split).choice(len(y), 2 * n1, replace=False)

    def variance(g):
        return calibrate(base, pairs[groups[g]], draw, split, size, grouping, g)

    estimates = list(pool.map(variance, range(len(groups))))
    calibration = perf_counter() - start
    results = {}
    for method in METHODS:
        start = perf_counter()
        controls, cases, s, factor = sample_controls(y, split, method)
        x0, x1 = np.asfortranarray(base[controls]), np.asfortranarray(base[cases])

        def test_group(g):
            cols = pairs[groups[g]]
            value = factor * dcov(expand(x0, cols), expand(x1, cols))
            xi, retries, q = estimates[g]
            se = (1 + 1 / s) * math.sqrt(2 * xi) / n1
            z = value / se if se else np.nan
            # Retain unresolved groups without declaring them significant.
            return dict(group=g + 1, n_features=len(cols), statistic=value, xi_hat=xi,
                        variance_retries=retries, variance_sample_size_each=q, z=z,
                        p_value=norm.sf(z), retained=(se == 0 or z > critical))

        tests = list(pool.map(test_group, range(len(groups))))
        retained = [cols for cols, result in zip(groups, tests) if result["retained"]]
        ids = np.sort(np.concatenate(retained)) if retained else np.empty(0, dtype=int)
        coarse = perf_counter() - start
        start = perf_counter()

        def score(batch):
            return marginal(x0, x1, pairs[batch], factor)

        batches = [ids[i:i + 64] for i in range(0, len(ids), 64)]
        scores = np.array([v for batch in pool.map(score, batches) for v in batch])
        order = np.argsort(-scores, kind="stable")
        ranked = ids[order]
        fine = perf_counter() - start
        seconds = calibration + coarse + fine
        summary = dict(split=split, method=method, G=size, grouping=grouping, s=s,
                       n_train=len(y), n1_train=n1, sampled_controls=len(controls),
                       n_candidates=len(pairs), n_retained=len(ids), retained_fraction=len(ids) / len(pairs),
                       groups=len(groups), discarded_groups=len(groups) - len(retained),
                       unresolved_variance_groups=sum(xi == 0 for xi, _, _ in estimates),
                       variance_seconds=calibration, coarse_seconds=coarse, fine_seconds=fine,
                       screening_seconds=seconds)
        results[method] = (ranked[:max(K_VALUES)], summary)
        path = folder / method
        path.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(tests).to_csv(path / "group_tests.csv", index=False)
        pd.DataFrame(dict(rank=np.arange(1, len(ids) + 1), feature_id=ranked,
                          statistic=scores[order])).to_csv(path / "ranking.csv", index=False)
        i, j = np.split(draw, 2)
        np.savez_compressed(path / "sampling_indices.npz", control=train_rows[controls],
                            case=train_rows[cases], calibration_I=train_rows[i], calibration_J=train_rows[j])
        print(f"Split {split}  G={size}  grouping={grouping}  {method}  "
              f"{len(ids)}/{len(pairs)} retained  {seconds:.2f}s", flush=True)
    return results


# SplitNN
def batch_features(x, left, right):
    # Keep only the base columns on the device, even for the all-feature model.
    return x.index_select(1, left).mul_(x.index_select(1, right)).float()


def capture_step(step, model, optimizers, x, y, stream):
    """Capture a full CUDA batch and undo all warm-up updates before epoch 1."""
    initial = {k: v.cpu() for k, v in model.state_dict().items()}
    stream.wait_stream(torch.cuda.current_stream())
    with torch.cuda.stream(stream):
        for _ in range(3):
            step(x, y)
    torch.cuda.current_stream().wait_stream(stream)
    graph = torch.cuda.CUDAGraph()
    with torch.cuda.graph(graph, stream=stream):
        step(x, y)
    model.load_state_dict(initial)
    for opt in optimizers:
        for state in opt.state.values():
            for value in state.values():
                value.zero_()
    return graph


def train_model(x, y, left, right, split, stream):
    torch.manual_seed(seed("network_init", split))
    client = nn.Sequential(nn.Linear(len(left), 4096), nn.ReLU(), nn.Dropout(0.2),
                           nn.Linear(4096, 128), nn.ReLU(), nn.Dropout(0.2))
    server = nn.Sequential(nn.Linear(128, 64), nn.BatchNorm1d(64), nn.ReLU(),
                           nn.Dropout(0.2), nn.Linear(64, 2), nn.LogSoftmax(dim=1))
    model = nn.Sequential(client, server).to(x.device)
    loss_fn = nn.NLLLoss(weight=len(y) / torch.bincount(y).float())
    opts = [torch.optim.Adam(net.parameters(), lr=LR, foreach=False,
                             fused=x.is_cuda, capturable=x.is_cuda) for net in model]
    total_loss = torch.zeros((), device=x.device)

    def step(xb, yb):
        for opt in opts:
            opt.zero_grad(set_to_none=False)
        hidden = client(xb)
        cut = hidden.detach().requires_grad_(True)
        loss = loss_fn(server(cut), yb)
        loss.backward()
        hidden.backward(cut.grad)
        for opt in opts:
            opt.step()
        total_loss.add_(loss.detach() * len(yb))

    graph = None
    if x.is_cuda and len(y) >= BATCH_SIZE:
        static_x = batch_features(x[:BATCH_SIZE], left, right)
        static_y = y[:BATCH_SIZE].clone()
        graph = capture_step(step, model, opts, static_x, static_y, stream)

    history = []
    for epoch in range(1, EPOCHS + 1):
        torch.manual_seed(seed("network_epoch", split, epoch))
        order = rng("minibatch_order", split, epoch).permutation(len(y))
        batches = list(torch.as_tensor(order, device=x.device).split(BATCH_SIZE))
        if len(batches[-1]) == 1:  # BatchNorm needs at least two observations.
            batches[-2:] = [torch.cat(batches[-2:])]
        total_loss.zero_()
        if x.is_cuda:
            torch.cuda.synchronize()
        start = perf_counter()
        for rows in batches:
            xb = batch_features(x.index_select(0, rows), left, right)
            yb = y.index_select(0, rows)
            if graph is not None and len(rows) == BATCH_SIZE:
                static_x.copy_(xb)
                static_y.copy_(yb)
                graph.replay()
            else:
                step(xb, yb)
        if x.is_cuda:
            torch.cuda.synchronize()
        seconds = perf_counter() - start
        loss = total_loss.item() / len(y)
        if not math.isfinite(loss):
            raise FloatingPointError("Non-finite training loss.")
        history.append(dict(epoch=epoch, loss=loss, train_seconds=seconds))
        if epoch == 1 or epoch % 5 == 0:
            print(f"  Epoch {epoch:2d}/{EPOCHS}  loss={loss:.6f}  {seconds:.3f}s", flush=True)
    if graph is not None:
        graph.reset()
    return model, pd.DataFrame(history)


@torch.no_grad()
def predict(model, test, left, right):
    model.eval()
    return torch.cat([model(batch_features(x, left, right)).exp()[:, 1]
                      for x in test.split(BATCH_SIZE)]).cpu().numpy()


def run_models(base, y, test, test_y, test_rows, pairs, screens, split, device, stream, folder):
    x = torch.as_tensor(np.ascontiguousarray(base), device=device)
    labels = torch.as_tensor(y, device=device)
    x_test = torch.as_tensor(np.ascontiguousarray(test), device=device)
    jobs = [(m, k) for m in METHODS for k in K_VALUES] + [("NoScreening", "all")]
    # Rotate the order across splits to balance timing comparisons.
    offset = (split - 1) * 4 % len(jobs)
    jobs = jobs[offset:] + jobs[:offset]
    if split % 2 == 0:
        jobs.reverse()
    for number, (method, k) in enumerate(jobs, 1):
        if k == "all":
            ids, cost = np.arange(len(pairs)), 0.0
        else:
            ranked, info = screens[method]
            ids, cost = ranked[:k], info["screening_seconds"]
        if not len(ids):
            raise ValueError(f"No retained features for split {split}, {method}.")
        print(f"Split {split}  [{number}/{len(jobs)}]  {method}  K={k}  d={len(ids)}", flush=True)
        if x.is_cuda:
            torch.cuda.synchronize()
        fit_start = perf_counter()
        # Feed the top K features in descending order of their marginal BIT statistics.
        cols = pairs[ids].copy()
        cols[cols == -1] = x.shape[1] - 1
        left, right = torch.as_tensor(cols.T.copy(), device=device)
        model, history = train_model(x, labels, left, right, split, stream)
        if x.is_cuda:
            torch.cuda.synchronize()
        fit_with_setup = perf_counter() - fit_start
        probability = predict(model, x_test, left, right)
        auc = roc_auc_score(test_y, probability)
        training = history.train_seconds.sum()
        path = folder / "networks" / method / ("all" if k == "all" else f"K{k}")
        path.mkdir(parents=True, exist_ok=True)
        history.to_csv(path / "training_history.csv", index=False)
        np.savez_compressed(path / "predictions.npz", feature_ids=ids, ranked_feature_ids=ids,
                            test_rows=test_rows,
                            test_y=test_y, test_probability=probability)
        del model
        if x.is_cuda:
            torch.cuda.empty_cache()
        print(f"  Test AUC={auc:.6f}  training={training:.2f}s", flush=True)
        yield dict(split=split, method=method, K=k, selected_count=len(ids), n_train=len(y),
                   n_test=len(test_y), epochs_run=len(history), test_auc=auc, screening_seconds=cost,
                   training_seconds=training, screening_plus_training_seconds=cost + training,
                   training_with_setup_seconds=fit_with_setup,
                   screening_plus_training_with_setup_seconds=cost + fit_with_setup)


# Summaries and figures
def compare_splits(df, output):
    """Compare all four methods within a split. Missing baselines stay missing."""
    bit = df[df.method.isin(METHODS)].copy()
    bit["K"] = bit.K.astype(int)
    # Use the same split IDs across the five K values, including in partial runs.
    auc = bit.pivot(index="split", columns=["K", "method"], values="test_auc")
    grid = pd.MultiIndex.from_product([K_VALUES, METHODS])
    auc = auc.reindex(columns=grid).dropna() * 100
    if auc.empty:
        print("Waiting for one complete set of 20 BIT models.")
        return
    rows, previous = [], None
    for k in K_VALUES:
        a = auc[k]
        means = a.mean()
        rows.append(dict(K=k, splits=len(a), **{m+"_pct": means[m] for m in METHODS},
                         mean_auc_pct=means.mean(), range_of_means_pp=means.max()-means.min(),
                         mean_within_split_range_pp=(a.max(axis=1)-a.min(axis=1)).mean(),
                         mean_abs_change_vs_previous_K_pp=(
                             (a-previous).abs().to_numpy().mean() if previous is not None else np.nan)))
        previous = a
    pd.DataFrame(rows).to_csv(output / "auc_stability.csv", index=False)

    full = df[df.method == "NoScreening"].set_index("split")
    matched = bit[bit.split.isin(auc.index.intersection(full.index))].copy()
    if matched.empty:
        print("No matched full-feature baseline yet. Only AUC stability is available.")
        return
    fields = [("compute", "screening_plus_training_seconds", "training_seconds")]
    if "training_with_setup_seconds" in matched:
        fields.append(("with_setup", "screening_plus_training_with_setup_seconds",
                       "training_with_setup_seconds"))
    tables = []
    for scope, total, reference in fields:
        matched["baseline"] = matched.split.map(full[reference])
        matched["faster"] = matched[total] < matched.baseline
        table = matched.groupby(["method", "K"], as_index=False).agg(
            paired_splits=("split", "size"), faster_splits=("faster", "sum"),
            mean_bit_total_s=(total, "mean"), mean_full_s=("baseline", "mean"))
        table["scope"] = scope
        table["mean_saved_s"] = table.mean_full_s - table.mean_bit_total_s
        table["saving_pct"] = 100 * table.mean_saved_s / table.mean_full_s
        tables.append(table)
    pd.concat(tables).to_csv(output / "time_comparison.csv", index=False)


def existing_results(path):
    if path.is_dir():
        path = path / "model_results.csv"
    if path.suffix.lower() == ".zip":
        with ZipFile(path) as z:
            files = [f for f in z.namelist() if Path(f).name == "model_results.csv"]
            if len(files) != 1:
                raise ValueError("Expected exactly one model_results.csv in the archive.")
            return pd.read_csv(BytesIO(z.read(files[0])))
    return pd.read_csv(path)


def save_figure(fig, path):
    fig.tight_layout()
    fig.savefig(path.with_suffix(".pdf"))
    fig.savefig(path.with_suffix(".png"), dpi=220)
    plt.close(fig)


def summarize_models(models, output):
    df = pd.DataFrame(models)
    summary = df.groupby(["method", "K"], sort=False, as_index=False).agg(
        completed_splits=("split", "size"), mean_test_auc=("test_auc", "mean"),
        sd_test_auc=("test_auc", "std"), mean_screening_seconds=("screening_seconds", "mean"),
        mean_training_seconds=("training_seconds", "mean"),
        mean_screening_plus_training_seconds=("screening_plus_training_seconds", "mean"))
    summary = summary.sort_values(["method", "K"])
    summary.to_csv(output / "model_summary.csv", index=False)
    for k in K_VALUES:
        rows = df[df.K.isin([k, "all"])]
        by_method = rows.groupby("method").agg(
            completed_splits=("split", "size"), test_auc=("test_auc", "mean"),
            screening_seconds=("screening_seconds", "mean"), training_seconds=("training_seconds", "mean"),
            total_seconds=("screening_plus_training_seconds", "mean")).loc[[*METHODS, "NoScreening"]]
        by_method["time_saving_pct"] = 100 * (1 - by_method.total_seconds / by_method.total_seconds.iloc[-1])
        by_method.to_csv(output / f"timing_K{k}.csv")
        if k == 140:
            timing = by_method

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 4))
    labels = [r"$s=5$", r"$s=10$", r"$s=15$", r"$s=2\log n$"]
    ticks = labels + ["All features"]
    ax.barh(ticks, timing.screening_seconds, label="Screening")
    ax.barh(ticks, timing.training_seconds, left=timing.screening_seconds, label="SplitNN")
    ax.invert_yaxis()
    ax.set(xlabel="Time per split (s)", title="(a) Screening and training (K=140)")
    for method, label in zip(METHODS, labels):
        rows = summary[summary.method == method].sort_values("K")
        bx.plot(rows.K, rows.mean_test_auc, "o-", label=label)
    bx.set(xticks=K_VALUES, xlabel="Number of selected features", ylabel="Mean test AUC",
           title="(b) BIT-selected features")
    for axis in (ax, bx):
        axis.legend(frameon=False)
    save_figure(fig, output / "performance_comparison")


def sensitivity(base, y, pairs, train_rows, pool, output):
    records, selections, overlaps = [], [], []
    for size in GROUP_SIZES:
        ranks = {}
        for g in GROUPINGS:
            folder = output / "split_01" / "sensitivity" / f"G{size}_grouping{g}"
            results = screen(base, y, pairs, 1, size, g, pool, folder, train_rows)
            for method, (ids, info) in results.items():
                ranks[method, g] = ids
                records.append(info)
                selections.append([size, method, g, *ids, *([None] * (max(K_VALUES) - len(ids)))])
        for method in METHODS:
            for g, h in combinations(GROUPINGS, 2):
                for k in K_VALUES:
                    a, b = set(ranks[method, g][:k]), set(ranks[method, h][:k])
                    overlaps.append(dict(G=size, method=method, K=k, grouping_a=g, grouping_b=h,
                                         jaccard=len(a & b) / len(a | b) if a | b else np.nan))
    columns = ["G", "method", "grouping"] + [f"rank_{i}" for i in range(1, max(K_VALUES) + 1)]
    pd.DataFrame(selections, columns=columns).to_csv(output / "top140_ids.csv", index=False)
    data, stability = pd.DataFrame(records), pd.DataFrame(overlaps)
    data.to_csv(output / "sensitivity_results.csv", index=False)
    stability.to_csv(output / "grouping_stability.csv", index=False)
    summary = data.groupby(["G", "method"], as_index=False).agg(
        mean_screening_seconds=("screening_seconds", "mean"),
        mean_retained_features=("n_retained", "mean"), mean_retained_fraction=("retained_fraction", "mean"))
    scores = stability.groupby(["G", "method", "K"], as_index=False).agg(
        mean_jaccard=("jaccard", "mean"), min_jaccard=("jaccard", "min"), max_jaccard=("jaccard", "max"))
    summary.to_csv(output / "sensitivity_summary.csv", index=False)
    scores.to_csv(output / "grouping_stability_summary.csv", index=False)
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.7))
    for method in METHODS:
        rows = summary[summary.method == method]
        top = scores[(scores.method == method) & (scores.K == 140)]
        axes[0].plot(rows.G, rows.mean_screening_seconds, "o-", label=method)
        axes[1].plot(rows.G, rows.mean_retained_fraction, "o-")
        axes[2].plot(top.G, top.mean_jaccard, "o-")
    axes[0].legend(frameon=False)
    for ax, label in zip(axes, ["Screening time (s)", "Retained fraction", "Top-140 Jaccard"]):
        ax.set(xticks=GROUP_SIZES, xlabel="Group size G", ylabel=label)
    save_figure(fig, output / "sensitivity_analysis")


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, default=here / "features_preprocessed.csv")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--report", type=Path, help="Read a run folder, results CSV or ZIP without training.")
    parser.add_argument("--device", choices=["cuda", "cpu"], default="cuda")
    parser.add_argument("--threads", type=int, default=18)
    parser.add_argument("--neural-threads", type=int, default=4)
    parser.add_argument("--stage", choices=["all", "main", "sensitivity"], default="all")
    parser.add_argument("--splits", type=int, nargs="+", choices=SPLITS, default=list(SPLITS))
    args = parser.parse_args()
    output = args.output or here / datetime.now().strftime("bit_splitnn_final_%Y%m%d_%H%M%S_%f")
    if min(args.threads, args.neural_threads) < 1:
        parser.error("Use positive thread counts.")
    if output.exists() and any(output.iterdir()):
        parser.error("Choose an empty output folder.")
    if args.report is not None:
        results = existing_results(args.report)
        output.mkdir(parents=True, exist_ok=True)
        compare_splits(results, output)
        print(f"Summary folder: {output}")
        return
    if args.stage != "sensitivity" and args.device == "cuda" and not torch.cuda.is_available():
        parser.error("CUDA unavailable. Use --device cpu for CPU training.")
    output.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(args.neural_threads)
    torch.use_deterministic_algorithms(True)
    if args.device == "cuda":
        torch.set_float32_matmul_precision("high")
    stream = torch.cuda.Stream() if args.device == "cuda" and args.stage != "sensitivity" else None
    df, y = read_data(args.csv)
    print(f"Output: {output}\n80% train / 20% test   epochs={EPOCHS}   K={K_VALUES}", flush=True)

    main_splits = set(args.splits) if args.stage != "sensitivity" else set()
    extra = {1} if args.stage != "main" else set()
    models, screenings = [], []
    for split in sorted(main_splits | extra):
        train, test = split_rows(y, split)
        base, pairs, names = build_features(df.iloc[train])
        folder = output / f"split_{split:02d}"
        folder.mkdir()
        np.savez_compressed(folder / "row_indices.npz", train=train, test=test)
        features = [names[i] if j < 0 else f"{names[i]} * {names[j]}" for i, j in pairs]
        pd.DataFrame(dict(feature_id=np.arange(len(pairs)), feature=features)).to_csv(
            folder / "feature_catalog.csv", index=False, encoding="utf-8-sig")
        print(f"Split {split}  train={len(train)}  test={len(test)}  features={len(pairs)}", flush=True)

        if split in main_splits:
            with ThreadPoolExecutor(args.threads) as pool:
                screens = screen(base, y[train], pairs, split, GROUP_SIZE, 0, pool, folder / "screening", train)
            screenings.extend(info for _, info in screens.values())
            pd.DataFrame(screenings).to_csv(output / "screening_results.csv", index=False)
            test_base = np.column_stack((df.iloc[test][names].to_numpy(), np.ones(len(test))))
            for record in run_models(base, y[train], test_base, y[test], test, pairs, screens,
                                     split, args.device, stream, folder):
                models.append(record)
                pd.DataFrame(models).to_csv(output / "model_results.csv", index=False)
            compare_splits(pd.DataFrame(models), output)
            del test_base
        if split in extra:
            with ThreadPoolExecutor(args.threads) as pool:
                sensitivity(base, y[train], pairs, train, pool, output)
        del base

    if models:
        summarize_models(models, output)
    with ZipFile(output.parent / f"{output.name}_review.zip", "w", ZIP_DEFLATED) as archive:
        for path in output.rglob("*"):
            if path.is_file():
                archive.write(path, path.relative_to(output))
        archive.write(__file__, Path(__file__).name)
    print(f"Done. Results saved to {output}")


if __name__ == "__main__":
    main()
