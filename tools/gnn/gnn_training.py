"""Training, prediction, metrics, and the three evaluation schemes."""

import copy

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from gnn_data import fail
from gnn_model import ConfigurableGNN
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    f1_score,
    matthews_corrcoef,
    mean_absolute_error,
    mean_squared_error,
    precision_score,
    r2_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import KFold, StratifiedKFold, train_test_split
from torch_geometric.loader import DataLoader


def make_optimizer(model, params):
    kind = params["optimizer_type"]
    lr, weight_decay = float(params["learning_rate"]), float(params["weight_decay"])
    if kind == "Adam":
        return torch.optim.Adam(model.parameters(), lr=lr, weight_decay=weight_decay)
    if kind == "AdamW":
        return torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)
    if kind == "SGD":
        return torch.optim.SGD(
            model.parameters(),
            lr=lr,
            weight_decay=weight_decay,
            momentum=float(params.get("momentum", 0.0)),
        )
    if kind == "RMSprop":
        return torch.optim.RMSprop(model.parameters(), lr=lr, weight_decay=weight_decay)
    raise ValueError(f"unknown optimizer '{kind}'")


def class_weights(y_train, num_classes, weighting):
    """One loss weight per class, from the training labels. None = no weighting."""
    kind = weighting["class_weight"]
    if kind == "none":
        return None
    counts = torch.bincount(y_train, minlength=num_classes).float().clamp(min=1)
    if kind == "balanced":
        # Inverse frequency: n / (k * n_c), rare classes count for more.
        return len(y_train) / (num_classes * counts)
    # Effective number of samples (Cui et al. 2019): (1 - beta) / (1 - beta^n_c), summing to k.
    beta = float(weighting["beta"])
    weight = (1 - beta) / (1 - beta**counts)
    return weight * num_classes / weight.sum()


def balancing(task):
    """The class weighting method in words, and the focal loss gamma (0 = no focal loss)."""
    weighting = task["weighting"]
    method = {
        "none": "none",
        "balanced": "inverse frequency",
        "effective_number": f"effective number, beta={weighting.get('beta', 0):g}",
    }[weighting["class_weight"]]
    gamma = (
        float(task["focal"]["gamma"]) if task["focal"]["use_focal"] == "yes" else 0.0
    )
    return method, gamma


def focal(cell_loss, gamma):
    """Focal loss (Lin et al. 2017): (1 - p)^gamma * loss, p = probability of the true class
    (= exp(-loss)). The clamp keeps 0 ** gamma (gamma < 1) from giving an infinite gradient.
    """
    return (1 - torch.exp(-cell_loss)).clamp(min=1e-6) ** gamma * cell_loss


def multilabel_loss(model, graph, train_idx, task):
    """Binary cross-entropy for every (node, label) cell whose value is known; class weights and
    focal loss work per label, with the two classes no (0) and yes (1)."""
    y = graph["y"]  # [num_nodes, num_labels]: 1, 0 or NaN (unknown)
    known = ~torch.isnan(y)
    target = torch.nan_to_num(
        y
    )  # unknown cells get weight 0 below, so their value does not matter
    method, gamma = balancing(task)
    weights = [
        class_weights(y[train_idx, j][known[train_idx, j]].long(), 2, task["weighting"])
        for j in range(y.shape[1])
    ]
    weight = (
        torch.ones(y.shape[1], 2) if weights[0] is None else torch.stack(weights)
    )  # [num_labels, 2]
    model.class_weights = None if weights[0] is None else weight.tolist()
    shown = ", ".join(
        f"{name} no={no:.3g} yes={yes:.3g}"
        for name, (no, yes) in zip(graph["label_names"], weight.tolist())
    )
    print(
        f"label weights ({method}): {shown if weights[0] is not None else 'all equal'}"
        + (f"; focal loss, gamma={gamma:g}" if gamma else "")
    )

    def loss(out, idx):
        cell_loss = F.binary_cross_entropy_with_logits(
            out, target[idx], reduction="none"
        )
        if gamma:
            cell_loss = focal(cell_loss, gamma)
        cell_weight = (
            torch.where(target[idx] == 1, weight[:, 1], weight[:, 0]) * known[idx]
        )
        return (cell_weight * cell_loss).sum() / cell_weight.sum()

    return loss


def make_loss(model, graph, train_idx, task):
    """Returns loss(out, idx): the loss on the items (nodes or samples) in idx, where out holds
    the model outputs of exactly those items. Set up from the training items."""
    y = graph["y"]
    if graph["task"] == "multilabel":
        return multilabel_loss(model, graph, train_idx, task)
    if graph["task"] == "classification":
        weight = class_weights(
            y[train_idx], len(graph["class_names"]), task["weighting"]
        )
        method, gamma = balancing(task)
        model.class_weights = None if weight is None else weight.tolist()
        shown = ", ".join(
            f"{name}={w:.3g}"
            for name, w in zip(graph["class_names"], model.class_weights or [])
        )
        print(
            f"class weights ({method}): {shown or 'all equal'}"
            + (f"; focal loss, gamma={gamma:g}" if gamma else "")
        )

        def loss(out, idx):
            per_node = F.cross_entropy(out, y[idx], reduction="none")
            if gamma:
                per_node = focal(per_node, gamma)
            if weight is None:
                return per_node.mean()
            node_weight = weight[y[idx]]
            return (node_weight * per_node).sum() / node_weight.sum()

        return loss

    # Mean and spread of the training nodes only, so val/test values never leak in. The spread is
    # saved even when the target is not standardized: explanations divide by it (fidelity).
    spread = y[train_idx].std().item()
    model.target_std = (
        spread if spread > 0 else 1.0
    )  # one node or all equal: keep the scale
    if task["scale_target"]:
        model.target_shift = y[train_idx].mean().item()
        model.target_scale = model.target_std
    target = (
        y - model.target_shift
    ) / model.target_scale  # [num_nodes], NaN where unlabelled
    loss = {"mse": F.mse_loss, "mae": F.l1_loss, "huber": F.huber_loss}[task["loss"]]
    # The output activation works on the original scale, so compare on the standardized scale.
    return lambda out, idx: loss(
        (model.to_value(out) - model.target_shift) / model.target_scale, target[idx]
    )


def is_graph_level(graph):
    return graph.get("level") == "graph"


def items(graph):
    """What the labels belong to, for messages."""
    return "samples" if is_graph_level(graph) else "nodes"


def item(graph):
    return "sample" if is_graph_level(graph) else "node"


def raw_outputs(model, graph, idx):
    """Model outputs [len(idx), num_outputs] for the items in idx, in that order.
    Nodes: one pass over the whole graph. Samples: their graphs in batches."""
    if not is_graph_level(graph):
        return model(graph["x"], graph["edge_index"])[idx]
    loader = DataLoader([graph["data"][int(i)] for i in idx], batch_size=256)
    return torch.cat(
        [model(batch.x, batch.edge_index, batch.batch) for batch in loader]
    )


def train_epoch(model, graph, train_idx, loss_on, optimizer, batch_size):
    """One pass over the training items; returns the training loss.
    Nodes: one full-batch step. Samples: one step per mini-batch of sample graphs."""
    if not is_graph_level(graph):
        optimizer.zero_grad()
        output = model(graph["x"], graph["edge_index"])  # [num_nodes, num_outputs]
        loss = loss_on(
            output[train_idx], train_idx
        )  # only the training nodes enter the loss
        loss.backward()
        optimizer.step()
        return loss.item()
    train_graphs = [graph["data"][int(i)] for i in train_idx]
    # Only the dense head normalizes over samples rather than nodes.
    first_dense = model.num_hidden
    batch_norm = any(
        isinstance(norm, torch.nn.BatchNorm1d) for norm in model.norms[first_dense:]
    )
    loader = DataLoader(
        train_graphs,
        batch_size=batch_size,
        shuffle=True,
        drop_last=batch_norm and len(train_graphs) % batch_size == 1,
    )
    losses = []
    for batch in loader:
        optimizer.zero_grad()
        loss = loss_on(model(batch.x, batch.edge_index, batch.batch), batch.idx)
        loss.backward()
        optimizer.step()
        losses.append(loss.item())
    return float(np.mean(losses))


def train_once(graph, train_idx, val_idx, config, seed, tag):
    """Training on one split (full batch for nodes, mini-batches for samples). Returns the model
    at its best validation loss (or after the last epoch without validation items) and its history.
    """
    torch.manual_seed(seed)
    if is_graph_level(graph):
        if len(train_idx) < 2 and any(
            layer["normalization"] == "batch" for layer in config["dense_layers"]
        ):
            fail(
                "batch normalization in the dense head needs at least 2 training samples"
            )
        in_dim, num_nodes = graph["num_node_features"], graph["data"][0].num_nodes
    else:
        in_dim, num_nodes = graph["x"].shape[1], None
    model = ConfigurableGNN(
        in_dim,
        graph["num_outputs"],
        config["hidden_layers"],
        config["output_layer"],
        config["dense_layers"],
        config["task"].get("output_activation", "linear"),
        config.get("pooling"),
        num_nodes,
    )
    training = config["training"]
    optimizer = make_optimizer(model, training["optimizer"])
    loss_on = make_loss(model, graph, train_idx, config["task"])

    patience = int(training["patience"])
    history = []
    best_val = float("inf")
    best_state = None  # weights at the lowest validation loss so far
    since_best = 0  # epochs without improvement, for early stopping
    for epoch in range(1, int(training["epochs"]) + 1):
        model.train()
        train_loss = train_epoch(
            model, graph, train_idx, loss_on, optimizer, config.get("batch_size")
        )
        row = {"run": tag, "epoch": epoch, "train_loss": train_loss}

        if len(val_idx):
            model.eval()
            with torch.no_grad():
                val_loss = loss_on(raw_outputs(model, graph, val_idx), val_idx).item()
            row["val_loss"] = val_loss
            if val_loss < best_val:
                best_val = val_loss
                best_state = copy.deepcopy(model.state_dict())
                since_best = 0
            else:
                since_best += 1
        history.append(row)
        if patience and len(val_idx) and since_best >= patience:
            print(f"[{tag}] early stop at epoch {epoch} (best val_loss {best_val:.4f})")
            break

    if best_state is not None:
        model.load_state_dict(best_state)
    model.eval()
    return model, history


def predict(model, graph):
    """Class probabilities [num_items, num_classes], probability of every label
    [num_items, num_labels] (multi-label), or predicted values [num_items]."""
    with torch.no_grad():
        output = raw_outputs(model, graph, torch.arange(len(graph["y"])))
    if graph["task"] == "classification":
        return torch.softmax(output, dim=1).numpy()
    if graph["task"] == "multilabel":
        return torch.sigmoid(output).numpy()
    return model.to_value(output).numpy()


def multilabel_metrics(y_true, probability, graph):
    """Scores on the known (node, label) cells. A label's own scores are NaN when it has only
    yeses or only noes here; the means over labels skip those."""
    known = ~np.isnan(y_true)  # [n, num_labels]
    truth = y_true == 1
    predicted = probability >= graph["threshold"]
    names = graph["label_names"]
    scores = {"auprc": [], "roc_auc": [], "f1": []}  # one value per label
    for j in range(len(names)):
        t, p, prob = (
            truth[known[:, j], j],
            predicted[known[:, j], j],
            probability[known[:, j], j],
        )
        both = 0 < t.sum() < len(t)
        scores["auprc"].append(average_precision_score(t, prob) if both else np.nan)
        scores["roc_auc"].append(roc_auc_score(t, prob) if both else np.nan)
        scores["f1"].append(f1_score(t, p, zero_division=0) if both else np.nan)
    metrics = {
        "num_nodes": len(y_true),
        "label_accuracy": (predicted == truth)[known].mean(),
        "micro_f1": f1_score(truth[known], predicted[known], zero_division=0),
        "macro_f1": pd.Series(scores["f1"]).mean(),  # pandas skips NaN
        "macro_auprc": pd.Series(scores["auprc"]).mean(),
        "macro_roc_auc": pd.Series(scores["roc_auc"]).mean(),
    }
    for j, name in enumerate(names):
        for score, values in scores.items():
            metrics[f"{score}_{name}"] = values[j]
    return metrics


def compute_metrics(y_true, predicted, graph):
    """Classification: overall scores plus one-vs-rest AUPRC and ROC AUC for every class.
    Multi-label: scores over all known cells, and per label.
    Regression: error sizes and how well predictions follow the true values."""
    if graph["task"] == "multilabel":
        return multilabel_metrics(y_true, predicted, graph)
    if graph["task"] == "regression":
        several = len(y_true) > 1
        return {
            f"num_{items(graph)}": len(y_true),
            "rmse": mean_squared_error(y_true, predicted) ** 0.5,
            "mae": mean_absolute_error(y_true, predicted),
            "r2": r2_score(y_true, predicted) if several else np.nan,
            "pearson_r": np.corrcoef(y_true, predicted)[0, 1] if several else np.nan,
            # Spearman: the same on ranks, so it only asks whether the order is right.
            "spearman_r": (
                pd.Series(y_true).corr(pd.Series(predicted), method="spearman")
                if several
                else np.nan
            ),
        }
    class_names = graph["class_names"]
    predicted_class = predicted.argmax(axis=1)
    classes = range(len(class_names))
    metrics = {
        f"num_{items(graph)}": len(y_true),
        "accuracy": accuracy_score(y_true, predicted_class),
        "balanced_accuracy": balanced_accuracy_score(y_true, predicted_class),
        "macro_f1": f1_score(y_true, predicted_class, average="macro", labels=classes),
        "macro_precision": precision_score(
            y_true, predicted_class, average="macro", labels=classes, zero_division=0
        ),
        "macro_recall": recall_score(
            y_true, predicted_class, average="macro", labels=classes, zero_division=0
        ),
        # Matthews correlation: -1 to 1, 0 = no better than chance, robust to class imbalance.
        "mcc": matthews_corrcoef(y_true, predicted_class),
    }
    for i, name in enumerate(class_names):
        is_class = (y_true == i).astype(int)
        both_present = 0 < is_class.sum() < len(is_class)
        metrics[f"auprc_{name}"] = (
            average_precision_score(is_class, predicted[:, i])
            if both_present
            else np.nan
        )
        metrics[f"roc_auc_{name}"] = (
            roc_auc_score(is_class, predicted[:, i]) if both_present else np.nan
        )
    return metrics


# ---------------------------------------------------------------- evaluation schemes


def holdout_indices(labelled, y, size, method, seed, what="nodes"):
    """Split `labelled` item indices into (rest, held out)."""
    if size <= 0:
        return labelled, np.array([], dtype=int)
    stratify = y[labelled] if method == "stratified" else None
    try:
        return train_test_split(
            labelled,
            test_size=size,
            random_state=seed,
            shuffle=method != "none",
            stratify=stratify,
        )
    except ValueError as error:  # e.g. a class too small to appear on both sides
        fail(f"cannot split {len(labelled)} labelled {what} with size {size}: {error}")


def evaluate_split(graph, parts, config, seed):
    """Train on parts["train"] (early stopping on parts["val"]) and score every non-empty part."""
    if len(parts["train"]) == 0:
        fail(f"no labelled {items(graph)} ended up in the training set")
    y = graph["y"].numpy()
    model, history = train_once(
        graph,
        torch.tensor(parts["train"]),
        torch.tensor(parts["val"]),
        config,
        seed,
        "holdout",
    )
    predicted = predict(model, graph)
    metrics = {
        name: compute_metrics(y[idx], predicted[idx], graph)
        for name, idx in parts.items()
        if len(idx)
    }
    assignment = np.full(len(y), "unlabelled", dtype=object)
    for name, idx in parts.items():
        assignment[idx] = name
    # The plot shows the test nodes if there are any, otherwise the validation or training nodes.
    shown = next(name for name in ("test", "val", "train") if len(parts[name]))
    return (
        model,
        history,
        pd.DataFrame(metrics),
        predicted,
        assignment,
        (shown, parts[shown]),
    )


def run_holdout(graph, scheme, config, seed):
    """Train / validation / test holdout, sizes given as fractions of the labelled nodes."""
    y = graph["y"].numpy()
    labelled = np.where(graph["labelled"])[0]
    method, test_size, val_size = (
        scheme["method"],
        float(scheme["test_size"]),
        float(scheme["val_size"]),
    )
    if test_size + val_size >= 1:
        fail("test size + validation size must be below 1")
    if method == "stratified":
        counts = np.bincount(y[labelled])
        if counts.min() < 2:
            rare = graph["class_names"][counts.argmin()]
            fail(
                f"class '{rare}' has only {counts.min()} labelled {item(graph)}; a stratified split needs at "
                f"least 2 per class. Choose 'Shuffle split' or label more {items(graph)} of that class."
            )
    rest, test_idx = holdout_indices(labelled, y, test_size, method, seed, items(graph))
    # val_size is a fraction of all labelled nodes, so rescale it to the remainder.
    train_idx, val_idx = holdout_indices(
        rest, y, val_size / (1 - test_size), method, seed, items(graph)
    )
    return evaluate_split(
        graph, {"train": train_idx, "val": val_idx, "test": test_idx}, config, seed
    )


def run_predefined(graph, split, config, seed):
    """Split given by a column of the node table (train / val / test)."""
    unknown = set(split) - {"train", "val", "test", ""}
    if unknown:
        fail(
            f"split column has unknown value '{min(unknown)}' (use train, val, test or leave empty)"
        )
    parts = {
        name: np.where((split == name) & graph["labelled"])[0]
        for name in ("train", "val", "test")
    }
    return evaluate_split(graph, parts, config, seed)


def run_cross_validation(graph, scheme, config, seed):
    """K-fold cross-validation over the labelled nodes. Inside every fold a part of the
    training nodes is held out for validation (early stopping / best epoch).
    Afterwards one final model is trained on all labelled nodes the same way."""
    y = graph["y"].numpy()
    labelled = np.where(graph["labelled"])[0]
    n_splits, shuffle = int(scheme["n_splits"]), bool(scheme["shuffle"])
    val_size, method = float(scheme["val_size"]), scheme["splitter"]
    random_state = seed if shuffle else None
    if n_splits > len(labelled):
        fail(
            f"{n_splits} folds need at least {n_splits} labelled {items(graph)}, there are {len(labelled)}"
        )
    if method == "StratifiedKFold":
        smallest = np.bincount(y[labelled]).min()
        if n_splits > smallest:
            fail(
                f"StratifiedKFold with {n_splits} folds needs at least {n_splits} {items(graph)} in every "
                f"class, but the smallest class has {smallest}. Use fewer folds."
            )
        splitter = StratifiedKFold(n_splits, shuffle=shuffle, random_state=random_state)
        inner_method = (
            "stratified"  # how the validation nodes are split off inside each fold
        )
    else:
        splitter = KFold(n_splits, shuffle=shuffle, random_state=random_state)
        inner_method = "simple"

    # Every labelled node is predicted by the fold model that never saw it.
    shape = len(y) if graph["task"] == "regression" else (len(y), graph["num_outputs"])
    out_of_fold = np.zeros(shape)
    fold_of = np.full(len(y), "unlabelled", dtype=object)
    metrics = {}
    history = []
    for k, (rest_pos, test_pos) in enumerate(
        splitter.split(labelled, y[labelled]), start=1
    ):
        rest, test_idx = labelled[rest_pos], labelled[test_pos]
        train_idx, val_idx = holdout_indices(
            rest, y, val_size, inner_method, seed, items(graph)
        )
        model, fold_history = train_once(
            graph,
            torch.tensor(train_idx),
            torch.tensor(val_idx),
            config,
            seed,
            f"fold_{k}",
        )
        history += fold_history
        predicted = predict(model, graph)
        out_of_fold[test_idx] = predicted[test_idx]
        fold_of[test_idx] = f"fold_{k}"
        metrics[f"fold_{k}"] = compute_metrics(y[test_idx], predicted[test_idx], graph)

    table = pd.DataFrame(metrics)
    table["mean"] = table.mean(axis=1)
    table["std"] = table.drop(columns="mean").std(axis=1)

    train_idx, val_idx = holdout_indices(
        labelled, y, val_size, inner_method, seed, items(graph)
    )
    final, final_history = train_once(
        graph, torch.tensor(train_idx), torch.tensor(val_idx), config, seed, "final"
    )
    history += final_history
    # Unlabelled nodes have no out-of-fold prediction: they get the final model's.
    unlabelled = ~graph["labelled"]
    out_of_fold[unlabelled] = predict(final, graph)[unlabelled]
    return final, history, table, out_of_fold, fold_of, ("out-of-fold", labelled)


def run_scheme(graph, scheme, split, config, seed):
    """Runs the evaluation scheme chosen on the form. Returns
    (model, history, metrics table, predictions, split of every node, (plot title, plotted nodes)).
    """
    if scheme["selected_scheme"] == "holdout":
        return run_holdout(graph, scheme, config, seed)
    if scheme["selected_scheme"] == "cross_validation":
        return run_cross_validation(graph, scheme, config, seed)
    return run_predefined(graph, split, config, seed)
