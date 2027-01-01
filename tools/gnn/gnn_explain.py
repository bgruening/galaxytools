"""Explain individual predictions or rank features across a dataset using a saved Galaxy model."""

import argparse
import json
import math
import os
import time

import pandas as pd
import torch
from gnn_data import add_data_arguments, fail, load_data
from gnn_figures import draw_figures, safe_name
from gnn_model import graph_layer_count, load_model
from torch_geometric.explain import CaptumExplainer, Explainer, GNNExplainer
from torch_geometric.explain.metric import fidelity

MAX_ITEMS = 20  # chosen items per run
TOP_SHARE = 0.1  # fidelity: the important part is the top 10% of the scored edges and (node, feature) pairs

METHOD_NAMES = {
    "gnnexplainer": "GNNExplainer",
    "integrated_gradients": "Integrated Gradients",
    "saliency": "Saliency",
}

# The task select of the form, in words, for messages.
TASK_NAMES = {
    "classification": "node classification",
    "regression": "node regression",
    "multilabel": "node multi-label classification",
    "graph_classification": "graph classification (shared graph)",
    "graph_regression": "graph regression (shared graph)",
    "own_graph_classification": "graph classification (one graph per sample)",
    "own_graph_regression": "graph regression (one graph per sample)",
}

# Keys of the model file that the first model files did not have yet: label_names and
# threshold came with version 0.6.0, graph_input with 0.7.0.
NEWER_KEYS = ["level", "pooling", "node_ids", "label_names", "threshold", "graph_input"]

# How PyG's explainer should read the output of ExplainedOutput, per task.
MODES = {
    "classification": "multiclass_classification",
    "multilabel": "binary_classification",
    "regression": "regression",
}


def model_task_type(architecture):
    """The form's task_type value the model was trained with."""
    if architecture["level"] == "node":
        return architecture["task"]
    prefix = "own_graph_" if architecture["graph_input"] == "own" else "graph_"
    return prefix + architecture["task"]


def check_model_file(architecture):
    """Stop with a readable message, not a KeyError, for model files of older training tools."""
    missing = [key for key in NEWER_KEYS if key not in architecture]
    if missing:
        version = architecture.get("tool_version")
        written_by = (
            f"version {version} of the training tool"
            if version
            else "an older training tool"
        )
        fail(
            f"this model file was written by {written_by} and lacks {', '.join(missing)}; "
            "train the model again with version 0.7.0 or newer"
        )


def check_task(architecture, task_type):
    trained_for = model_task_type(architecture)
    if task_type != trained_for:
        fail(
            f"the model was trained for {TASK_NAMES[trained_for]}, not {TASK_NAMES[task_type]}"
        )


def check_matches(architecture, task_type, items):
    """Stop when the data do not fit the model: another task, other features or other nodes."""
    check_task(architecture, task_type)
    if list(items["feature_names"]) != list(architecture["feature_names"]):
        fail(
            f"the data have the features {', '.join(items['feature_names'])}, but the model was trained "
            f"on {', '.join(architecture['feature_names'])}"
        )
    if (
        architecture["graph_input"] == "shared"
        and items["node_ids"] != architecture["node_ids"]
    ):
        fail(
            f"the graph has other nodes than the one the model was trained on ({len(items['node_ids'])} "
            f"nodes kept here, {len(architecture['node_ids'])} in the model); the same node ids are needed"
        )


def parse_ids(text, known, what):
    """Comma separated ids -> list of ids, each once. what: node, sample or graph, for messages."""
    ids = list(dict.fromkeys(i.strip() for i in text.split(",") if i.strip()))
    known = set(known)
    for i in ids:
        if i not in known:
            fail(f"{what} '{i}' is not in the data")
    if "overall" in ids:
        fail(
            "the ID 'overall' is reserved for dataset results. Rename it in the input tables."
        )
    if len({safe_name(i) for i in ids}) != len(ids):
        fail("two IDs produce the same figure filename. Explain them in separate runs.")
    if len(ids) > MAX_ITEMS:
        fail(f"at most {MAX_ITEMS} {what}s can be explained at once")
    return ids


class ExplainedOutput(torch.nn.Module):
    """The model output the explanation is about: the raw class scores (classification), the
    chosen label's probability (multi-label), or the value on its real scale (regression).
    """

    def __init__(self, model, task, label=None, threshold=0.5, target_std=1.0):
        super().__init__()
        self.model = model
        self.task = task
        self.label = label  # multi-label: the column of the chosen label
        self.threshold = threshold  # multi-label: the model's yes/no threshold
        self.target_std = (
            target_std  # regression: the spread of the training targets, for fidelity
        )
        # A new module starts in training mode, and PyG's explainer puts the model back into the
        # mode it found after each explanation. In training mode dropout would be on and batch
        # normalization would use the statistics of the batch, so every prediction would change.
        self.eval()

    def forward(self, x, edge_index, batch=None):
        output = self.model(x, edge_index, batch)
        if self.task == "multilabel":
            # A probability, not the raw output: the gradient methods only take probabilities
            # for a yes/no output. PyG says yes above 0.5; shifting by logit(threshold) moves
            # that cut to the model's own threshold, so the explanation is about the model's answer.
            shift = math.log(self.threshold / (1 - self.threshold))
            return torch.sigmoid(output[:, [self.label]] - shift)  # [N, 1]
        if self.task == "regression":
            return self.model.to_value(output).unsqueeze(1)  # [N, 1]
        return output


def make_explainer(wrapped, method, architecture, epochs, lr):
    """PyG's explainer for this model and method. Node masks score every (node, feature) pair;
    edge masks every edge, unless the model never uses the edges."""
    if method == "gnnexplainer":
        algorithm = GNNExplainer(epochs=epochs, lr=lr)
    elif method == "integrated_gradients":
        algorithm = CaptumExplainer("IntegratedGradients")
    else:
        algorithm = CaptumExplainer("Saliency")
    task = architecture["task"]
    explainer = Explainer(
        wrapped,
        algorithm,
        explanation_type="model",  # explain the model's own prediction, not the true label
        node_mask_type="attributes",
        edge_mask_type="object" if graph_layer_count(architecture) else None,
        model_config={
            "mode": MODES[task],
            "task_level": architecture["level"],
            "return_type": "probs" if task == "multilabel" else "raw",
        },
    )
    # GNNExplainer starts from random masks. Each explanation starts again from the training
    # seed (explain_item), so an item gets the same result alone or with others, and a re-run too.
    explainer.seed = int(architecture["training"]["seed"])
    return explainer


def explain_item(explainer, graph, k):
    """Explain node k (node tasks, on the whole graph) or sample k (graph tasks, on its own graph)."""
    torch.manual_seed(explainer.seed)  # see make_explainer
    if graph.get("level") == "graph":
        data = graph["data"][k]
        batch = torch.zeros(
            data.num_nodes, dtype=torch.long
        )  # all nodes belong to one sample
        return explainer(data.x, data.edge_index, batch=batch)
    return explainer(graph["x"], graph["edge_index"], index=k)


def explain_all_nodes(explainer, graph):
    """Node tasks: one explanation of the predictions of all nodes together."""
    torch.manual_seed(explainer.seed)  # see make_explainer
    return explainer(
        graph["x"], graph["edge_index"], index=torch.arange(graph["x"].shape[0])
    )


def by_size(rows):
    """Largest score first, whatever its sign."""
    return sorted(rows, key=lambda row: -abs(row[-1]))


def score_rows(explanation, item, edge_index, node_ids, feature_names, undirected):
    """One explanation -> rows for the edge, node and feature tables, each sorted by size.
    A node's score is the sum over its features, a feature's score the sum over the nodes;
    both keep the sign. Omit zero scores for nodes and edges."""
    node_mask = explanation.node_mask.detach()  # [num_nodes, num_features]
    # On a large network a node reaches only a small part of it: pick the scored nodes and
    # edges with tensor operations first, so the Python loops below only see those.
    node_scores = node_mask.sum(dim=1)
    scored_nodes = node_scores.nonzero().flatten().tolist()
    nodes = [(item, node_ids[i], float(node_scores[i])) for i in scored_nodes]
    features = [
        (item, name, float(s)) for name, s in zip(feature_names, node_mask.sum(dim=0))
    ]
    edges = []
    edge_mask = explanation.get("edge_mask")
    if edge_mask is not None:
        edge_mask = edge_mask.detach()
        scored_edges = edge_mask.nonzero().flatten()
        score_of = {}
        for (source, target), score in zip(
            edge_index[:, scored_edges].t().tolist(), edge_mask[scored_edges].tolist()
        ):
            # An undirected graph holds every edge in both directions: one row per pair,
            # with the score of larger size.
            pair = (
                (min(source, target), max(source, target))
                if undirected
                else (source, target)
            )
            if abs(score) > abs(score_of.get(pair, 0.0)):
                score_of[pair] = score
        edges = [(item, node_ids[a], node_ids[b], s) for (a, b), s in score_of.items()]
    return by_size(edges), by_size(nodes), by_size(features)


def add_sizes(total, rows):
    """Add the sizes of the scores of one item's rows to the running totals of one table (a dict
    per edge, node or feature), so that positive and negative scores do not cancel out. Only the
    totals are kept, not the rows of every item: on a large network those would not fit in memory.
    """
    for row in rows:
        key = row[
            1:-1
        ]  # what the row is about: (source, target), (node,) or (feature,)
        total[key] = total.get(key, 0.0) + abs(row[-1])


def overall_rows(total):
    """Running totals of one table -> its rows for item 'overall', sorted by size."""
    return by_size([("overall", *key, score) for key, score in total.items()])


def duration(seconds):
    """Seconds -> '2 h 5 min', '12 min' or '40 s', for the progress lines."""
    minutes = round(seconds / 60)
    if minutes >= 60:
        return f"{minutes // 60} h {minutes % 60} min"
    if minutes >= 1:
        return f"{minutes} min"
    return f"{seconds:.0f} s"


def node_ids_of(graph, items, k):
    """The node ids of the graph that item k is explained on."""
    if graph.get("graph_input") == "own":
        return items["graph_node_ids"][k]
    return items.get("node_ids") or items["ids"]  # a shared graph, or the node table


def item_rows(explainer, graph, items, k, undirected):
    """Explain node or sample k -> its rows of the three tables, and the explanation itself."""
    explanation = explain_item(explainer, graph, k)
    rows = score_rows(
        explanation,
        items["ids"][k],
        explanation.edge_index,
        node_ids_of(graph, items, k),
        items["feature_names"],
        undirected,
    )
    return rows, explanation


def explain_chosen(explainer, graph, items, ids, undirected):
    """Chosen nodes or samples -> rows of the three tables, item by item, and a list of
    (k, explanation) for the summary."""
    tables = ([], [], [])
    explained = []
    for item in ids:
        k = items["ids"].index(item)
        rows, explanation = item_rows(explainer, graph, items, k, undirected)
        for table, new in zip(tables, rows):
            table.extend(new)
        explained.append((k, explanation))
        print(f"explained {item}")
    return tables, explained


def explain_one_by_one(explainer, graph, items, undirected):
    """Every node or sample explained on its own, its sizes of scores added to running totals
    (add_sizes). Also returns the mean fidelity over the items."""
    totals = ({}, {}, {})  # edges, nodes, features
    fidelities = []
    num_items = len(items["ids"])
    what = "samples" if graph.get("level") == "graph" else "nodes"
    start = time.time()
    for k in range(num_items):
        rows, explanation = item_rows(explainer, graph, items, k, undirected)
        for total, new in zip(totals, rows):
            add_sizes(total, new)
        fidelities.append(fidelity_of(explainer, explanation))
        done = k + 1
        if done == num_items:
            print(
                f"explained {done} of {num_items} {what} in {duration(time.time() - start)}"
            )
        elif done % 10 == 0:
            # On a large network this can take hours: say how long it will still take.
            each = (time.time() - start) / done
            print(
                f"explained {done} of {num_items} {what}, {each:.3g} s each, "
                f"about {duration(each * (num_items - done))} left"
            )
    mean_fidelity = tuple(torch.tensor(fidelities).mean(dim=0).tolist())
    return tuple(overall_rows(total) for total in totals), mean_fidelity


def explain_overall(explainer, method, graph, items, undirected):
    """Rows of the three tables for item 'overall', and their (fidelity+, fidelity-): of the
    one joint explanation, or the mean over the items when they are explained one by one.
    """
    if graph.get("level") != "graph" and method == "gnnexplainer":
        # GNNExplainer scores are never negative, so one explanation of all nodes together
        # cancels nothing (and one run per node would take far too long). The gradient methods
        # would add the signed scores of all nodes, so they go one node at a time instead.
        joint = explain_all_nodes(explainer, graph)
        print("explained all nodes together")
        return score_rows(
            joint,
            "overall",
            graph["edge_index"],
            items["ids"],
            items["feature_names"],
            undirected,
        ), fidelity_of(explainer, joint)
    (edges, nodes, features), mean_fidelity = explain_one_by_one(
        explainer, graph, items, undirected
    )
    if graph.get("graph_input") == "own":
        # With one graph per sample the nodes and edges differ from graph to graph: features only.
        return ([], [], features), mean_fidelity
    return (edges, nodes, features), mean_fidelity


# ---------------------------------------------------------------- fidelity and summary


def top_share(mask, share=TOP_SHARE):
    """Keep the largest absolute scores among nonzero entries, including ties."""
    if mask is None:
        return None
    size = mask.detach().abs()
    scored = int((size > 0).sum())
    if scored == 0:
        return torch.zeros_like(size)
    count = math.ceil(share * scored)
    cut = size.flatten().topk(count).values[-1]  # above 0, since count <= scored
    return (size >= cut).float()


def fidelity_pair(explainer, explanation, task, target_std):
    """(fidelity+, fidelity-) of an explanation, with its top 10% as the important part.
    fidelity+: change of the prediction when that part is removed (high is good);
    fidelity-: change when only that part is kept (near 0 is good)."""
    hard = explanation.clone()  # the explanation itself keeps its scores
    hard.node_mask = top_share(explanation.node_mask)
    if explanation.get("edge_mask") is not None:
        hard.edge_mask = top_share(explanation.edge_mask)
    if task == "regression":
        return regression_fidelity(explainer, hard, target_std)
    return fidelity(explainer, hard)  # the share of predictions that change


def regression_fidelity(explainer, hard, target_std):
    """PyG's fidelity refuses regression: the same two numbers as the mean change of the
    predicted value, divided by the target's standard deviation in the training data."""
    kwargs = {key: hard[key] for key in hard._model_args}
    node_mask, edge_mask = hard.node_mask, hard.get("edge_mask")
    value = explainer.get_prediction(hard.x, hard.edge_index, **kwargs)
    kept = explainer.get_masked_prediction(
        hard.x, hard.edge_index, node_mask, edge_mask, **kwargs
    )
    removed = explainer.get_masked_prediction(
        hard.x,
        hard.edge_index,
        1 - node_mask,
        None if edge_mask is None else 1 - edge_mask,
        **kwargs,
    )
    index = hard.get("index")
    if index is not None:  # node tasks: only the explained nodes count
        value, kept, removed = value[index], kept[index], removed[index]
    fid_plus = float((removed - value).abs().mean()) / target_std
    fid_minus = float((kept - value).abs().mean()) / target_std
    return fid_plus, fid_minus


def fidelity_of(explainer, explanation):
    """fidelity_pair with the task and the target's standard deviation of the explained model."""
    wrapped = explainer.model  # the ExplainedOutput
    return fidelity_pair(explainer, explanation, wrapped.task, wrapped.target_std)


def predicted(explainer, explanation, class_names):
    """The model's prediction for the explained item, as text: the class, the chosen label's
    probability (multi-label) or the value (regression)."""
    wrapped = explainer.model
    index = explanation.get("index")
    row = (
        int(index[0]) if index is not None else 0
    )  # node tasks: the node; graph tasks: one sample
    if wrapped.task == "classification":
        return class_names[int(explanation.prediction[row].argmax())]
    if wrapped.task == "multilabel":
        # The explained output is shifted by the threshold (ExplainedOutput); the summary gives
        # the model's own probability, so run the model itself.
        with torch.no_grad():
            raw = wrapped.model(
                explanation.x, explanation.edge_index, explanation.get("batch")
            )
        return f"{float(torch.sigmoid(raw[row, wrapped.label])):.4g}"
    return f"{float(explanation.prediction[row, 0]):.4g}"


def true_label(graph, items, k, label):
    """The true label of item k, empty if not known. Multi-label: 1 or 0 for the chosen label."""
    if label is None:
        return items["labels"][k]
    if label not in graph["label_names"]:
        return ""  # the data do not have this label
    value = float(graph["y"][k, graph["label_names"].index(label)])
    return "" if math.isnan(value) else int(value)


def summary_rows(explainer, graph, items, explained, method, class_names, label):
    """One summary row per explained item: id, true label, prediction, method, fidelity+ and -."""
    rows = []
    for k, explanation in explained:
        item = items["ids"][k]
        prediction = predicted(explainer, explanation, class_names)
        fid_plus, fid_minus = fidelity_of(explainer, explanation)
        print(
            f"{item}: predicted {prediction}, fidelity+ {fid_plus:.3f}, fidelity- {fid_minus:.3f}"
        )
        rows.append(
            (
                item,
                true_label(graph, items, k, label),
                prediction,
                METHOD_NAMES[method],
                fid_plus,
                fid_minus,
            )
        )
    return rows


def warn_about_model(architecture):
    """Say where the explanation cannot see part of the model."""
    layers = architecture["hidden_layers"] + [architecture["output_layer"]]
    if any(spec["layer_type"] == "GPSConv" for spec in layers):
        print(
            "WARNING: GPSConv attention looks at all nodes of a graph, not along the edges, "
            "so the edge scores cover only its GIN part"
        )
    if graph_layer_count(architecture) == 0:
        print(
            "WARNING: the model has no graph layers (no layer looks along the edges): the edge table stays empty"
        )


def label_column(architecture, label):
    """Multi-label: the output column of the label to explain. Also checks the model's threshold,
    which the explanation uses to tell yes from no."""
    threshold = architecture["threshold"]
    if not 0 < threshold < 1:
        fail(
            f"the model's threshold is {threshold:g}; explanations need a threshold between 0 and 1"
        )
    names = architecture["label_names"]
    if not label:
        fail(f"choose the label to explain, one of: {', '.join(names)}")
    if label not in names:
        fail(f"label '{label}' is not one of the model's labels: {', '.join(names)}")
    return names.index(label)


def whole_graphs(graph, items, ids):
    """One graph per sample: {item: (node ids, edge pairs by node id)} of each chosen graph, so
    that its figure shows the whole molecule. Node tasks and the shared graph: none, their whole
    graph can be huge."""
    if graph.get("graph_input") != "own":
        return {}
    whole = {}
    for item in ids:
        k = items["ids"].index(item)
        node_ids = items["graph_node_ids"][k]
        pairs = graph["data"][k].edge_index.t().tolist()
        whole[item] = (node_ids, [(node_ids[a], node_ids[b]) for a, b in pairs])
    return whole


def write_table(path, rows, columns):
    pd.DataFrame(rows, columns=columns).to_csv(
        path, sep="\t", index=False, float_format="%.4g"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--inputs", required=True, help="JSON file with the task and the data columns"
    )
    add_data_arguments(parser)
    parser.add_argument("--weights", required=True, help="model weights, safetensors")
    parser.add_argument(
        "--architecture", required=True, help="model architecture, JSON"
    )
    parser.add_argument(
        "--explain", choices=["chosen", "overall", "both"], default="chosen"
    )
    parser.add_argument(
        "--ids",
        default="",
        help="chosen node, sample or graph ids, separated by commas",
    )
    parser.add_argument("--label", help="multi-label: the label to explain")
    parser.add_argument(
        "--method",
        choices=["gnnexplainer", "integrated_gradients", "saliency"],
        default="gnnexplainer",
    )
    parser.add_argument("--epochs", type=int, default=200, help="GNNExplainer epochs")
    parser.add_argument(
        "--lr", type=float, default=0.01, help="GNNExplainer learning rate"
    )
    parser.add_argument("--out-edges", required=True)
    parser.add_argument("--out-nodes", required=True)
    parser.add_argument("--out-features", required=True)
    parser.add_argument("--out-summary", required=True)
    parser.add_argument(
        "--top-n", type=int, default=15, help="edges and features shown in the figures"
    )
    parser.add_argument(
        "--figures-dir", required=True, help="folder for the figures (PNG)"
    )
    args = parser.parse_args()

    with open(args.inputs) as f:
        form = json.load(f)
    with open(args.architecture) as f:
        architecture = json.load(f)
    check_model_file(architecture)
    task_type = form["task"]["task_type"]
    check_task(architecture, task_type)

    # The data are prepared as for training: the model's own data preparation and scaling.
    params = {
        "task": dict(form["task"], threshold=architecture["threshold"]),
        "data_prep": architecture["data_prep"],
    }
    graph, items = load_data(params, args, architecture["scaling"])
    check_matches(architecture, task_type, items)
    what = {"node": "node", "graph": "sample", "own_graph": "graph"}[args.level]
    ids = []
    if args.explain != "overall":
        ids = parse_ids(args.ids or form["explain"]["ids"], items["ids"], what)
        if not ids:
            fail(f"give the {what} ids to explain, separated by commas")

    label_name = None
    label_index = None
    if architecture["task"] == "multilabel":
        label_name = args.label or form["task"].get("label_to_explain")
        label_index = label_column(architecture, label_name)
    try:
        model = load_model(architecture, args.weights)
    except ValueError as error:
        fail(str(error))
    warn_about_model(architecture)
    # Model files from before target_std was saved: the scale the target was trained with
    # (the standard deviation if the target was standardized, otherwise 1).
    target_std = architecture.get("target_std") or architecture["target_scale"]
    wrapped = ExplainedOutput(
        model, architecture["task"], label_index, architecture["threshold"], target_std
    )
    explainer = make_explainer(wrapped, args.method, architecture, args.epochs, args.lr)
    print(f"method: {args.method}")

    undirected = bool(architecture["data_prep"].get("undirected"))
    (edges, nodes, features), explained = explain_chosen(
        explainer, graph, items, ids, undirected
    )
    summary = summary_rows(
        explainer,
        graph,
        items,
        explained,
        args.method,
        architecture["class_names"],
        label_name,
    )
    if args.explain != "chosen":
        overall, (fid_plus, fid_minus) = explain_overall(
            explainer, args.method, graph, items, undirected
        )
        for table, new in zip((edges, nodes, features), overall):
            table.extend(new)
        print(f"overall: fidelity+ {fid_plus:.3f}, fidelity- {fid_minus:.3f}")
        summary.append(
            ("overall", "", "", METHOD_NAMES[args.method], fid_plus, fid_minus)
        )

    write_table(args.out_edges, edges, ["item", "source", "target", "score"])
    write_table(args.out_nodes, nodes, ["item", "node", "score"])
    write_table(args.out_features, features, ["item", "feature", "score"])
    write_table(
        args.out_summary,
        summary,
        [
            "item",
            "true_label",
            "predicted",
            "method",
            "fidelity_plus",
            "fidelity_minus",
        ],
    )
    # Galaxy collects the figures from this folder, so it must exist even when it stays empty.
    os.makedirs(args.figures_dir, exist_ok=True)
    draw_figures(
        args.figures_dir,
        (edges, nodes, features),
        summary,
        architecture,
        args.method,
        label_name,
        args.top_n,
        whole_graphs(graph, items, ids),
    )


if __name__ == "__main__":
    main()
