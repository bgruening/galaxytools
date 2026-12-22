"""Train and evaluate a node or graph model from the Galaxy form and input tables."""

import argparse
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from gnn_data import (
    add_data_arguments,
    fail,
    galaxy_columns,
    load_data,
    node_value_orientations,
)
from gnn_model import flatten_layer
from gnn_training import run_scheme
from safetensors.torch import save_file
from sklearn.metrics import average_precision_score, precision_recall_curve

plt.switch_backend("Agg")


def pr_curve(truth, scores, name):
    """One precision-recall curve, if both classes are present."""
    if 0 < truth.sum() < len(truth):
        precision, recall, _ = precision_recall_curve(truth, scores)
        plt.plot(
            recall,
            precision,
            label=f"{name} (AUPRC {average_precision_score(truth, scores):.2f})",
        )


def save_plot(path, y, predicted, graph, title_part, idx):
    """Classification: one precision-recall curve per class; multi-label: one per label, on its
    known values. Regression: predicted vs true values."""
    items = "samples" if graph.get("level") == "graph" else "nodes"
    plt.figure(figsize=(6, 5))
    if graph["task"] == "classification":
        for i, name in enumerate(graph["class_names"]):
            pr_curve((y[idx] == i).astype(int), predicted[idx, i], name)
        plt.xlabel("Recall")
        plt.ylabel("Precision")
        plt.title(f"Precision-recall, {title_part} {items}")
    elif graph["task"] == "multilabel":
        for j, name in enumerate(graph["label_names"]):
            known = ~np.isnan(y[idx, j])
            pr_curve(y[idx, j][known].astype(int), predicted[idx, j][known], name)
        plt.xlabel("Recall")
        plt.ylabel("Precision")
        plt.title(f"Precision-recall per label, {title_part} {items}")
    else:
        plt.scatter(y[idx], predicted[idx], s=12, alpha=0.6)
        low = min(y[idx].min(), predicted[idx].min())
        high = max(y[idx].max(), predicted[idx].max())
        plt.plot(
            [low, high],
            [low, high],
            color="grey",
            linestyle="--",
            label="perfect prediction",
        )
        plt.xlabel("True value")
        plt.ylabel("Predicted value")
        plt.title(f"Predicted vs true, {title_part} {items}")
    plt.legend()
    plt.savefig(path, format="png", dpi=150, bbox_inches="tight")
    plt.close()


# Regression output activations: the values they can predict, as (lowest, highest, in words).
OUTPUT_RANGES = {
    "linear": (-np.inf, np.inf, "of any size"),
    "relu": (0, np.inf, "of 0 or more"),
    "softplus": (0, np.inf, "above 0"),
    "sigmoid": (0, 1, "between 0 and 1"),
    "tanh": (-1, 1, "between -1 and 1"),
}


def warn_output_range(graph, activation):
    """Regression: say so when the output activation cannot reach some of the target values.
    The run goes on; whether that makes sense is the designer's choice."""
    y = graph["y"][graph["labelled"]]
    low, high, words = OUTPUT_RANGES[activation]
    if y.min() < low or y.max() > high:
        print(
            f"WARNING: the {activation} output only predicts values {words}, "
            f"but the targets range from {y.min():.4g} to {y.max():.4g}"
        )


def predictions_table(items, graph, predicted, assignment):
    """One row per node (or sample): its split or fold, and the prediction."""
    id_name = {"shared": "sample_id", "own": "graph_id"}.get(
        graph.get("graph_input"), "node_id"
    )
    if graph["task"] == "multilabel":
        names, y = graph["label_names"], graph["y"].numpy()
        yes = predicted >= graph["threshold"]
        table = pd.DataFrame(
            {
                id_name: items["ids"],
                "split": assignment,
                "predicted_labels": [
                    ",".join(n for n, is_yes in zip(names, row) if is_yes)
                    for row in yes
                ],
            }
        )
        for j, name in enumerate(names):
            table[f"true_{name}"] = (
                pd.Series(y[:, j]).map({1.0: "1", 0.0: "0"}).fillna("")
            )  # empty = unknown
            table[f"prob_{name}"] = predicted[:, j]
        return table
    if graph["task"] == "classification":
        class_names = graph["class_names"]
        table = pd.DataFrame(
            {
                id_name: items["ids"],
                "true_label": items["labels"],
                "split": assignment,
                "predicted_label": [class_names[i] for i in predicted.argmax(axis=1)],
            }
        )
        for i, name in enumerate(class_names):
            table[f"prob_{name}"] = predicted[:, i]
        return table
    return pd.DataFrame(
        {
            id_name: items["ids"],
            "true_value": items["labels"],
            "split": assignment,
            "predicted_value": predicted,
        }
    )


def save_model(model, config, graph, items, params, args):
    """Weights as safetensors, and a JSON file with everything needed to rebuild the model
    and prepare new data the same way (no pickle)."""
    save_file(model.state_dict(), args.out_weights)
    task = params["task"]
    regression = graph["task"] == "regression"
    graph_level = graph.get("level") == "graph"
    shared_graph = graph.get("graph_input") == "shared"
    architecture = {
        "format": "galaxy-gnn-model",
        "format_version": 2,
        "tool_version": args.tool_version,
        "task": graph["task"],
        "level": "graph" if graph_level else "node",
        # Graph level: a shared graph with node values per sample, or one graph per sample ("own").
        "graph_input": graph.get("graph_input"),
        # Graph level: how to turn new samples into the same graphs (node order, tables, pooling).
        "pooling": config.get("pooling"),
        "node_ids": items.get("node_ids"),
        "node_values": (
            [{"orientation": o} for o in node_value_orientations(task["input_samples"])]
            if shared_graph
            else None
        ),
        # Shared graph: one scaling number per (node, table), node by node:
        # position = node index * number of tables + table index.
        "scaling_order": "node-major" if shared_graph else None,
        "batch_size": config.get("batch_size"),
        "in_dim": len(items["feature_names"]),
        "num_outputs": int(graph["num_outputs"]),
        "hidden_layers": config["hidden_layers"],
        "dense_layers": config["dense_layers"],
        "output_layer": config["output_layer"],
        "output_activation": task["output_activation"],
        "feature_names": list(items["feature_names"]),
        "scaling": items["scaling"],
        "data_prep": params["data_prep"],
        "class_names": (
            [str(name) for name in graph["class_names"]]
            if graph["class_names"]
            else None
        ),
        # Multi-label: the label names, the yes/no threshold, how the labels were given;
        # class_weights then holds one [no, yes] pair per label.
        "label_names": graph.get("label_names"),
        "threshold": graph.get("threshold"),
        "label_format": (
            task["input_graph"].get("label_format")
            if graph["task"] == "multilabel"
            else None
        ),
        "class_weights": model.class_weights,
        "target_shift": float(model.target_shift),
        "target_scale": float(model.target_scale),
        # Regression: the standard deviation of the training targets, also when the target was
        # not standardized (the explanation tool divides fidelity by it).
        "target_std": model.target_std if regression else None,
        "balancing": (
            None
            if regression
            else {"weighting": task["weighting"], "focal": task["focal"]}
        ),
        "training": params["training"],
    }
    with open(args.out_architecture, "w") as f:
        json.dump(architecture, f, indent=2)


def check_gps_heads(config, num_outputs):
    """A GPSConv layer splits its units over the attention heads, so they must divide evenly."""
    layers = [(spec, int(spec["units"]), "") for spec in config["hidden_layers"]]
    note = " (the output layer has one unit per class or label, or one for regression)"
    layers.append((config["output_layer"], num_outputs, note))
    for spec, units, note in layers:
        if spec["layer_type"] == "GPSConv" and units % int(spec["heads"]):
            fail(
                f"GPSConv needs units divisible by its attention heads, got {units} units and "
                f"{spec['heads']} heads{note}"
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--inputs", required=True, help="JSON file with all tool parameters"
    )
    add_data_arguments(parser)
    parser.add_argument("--out-metrics", required=True)
    parser.add_argument("--out-predictions", required=True)
    parser.add_argument("--out-history")
    parser.add_argument("--out-weights", help="model weights, safetensors")
    parser.add_argument(
        "--out-architecture", help="everything needed to rebuild the model, JSON"
    )
    parser.add_argument("--tool-version", default="")
    parser.add_argument("--out-plot")
    args = parser.parse_args()

    with open(args.inputs) as f:
        params = json.load(f)
    task = params["task"]
    scheme = task["scheme"]
    seed = int(params["training"]["seed"])
    np.random.seed(seed)
    graph_level = args.level != "node"
    inputs, table_name = {
        "node": ("input_graph", "node table"),
        "graph": ("input_samples", "sample table"),
        "own_graph": ("input_graphs", "graph table"),
    }[args.level]
    if scheme["selected_scheme"] == "predefined" and not galaxy_columns(
        task[inputs].get("split_column")
    ):
        fail(f"the predefined split scheme needs a split column in the {table_name}")

    graph, items = load_data(params, args)

    if graph["task"] == "regression":
        warn_output_range(graph, task["output_activation"])

    architecture = params["architecture"]
    config = {
        "task": task,
        "hidden_layers": [
            flatten_layer(layer) for layer in architecture["hidden_layers"]
        ],
        "dense_layers": [
            dict(layer, layer_type="Linear")
            for layer in architecture["dense_head"]["dense_layers"]
        ],
        "output_layer": flatten_layer(architecture["output_layer"]),
        "training": params["training"],
    }
    if graph_level:
        # After pooling there are no edges left, so a graph-level output layer is always Linear.
        config.update(
            output_layer={"layer_type": "Linear"},
            pooling=task["pooling"],
            batch_size=int(task["batch_size"]),
        )
        print(f"output layer: Linear (graph-level); pooling: {task['pooling']}")
        if config["batch_size"] < 2 and any(
            layer["normalization"] == "batch" for layer in config["dense_layers"]
        ):
            fail(
                "batch normalization in the dense head needs a batch size of at least 2 "
                "(it averages over the samples of a batch)"
            )
    check_gps_heads(config, graph["num_outputs"])
    if config["dense_layers"]:
        print(f"dense head: {len(config['dense_layers'])} layers")
    result = run_scheme(graph, scheme, items["split"], config, seed)
    model, history, metrics, predicted, assignment, (plot_title, plot_idx) = result

    # --- outputs ---
    metrics.index.name = "metric"
    metrics.to_csv(args.out_metrics, sep="\t", float_format="%.4g")
    print(metrics.to_string(float_format="%.4g"))
    predictions = predictions_table(items, graph, predicted, assignment)
    predictions.to_csv(args.out_predictions, sep="\t", index=False, float_format="%.4f")
    if args.out_history:
        pd.DataFrame(history).to_csv(
            args.out_history, sep="\t", index=False, float_format="%.6f"
        )
    if args.out_plot:
        save_plot(
            args.out_plot, graph["y"].numpy(), predicted, graph, plot_title, plot_idx
        )
    if args.out_weights:
        save_model(model, config, graph, items, params, args)


if __name__ == "__main__":
    main()
