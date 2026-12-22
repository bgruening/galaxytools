"""Writes the small synthetic graph in test-data/ used by the Galaxy tool tests.

60 nodes in 3 classes, 4 features whose mean depends on the class, edges mostly inside
a class. The same graph is written as an edge list and as an adjacency matrix. The same
nodes also get a numeric target (regression) and three yes/no labels (multi-label); a second,
shared graph with node values per sample serves the graph-level tasks.
"""

from pathlib import Path

import numpy as np
import pandas as pd

rng = np.random.default_rng(0)
out = Path(__file__).parent / "test-data"
out.mkdir(exist_ok=True)

classes = np.repeat(["A", "B", "C"], 20)  # [60]
num_nodes = len(classes)
node_ids = [f"n{i:02d}" for i in range(num_nodes)]
centers = {"A": [1, 0, 0, 0], "B": [0, 1, 0, 0], "C": [0, 0, 1, 0]}
features = np.array([centers[c] for c in classes]) + rng.normal(
    0, 1.2, (num_nodes, 4)
)  # [60, 4]

unlabelled = [5, 25, 45]
labels = classes.astype(object)
labels[unlabelled] = ""
# Each class gets 12 train, 4 val and 4 test nodes in random order.
split = np.array(["train"] * 12 + ["val"] * 4 + ["test"] * 4)
split = np.concatenate([rng.permutation(split) for _ in range(3)]).astype(object)
split[unlabelled] = ""


def write(table, name, **kwargs):
    """Every table twice: Galaxy's tab-separated 'tabular' and comma-separated 'csv'."""
    table.to_csv(out / f"{name}.tabular", sep="\t", lineterminator="\n", **kwargs)
    table.to_csv(out / f"{name}.csv", sep=",", lineterminator="\n", **kwargs)


nodes = pd.DataFrame(features.round(4), columns=["f1", "f2", "f3", "f4"])
nodes.insert(0, "node_id", node_ids)
nodes["label"] = labels
nodes["split"] = split
write(nodes, "nodes", index=False)

adjacency = np.zeros((num_nodes, num_nodes), dtype=int)  # [60, 60], symmetric
for i in range(num_nodes):
    for j in range(i + 1, num_nodes):
        p = 0.25 if classes[i] == classes[j] else 0.02
        if rng.random() < p:
            adjacency[i, j] = adjacency[j, i] = 1

write(
    pd.DataFrame(adjacency, index=node_ids, columns=node_ids),
    "adjacency",
    index_label="node_id",
)
write(pd.DataFrame(adjacency), "adjacency_no_ids", header=False, index=False)
source, target = np.nonzero(np.triu(adjacency))  # each undirected edge once
write(
    pd.DataFrame(
        {"source": np.array(node_ids)[source], "target": np.array(node_ids)[target]}
    ),
    "edges",
    index=False,
)
print(f"{num_nodes} nodes, {len(source)} undirected edges -> {out}")

# Regression: the same nodes and edges with a numeric target that depends on the node's
# own features and on the average features of its neighbours, so the graph helps.
neighbour_mean = (
    adjacency @ features / np.maximum(adjacency.sum(axis=1, keepdims=True), 1)
)  # [60, 4]
weights = np.array([2.0, -1.0, 1.5, 0.5])
target = (
    features @ weights
    + 2.0 * (neighbour_mean @ weights)
    + rng.normal(0, 0.3, num_nodes)
)  # [60]
regression = nodes[["node_id", "f1", "f2", "f3", "f4"]].copy()
regression["target"] = np.where(labels == "", "", target.round(4).astype(str))
regression["split"] = split
write(regression, "nodes_regression", index=False)

# Graph-level tasks: one shared graph, one row of node values per sample. A separate random
# generator keeps the node-level files above unchanged.
rng = np.random.default_rng(1)
num_graph_nodes, num_samples = 30, 80
graph_nodes = [f"g{i:02d}" for i in range(1, num_graph_nodes + 1)]
ring = [(i, (i + 1) % num_graph_nodes) for i in range(num_graph_nodes)]
chords = [(i, (i + 5) % num_graph_nodes) for i in range(0, num_graph_nodes, 3)]
graph_edges = pd.DataFrame(
    [(graph_nodes[i], graph_nodes[j]) for i, j in ring + chords],
    columns=["source", "target"],
)
graph_edges.to_csv(
    out / "sample_graph_edges.tabular", sep="\t", index=False, lineterminator="\n"
)
graph_adjacency = np.zeros((num_graph_nodes, num_graph_nodes), dtype=int)
for i, j in ring + chords:
    graph_adjacency[i, j] = graph_adjacency[j, i] = 1
pd.DataFrame(graph_adjacency, index=graph_nodes, columns=graph_nodes).to_csv(
    out / "sample_graph_adjacency.tabular",
    sep="\t",
    index_label="node_id",
    lineterminator="\n",
)
pd.DataFrame(graph_adjacency).to_csv(
    out / "sample_graph_adjacency_no_ids.tabular",
    sep="\t",
    header=False,
    index=False,
    lineterminator="\n",
)

sample_ids = [f"s{i:02d}" for i in range(1, num_samples + 1)]
values_a = rng.normal(0, 1, (num_samples, num_graph_nodes))  # [80, 30]
values_b = values_a + rng.normal(0, 0.5, (num_samples, num_graph_nodes))  # [80, 30]
pd.DataFrame(values_a.round(4), index=sample_ids, columns=graph_nodes).to_csv(
    out / "sample_values_a.tabular",
    sep="\t",
    index_label="sample_id",
    lineterminator="\n",
)
# Stored the other way round (rows = nodes), as expression tables often are.
pd.DataFrame(values_b.round(4).T, index=graph_nodes, columns=sample_ids).to_csv(
    out / "sample_values_b_by_node.csv", index_label="node_id", lineterminator="\n"
)

# The label depends on the values of a connected group of nodes (g01..g06 on the ring).
score = values_a[:, :6].mean(axis=1)  # [80]
sample_class = np.array(["low", "mid", "high"])[
    np.digitize(score, np.quantile(score, [1 / 3, 2 / 3]))
]
sample_target = (3 * score + rng.normal(0, 0.1, num_samples)).round(4)
unlabelled_samples = [4, 44, 74]  # s05, s45, s75
# The 77 labelled samples: 53 train, 12 val, 12 test, in random order.
labelled_positions = [i for i in range(num_samples) if i not in unlabelled_samples]
split_column = np.full(num_samples, "", dtype=object)
split_column[labelled_positions] = rng.permutation(
    np.array(["train"] * 53 + ["val"] * 12 + ["test"] * 12)
)
samples = pd.DataFrame(
    {
        "sample_id": sample_ids,
        "class": sample_class.astype(object),
        "target": sample_target.astype(str),
        "split": split_column,
    }
)
samples.loc[unlabelled_samples, ["class", "target"]] = ""
samples.to_csv(out / "samples.tabular", sep="\t", index=False, lineterminator="\n")
print(
    f"{num_samples} samples on a shared graph of {num_graph_nodes} nodes, {len(graph_edges)} edges -> {out}"
)

# Node multi-label classification: the same 60 nodes, features and graph, with three yes/no
# labels that depend on a node's own features and its neighbours'. Its own random generator
# keeps every file above unchanged.
rng = np.random.default_rng(2)
own_and_neighbours = features + neighbour_mean  # [60, 4]
yes = np.stack(
    [
        own_and_neighbours[:, 0] > 0.6,
        own_and_neighbours[:, 1] > 0.6,
        own_and_neighbours[:, 2] - own_and_neighbours[:, 3] > 0.6,
    ],
    axis=1,
)  # [60, 3]
cells = np.where(yes, "1", "0").astype(object)
cells[rng.random(cells.shape) < 0.1] = ""  # about 10% unknown cells
all_unknown = [7, 27, 47]
cells[all_unknown] = ""
names = ["x", "y", "z"]
multilabel = nodes[["node_id", "f1", "f2", "f3", "f4"]].copy()
for k, name in enumerate(names):
    multilabel[f"label_{name}"] = cells[:, k]
# The same labels as one list per node: the yes labels joined by ';' (unknown cells count as no).
multilabel["labels"] = [
    ";".join(n for n, cell in zip(names, row) if cell == "1") for row in cells
]
multilabel.loc[all_unknown, "labels"] = ""
multilabel_split = np.array(["train"] * 36 + ["val"] * 12 + ["test"] * 12, dtype=object)
multilabel["split"] = rng.permutation(multilabel_split)
multilabel.loc[all_unknown, "split"] = ""
multilabel.to_csv(
    out / "nodes_multilabel.tabular", sep="\t", index=False, lineterminator="\n"
)
print(
    "multi-label: yes per label",
    {n: int((cells[:, k] == "1").sum()) for k, n in enumerate(names)},
    "no per label",
    {n: int((cells[:, k] == "0").sum()) for k, n in enumerate(names)},
)
