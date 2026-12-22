"""Reading and checking the input tables, and turning them into one graph."""

import gzip
import sys

import numpy as np
import pandas as pd
import torch
from torch_geometric.data import Data
from torch_geometric.utils import remove_self_loops, to_undirected


def fail(message):
    """Stop with a readable message and a non-zero exit code (Galaxy shows stderr)."""
    print(f"ERROR: {message}", file=sys.stderr)
    sys.exit(1)


def read_table(path, ext, what, **kwargs):
    """Read a Galaxy table using its datatype, since job paths may lack extensions."""
    sep, other = (",", "\t") if ext == "csv" else ("\t", ",")
    compressed = ext == "tabular.gz"
    opener = gzip.open if compressed else open
    with opener(path, "rt") as f:
        first_line = f.readline()
    if not first_line.strip():
        fail(f"the {what} is empty")
    if sep not in first_line and other in first_line:
        found, datatype = ("commas", "csv") if other == "," else ("tabs", "tabular")
        fail(
            f"the {what} is marked as '{ext}' in Galaxy but is separated by {found}. "
            f"Change its datatype to {datatype} (pencil icon > Datatypes)."
        )
    try:
        return pd.read_csv(
            path, sep=sep, compression="gzip" if compressed else None, **kwargs
        )
    except pd.errors.ParserError as error:
        fail(f"cannot read the {what}: {error}")


def galaxy_columns(value):
    """Galaxy writes a data_column as a list of 1-based numbers ([3], or [2, 3, 4] when
    several may be chosen); an unset optional column is [null]. Returns the numbers."""
    if value is None:
        return []
    values = value if isinstance(value, list) else str(value).split(",")
    return [v for v in values if v is not None]


def column_name(table, galaxy_index, what):
    """Galaxy data_column values are 1-based column numbers."""
    i = int(galaxy_index) - 1
    if not 0 <= i < table.shape[1]:
        fail(
            f"{what} column {galaxy_index} does not exist (the table has {table.shape[1]} columns)"
        )
    return table.columns[i]


def required_column(table, value, what):
    """Name of the column chosen in a required single data_column parameter."""
    return column_name(table, galaxy_columns(value)[0], what)


def label_columns(nodes, params):
    """The label column, or for multi-label with one column per label, the label columns."""
    label_format = params.get("label_format")  # multi-label only
    if label_format is None:
        return [required_column(nodes, params["label_column"], "label")]
    if label_format["format"] == "list":
        return [required_column(nodes, label_format["label_column"], "label")]
    return [
        column_name(nodes, i, "label")
        for i in galaxy_columns(label_format["label_columns"])
    ]


def load_nodes(path, ext, params):
    """Node table -> ids, raw feature matrix, label strings (one column per label column),
    optional split column."""
    nodes = read_table(path, ext, "node table", dtype=str, keep_default_na=False)
    id_col = required_column(nodes, params["id_column"], "node id")
    label_cols = label_columns(nodes, params)
    node_ids = nodes[id_col].tolist()
    if len(set(node_ids)) != len(node_ids):
        duplicated = nodes[id_col][nodes[id_col].duplicated()].iloc[0]
        fail(f"node id '{duplicated}' appears more than once")

    split_col = None
    split_given = galaxy_columns(params.get("split_column"))
    if split_given:
        split_col = column_name(nodes, split_given[0], "split")

    values, feature_names = node_features(
        nodes, params["feature_columns"], {id_col, split_col}, label_cols
    )
    split = nodes[split_col].to_numpy() if split_col else None
    return node_ids, values, feature_names, nodes[label_cols], split


def node_features(nodes, features, used, label_cols=()):
    """The feature columns of a node table (all other numeric columns, or the chosen ones)
    -> float matrix [num_nodes, num_features] and the column names."""
    if features["selected"] == "all":
        others = [c for c in nodes.columns if c not in used and c not in label_cols]
        # A column without a single number (an unused split column, a name) is text, not a feature.
        text = [
            c for c in others if pd.to_numeric(nodes[c], errors="coerce").isna().all()
        ]
        feature_names = [c for c in others if c not in text]
        if text:
            print(f"text columns left out of the features: {', '.join(text)}")
    else:
        feature_names = [
            column_name(nodes, i, "feature")
            for i in galaxy_columns(features["columns"])
        ]
        both = [c for c in feature_names if c in label_cols]
        if both:
            fail(f"column '{both[0]}' is both a label and a feature")
    if not feature_names:
        fail("node table has no feature columns")
    values = nodes[feature_names].apply(pd.to_numeric, errors="coerce")
    if np.isinf(values.to_numpy(dtype=float)).any():
        fail("node features must be finite numbers")
    if values.isna().any().any():
        bad = values.columns[values.isna().any()][0]
        hint = ""
        if features["selected"] == "all":
            hint = (
                " With 'All other numeric columns' every column that holds a number is a feature: "
                "fix its values, or choose the feature columns."
            )
        fail(f"feature column '{bad}' has missing or non-numeric values.{hint}")
    return values.to_numpy(dtype=float), feature_names


def load_edges(path, ext, params, index_of):
    """Edge list: one row per edge, two columns name the end nodes."""
    edges = read_table(path, ext, "edge table", dtype=str, keep_default_na=False)
    source_col = required_column(edges, params["source_column"], "source")
    target_col = required_column(edges, params["target_column"], "target")
    endpoints = pd.concat([edges[source_col], edges[target_col]])
    unknown = endpoints[~endpoints.isin(index_of.keys())]
    if len(unknown):
        fail(f"edge table mentions '{unknown.iloc[0]}', which is not in the node table")
    source = edges[source_col].map(index_of).to_numpy()
    target = edges[target_col].map(index_of).to_numpy()
    return np.stack([source, target])


LEVEL = {
    "node": "Node",
    "sample": "Graph",
}  # the task names on the form, per kind of item
NODE_ID_HINT = "If its first row and first column hold node ids, select that option."


def load_adjacency(path, ext, params, node_ids, index_of):
    """Adjacency matrix: entry (i, j) != 0 means an edge from node i to node j."""
    if params["has_node_ids"]:
        # First row and first column name the nodes; reorder to the node table's order.
        matrix = read_table(path, ext, "adjacency matrix", index_col=0, dtype=str)
        if list(matrix.index) != list(matrix.columns):
            fail(
                "the adjacency matrix must list the same node ids, in the same order, "
                "in its first row and its first column"
            )
        missing = [n for n in matrix.index if n not in index_of]
        if missing:
            fail(
                f"adjacency matrix mentions '{missing[0]}', which is not in the node table"
            )
        rows = matrix.index.map(index_of).to_numpy()
    else:
        # No names: row/column i is the i-th node of the node table.
        matrix = read_table(path, ext, "adjacency matrix", header=None, dtype=str)
        rows = np.arange(matrix.shape[0])
        if matrix.shape[0] != len(node_ids):
            fail(
                f"the adjacency matrix has {matrix.shape[0]} rows but the node table "
                f"has {len(node_ids)} nodes. {NODE_ID_HINT}"
            )
    i, j = np.nonzero(adjacency_values(matrix, params["has_node_ids"]))
    return np.stack([rows[i], rows[j]])


def adjacency_values(matrix, has_node_ids):
    """The numbers of a square adjacency matrix, or a readable error."""
    if matrix.shape[0] != matrix.shape[1]:
        fail(
            f"the adjacency matrix must be square, got {matrix.shape[0]} x {matrix.shape[1]}"
        )
    values = matrix.apply(pd.to_numeric, errors="coerce").to_numpy(
        dtype=float
    )  # text -> NaN
    if np.isinf(values).any():
        fail("adjacency matrix entries must be finite numbers")
    if np.isnan(values).any():
        r, c = np.argwhere(np.isnan(values))[0]
        hint = "" if has_node_ids else f" {NODE_ID_HINT}"
        fail(
            f"the adjacency matrix has a missing or non-numeric entry "
            f"'{matrix.iat[r, c]}' (row {r + 1}, column {c + 1}).{hint}"
        )
    return values


def scale_features(values, method, saved=None, item="node"):
    """Returns the scaled matrix and the numbers needed to scale new data the same way.
    With saved (the scaling of a trained model) its numbers are used instead of new ones.
    item: what one row of values belongs to, for the message."""
    if saved:
        shift, scale = np.array(saved["shift"]), np.array(saved["scale"])
        if len(shift) != values.shape[1]:
            fail(
                f"the data have {values.shape[1]} feature values per {item}, the model expects {len(shift)}"
            )
        return (values - shift) / scale, saved
    if method == "standard":
        shift, scale = values.mean(axis=0), values.std(axis=0)
    elif method == "minmax":
        shift, scale = values.min(axis=0), values.max(axis=0) - values.min(axis=0)
    else:
        return values, None
    scale[scale == 0] = (
        1.0  # a constant column becomes all zeros instead of dividing by 0
    )
    return (values - shift) / scale, {
        "method": method,
        "shift": shift.tolist(),
        "scale": scale.tolist(),
    }


def class_labels(labels, item="node"):
    """Category labels -> class index per node or sample (-1 = unlabelled) and the sorted class names."""
    class_names = sorted(set(labels) - {""})
    if len(class_names) < 2:
        fail(f"need at least two classes in the label column, found {class_names}")
    num_labelled = sum(label != "" for label in labels)
    if len(class_names) > num_labelled / 2:
        fail(
            f"the label column has {len(class_names)} different values for {num_labelled} labelled "
            f"{item}s. Labels must be categories (for example driver / passenger); did you choose "
            f"the id column as the label column? For numeric labels choose '{LEVEL[item]} regression'."
        )
    class_index = {name: i for i, name in enumerate(class_names)}
    return np.array([class_index.get(label, -1) for label in labels]), class_names


def numeric_labels(labels, item="node"):
    """Number labels -> one float per node or sample (NaN = unlabelled)."""
    values = pd.to_numeric(
        pd.Series(labels).replace("", np.nan), errors="coerce"
    ).to_numpy(dtype=float)
    if np.isinf(values).any():
        fail("regression targets must be finite numbers")
    not_numbers = [
        label for label, value in zip(labels, values) if label != "" and np.isnan(value)
    ]
    if not_numbers:
        fail(
            f"{LEVEL[item].lower()} regression needs numbers in the label column, found '{not_numbers[0]}'. "
            f"For category labels choose '{LEVEL[item]} classification'."
        )
    if (~np.isnan(values)).sum() < 2:
        fail(f"{LEVEL[item].lower()} regression needs at least two labelled {item}s")
    return values


YES = {"1", "1.0", "yes", "true"}
NO = {"0", "0.0", "no", "false"}
SEPARATORS = {"semicolon": ";", "pipe": "|", "comma": ",", "space": " "}


def yes_no(cell, column, node_id):
    """One cell of a multi-label column -> 1 (yes), 0 (no) or NaN (unknown)."""
    value = cell.strip().lower()
    if value in YES:
        return 1.0
    if value in NO:
        return 0.0
    if value == "":
        return np.nan
    fail(
        f"label column '{column}' has the value '{cell}' (node '{node_id}'); label columns hold "
        f"1/0, yes/no, true/false or nothing (unknown)"
    )


def multilabel_targets(label_table, label_format, node_ids, ext):
    """Multi-label labels -> matrix [num_nodes, num_labels] of 1 (yes), 0 (no) and NaN (unknown),
    and the label names."""
    if label_format["format"] == "columns":
        names = list(label_table.columns)
        y = np.array(
            [
                [
                    yes_no(cell, name, node)
                    for cell, node in zip(label_table[name], node_ids)
                ]
                for name in names
            ]
        ).T
    else:
        separator = SEPARATORS[label_format["separator"]]
        if separator == "," and ext == "csv":
            fail(
                "the comma separates the columns of a csv file; choose another separator"
            )
        cells = label_table.iloc[:, 0]
        listed = [
            {name.strip() for name in cell.split(separator)} - {""} for cell in cells
        ]
        names = sorted(set().union(*listed))
        y = np.array([[float(name in found) for name in names] for found in listed])
        if label_format["empty_means"] == "unlabelled":
            y[(cells.str.strip() == "").to_numpy()] = np.nan
    if len(names) < 2:
        fail(
            f"multi-label needs at least two labels, found {names}; for one, choose Node classification"
        )
    for j, name in enumerate(names):
        known = y[:, j][~np.isnan(y[:, j])]
        if not (known == 1).any() or not (known == 0).any():
            fail(f"label '{name}' needs both yes and no among the labelled nodes")
    return y, names


def build_graph(
    params, nodes_path, nodes_ext, structure_path, structure_ext, saved_scaling=None
):
    """All input tables -> one graph dict, plus what the outputs need about the nodes."""
    data_params = params["task"]["input_graph"]
    prep = params["data_prep"]
    task_type = params["task"]["task_type"]

    # --- nodes, features, labels ---
    node_ids, values, feature_names, label_table, split = load_nodes(
        nodes_path, nodes_ext, data_params
    )
    index_of = {node_id: i for i, node_id in enumerate(node_ids)}
    values, scaling = scale_features(values, prep["scaling"], saved_scaling)
    labels = label_table.iloc[
        :, 0
    ].to_numpy()  # the label strings (multi-label: the first column)
    class_names = label_names = None
    if task_type == "classification":
        y, class_names = class_labels(labels)
        labelled = y >= 0
        y = torch.tensor(y, dtype=torch.long)
    elif task_type == "multilabel":
        y, label_names = multilabel_targets(
            label_table, data_params["label_format"], node_ids, nodes_ext
        )
        labelled = ~np.isnan(y).all(axis=1)  # labelled = at least one label known
        y = torch.tensor(y, dtype=torch.float)
    else:
        y = numeric_labels(labels)
        labelled = ~np.isnan(y)
        y = torch.tensor(y, dtype=torch.float)

    # --- edges ---
    structure = data_params["structure"]
    if structure["structure_type"] == "edge_list":
        edge_index = load_edges(structure_path, structure_ext, structure, index_of)
    else:
        edge_index = load_adjacency(
            structure_path, structure_ext, structure, node_ids, index_of
        )
    edge_index = torch.tensor(edge_index, dtype=torch.long)  # [2, num_edges]
    if prep["remove_self_loops"]:
        edge_index, _ = remove_self_loops(edge_index)
    if prep["undirected"]:
        edge_index = to_undirected(
            edge_index, num_nodes=len(node_ids)
        )  # adds every reverse edge once

    graph = {
        "task": task_type,
        "x": torch.tensor(values, dtype=torch.float),  # [num_nodes, num_features]
        "edge_index": edge_index,  # [2, num_edges]
        "y": y,  # [num_nodes]: class index or value; multi-label [num_nodes, num_labels]
        "labelled": labelled,  # [num_nodes] bool
        "class_names": class_names,
        "label_names": label_names,
        "num_outputs": (
            len(class_names) if class_names else len(label_names) if label_names else 1
        ),
    }
    if task_type == "multilabel":
        graph["threshold"] = float(params["task"]["threshold"])
    nodes = {
        "ids": node_ids,
        "labels": labels,
        "split": split,
        "feature_names": feature_names,
        "scaling": scaling,
    }
    return graph, nodes


# ---------------------------------------------------------------- graph-level tasks
# One shared graph, one row of node values per sample: every sample becomes its own graph
# with the same edges, and gets one label.


def load_node_values(path, ext, orientation, what):
    """One node-value table -> numbers with samples as rows and node ids as columns."""
    # Read the header as a plain row: pandas would silently rename a repeated name (A, A.1).
    table = read_table(path, ext, what, header=None, dtype=str, keep_default_na=False)
    table = pd.DataFrame(
        table.iloc[1:, 1:].to_numpy(),
        index=table.iloc[1:, 0],
        columns=table.iloc[0, 1:],
    )
    if orientation == "nodes_in_rows":
        table = table.T
    table.index, table.columns = table.index.astype(str), table.columns.astype(str)
    for ids, kind in ((table.index, "sample"), (table.columns, "node")):
        if ids.duplicated().any():
            fail(
                f"{kind} '{ids[ids.duplicated()][0]}' appears more than once in the {what}"
            )
    values = table.apply(pd.to_numeric, errors="coerce")
    if np.isinf(values.to_numpy(dtype=float)).any():
        fail(f"the {what} contains an infinite value")
    if values.isna().any().any():
        r, c = np.argwhere(values.isna().to_numpy())[0]
        fail(
            f"the {what} has a missing or non-numeric value '{table.iat[r, c]}' "
            f"(sample '{table.index[r]}', node '{table.columns[c]}'). Check the orientation setting."
        )
    return values


def load_shared_structure(path, ext, structure, value_nodes):
    """The shared graph as (node ids it mentions, list of (source id, target id))."""
    if structure["structure_type"] == "edge_list":
        edges = read_table(path, ext, "edge table", dtype=str, keep_default_na=False)
        source = edges[
            required_column(edges, structure["source_column"], "source")
        ].tolist()
        target = edges[
            required_column(edges, structure["target_column"], "target")
        ].tolist()
        if not source:
            fail("the edge table has no edges, only a header line")
        return set(source) | set(target), list(zip(source, target))
    if structure["has_node_ids"]:
        matrix = read_table(path, ext, "adjacency matrix", index_col=0, dtype=str)
        if list(matrix.index) != list(matrix.columns):
            fail(
                "the adjacency matrix must list the same node ids, in the same order, "
                "in its first row and its first column"
            )
        ids = [str(i) for i in matrix.index]
    else:
        # No names: row/column i is the i-th node of the first node-value table.
        matrix = read_table(path, ext, "adjacency matrix", header=None, dtype=str)
        if matrix.shape[0] != len(value_nodes):
            fail(
                f"the adjacency matrix has {matrix.shape[0]} rows but the first node-value table "
                f"has {len(value_nodes)} nodes. {NODE_ID_HINT}"
            )
        ids = list(value_nodes)
    i, j = np.nonzero(adjacency_values(matrix, structure["has_node_ids"]))
    return set(ids), [(ids[a], ids[b]) for a, b in zip(i, j)]


def sample_labels(path, ext, inputs, sample_ids, task_type, kind, ids_from):
    """The sample table (or, with one graph per sample, the graph table): label and split of
    every sample, in the order of sample_ids. kind: 'sample' or 'graph', for messages;
    ids_from: where sample_ids come from, for messages.
    Returns (label strings, split or None, y, class names or None, labelled)."""
    what = f"{kind} table"
    table = read_table(path, ext, what, dtype=str, keep_default_na=False)
    id_col = required_column(table, inputs["sample_id_column"], f"{kind} id")
    label_col = required_column(table, inputs["label_column"], "label")
    if table[id_col].duplicated().any():
        fail(
            f"{kind} '{table[id_col][table[id_col].duplicated()].iloc[0]}' appears more than once in the {what}"
        )
    if not set(table[id_col]) & set(sample_ids):
        fail(
            f"no {kind} id of the {what} (for example '{table[id_col].iloc[0]}') is in the {ids_from} "
            f"(for example '{sample_ids[0]}'). Check the {kind} id column."
        )

    def per_sample(column):
        """A column of the table in the order of sample_ids; '' for samples without a row."""
        value_of = dict(zip(table[id_col], table[column]))
        return np.array([value_of.get(s, "") for s in sample_ids], dtype=object)

    labels = per_sample(label_col)
    split = None
    split_given = galaxy_columns(inputs.get("split_column"))
    if split_given:
        split = per_sample(column_name(table, split_given[0], "split"))
    if task_type == "classification":
        y, class_names = class_labels(labels, item="sample")
        labelled = y >= 0
        y = torch.tensor(y, dtype=torch.long)
    else:
        y, class_names = numeric_labels(labels, item="sample"), None
        labelled = ~np.isnan(y)
        y = torch.tensor(y, dtype=torch.float)
    return labels, split, y, class_names, labelled


def node_value_orientations(inputs):
    """The orientation of every node-value table: the first one, then any added ones."""
    return [inputs["orientation"]] + [
        extra["orientation"] for extra in inputs["more_values"]
    ]


def build_sample_graphs(
    params,
    matrix_files,
    samples_path,
    samples_ext,
    structure_path,
    structure_ext,
    saved_scaling=None,
):
    """Graph-level inputs -> one graph per sample (shared edges, the sample's node values as
    features) in the same graph dict the evaluation schemes use for nodes."""
    task = params["task"]
    inputs = task["input_samples"]
    prep = params["data_prep"]
    task_type = task["task_type"].replace("graph_", "")  # classification or regression

    # --- node values: samples x nodes, one table per data type ---
    tables = [
        load_node_values(path, ext, orientation, f"node-value table {k}")
        for k, ((path, ext), orientation) in enumerate(
            zip(matrix_files, node_value_orientations(inputs)), start=1
        )
    ]
    sample_ids = list(tables[0].index)
    for k, table in enumerate(tables[1:], start=2):
        only_first = [s for s in sample_ids if s not in table.index]
        only_here = [s for s in table.index if s not in tables[0].index]
        if only_first:
            fail(
                f"sample '{only_first[0]}' is in node-value table 1 but not in node-value table {k}. "
                f"All node-value tables must hold the same samples."
            )
        if only_here:
            fail(
                f"sample '{only_here[0]}' is in node-value table {k} but not in node-value table 1. "
                f"All node-value tables must hold the same samples."
            )

    # --- nodes: those in the graph and in every table, in the order of the first table ---
    graph_nodes, pairs = load_shared_structure(
        structure_path, structure_ext, inputs["structure"], list(tables[0].columns)
    )
    node_ids = [
        n
        for n in tables[0].columns
        if n in graph_nodes and all(n in t.columns for t in tables)
    ]
    if not node_ids:
        fail(
            f"no node ids are shared by the graph (for example '{min(graph_nodes)}') and the "
            f"node-value tables (for example '{tables[0].columns[0]}'). Both must use the same ids; "
            f"check the orientation of each table."
        )
    dropped_graph = len(graph_nodes) - len(node_ids)
    dropped_tables = len(set().union(*(t.columns for t in tables))) - len(node_ids)

    values = np.stack(
        [t.loc[sample_ids, node_ids].to_numpy(dtype=float) for t in tables], axis=2
    )  # [S, N, M]
    num_samples, num_nodes, num_matrices = values.shape
    # Scale every (node, table) value across the samples.
    flat, scaling = scale_features(
        values.reshape(num_samples, -1), prep["scaling"], saved_scaling, "sample"
    )
    values = flat.reshape(num_samples, num_nodes, num_matrices)

    labels, split, y, class_names, labelled = sample_labels(
        samples_path,
        samples_ext,
        inputs,
        sample_ids,
        task_type,
        "sample",
        "node-value tables",
    )

    # --- shared edges ---
    index_of = {node_id: i for i, node_id in enumerate(node_ids)}
    kept = [
        (index_of[a], index_of[b]) for a, b in pairs if a in index_of and b in index_of
    ]
    edge_index = (
        torch.tensor(kept, dtype=torch.long).reshape(-1, 2).t().contiguous()
    )  # [2, num_edges]
    if prep["remove_self_loops"]:
        edge_index, _ = remove_self_loops(edge_index)
    if prep["undirected"]:
        edge_index = to_undirected(edge_index, num_nodes=num_nodes)

    data = [
        Data(
            x=torch.tensor(values[s], dtype=torch.float),
            edge_index=edge_index,
            idx=torch.tensor(s),
        )
        for s in range(num_samples)
    ]  # every x: [num_nodes, num_matrices], same edge_index
    print(
        f"{num_samples} samples ({labelled.sum()} labelled), {num_nodes} nodes kept "
        f"({dropped_graph} dropped from the graph, {dropped_tables} from the node-value tables), "
        f"{num_matrices} node values per node, {edge_index.shape[1]} directed edges"
    )

    graph = {
        "task": task_type,
        "level": "graph",
        "graph_input": "shared",
        "data": data,
        "num_node_features": num_matrices,
        "y": y,  # [num_samples]: class index, or value
        "labelled": labelled,  # [num_samples] bool
        "class_names": class_names,
        "num_outputs": len(class_names) if class_names else 1,
    }
    samples = {
        "ids": sample_ids,
        "labels": labels,
        "split": split,
        "node_ids": node_ids,
        "feature_names": [f"values_{k}" for k in range(1, num_matrices + 1)],
        "scaling": scaling,
    }
    return graph, samples


# ---------------------------------------------------------------- one graph per sample
# Every sample has its own graph (for example a molecule: atoms are nodes, bonds are edges):
# a node table and an edge table with a graph id column, and a graph table with the labels.


def build_own_graphs(
    params,
    nodes_path,
    nodes_ext,
    edges_path,
    edges_ext,
    graphs_path,
    graphs_ext,
    saved_scaling=None,
):
    """Node table + edge table + graph table -> one graph per sample, in the same graph dict
    as the shared-graph tasks."""
    task = params["task"]
    inputs = task["input_graphs"]
    prep = params["data_prep"]
    task_type = task["task_type"].replace(
        "own_graph_", ""
    )  # classification or regression

    # --- nodes: graph id, node id, features ---
    nodes = read_table(
        nodes_path, nodes_ext, "node table", dtype=str, keep_default_na=False
    )
    graph_col = required_column(nodes, inputs["node_graph_column"], "graph id")
    node_col = required_column(nodes, inputs["id_column"], "node id")
    repeated = nodes[[graph_col, node_col]].duplicated()
    if repeated.any():
        row = nodes[repeated].iloc[0]
        fail(
            f"node '{row[node_col]}' appears more than once in graph '{row[graph_col]}'"
        )
    values, feature_names = node_features(
        nodes, inputs["feature_columns"], {graph_col, node_col}
    )
    values, scaling = scale_features(
        values, prep["scaling"], saved_scaling
    )  # statistics over all nodes of all graphs
    rows_of = nodes.groupby(
        graph_col, sort=False
    ).indices  # graph id -> its rows in the node table
    sample_ids = list(rows_of)  # in the order of the node table
    row_of = {key: i for i, key in enumerate(zip(nodes[graph_col], nodes[node_col]))}

    # --- edges: graph id, source, target ---
    edges = read_table(
        edges_path, edges_ext, "edge table", dtype=str, keep_default_na=False
    )
    edge_graph = edges[required_column(edges, inputs["edge_graph_column"], "graph id")]
    source = edges[required_column(edges, inputs["source_column"], "source")]
    target = edges[required_column(edges, inputs["target_column"], "target")]
    for g, a, b in zip(edge_graph, source, target):
        for node in (a, b):
            if (g, node) not in row_of:
                fail(
                    f"the edge {a} - {b} of graph '{g}' names node '{node}', which is not in that graph "
                    f"in the node table"
                )
    edge_rows = pd.DataFrame(
        {
            "graph": edge_graph,
            "source": [row_of[key] for key in zip(edge_graph, source)],
            "target": [row_of[key] for key in zip(edge_graph, target)],
        }
    )
    edges_of = edge_rows.groupby(
        "graph", sort=False
    ).indices  # graph id -> its rows in the edge table

    labels, split, y, class_names, labelled = sample_labels(
        graphs_path, graphs_ext, inputs, sample_ids, task_type, "graph", "node table"
    )

    # --- one small graph per sample, with node numbers 0 .. n-1 of its own ---
    data = []
    for s, graph_id in enumerate(sample_ids):
        rows = rows_of[graph_id]
        local = {
            row: i for i, row in enumerate(rows)
        }  # node table row -> node number in this graph
        own = edge_rows.iloc[edges_of.get(graph_id, [])]
        edge_index = torch.tensor(
            [[local[r] for r in own["source"]], [local[r] for r in own["target"]]],
            dtype=torch.long,
        ).reshape(
            2, -1
        )  # [2, num_edges of this graph]
        if prep["remove_self_loops"]:
            edge_index, _ = remove_self_loops(edge_index)
        if prep["undirected"]:
            edge_index = to_undirected(edge_index, num_nodes=len(rows))
        data.append(
            Data(
                x=torch.tensor(values[rows], dtype=torch.float),
                edge_index=edge_index,
                idx=torch.tensor(s),
            )
        )
    print(
        f"{len(sample_ids)} graphs ({labelled.sum()} labelled), {len(nodes)} nodes, {len(edges)} edges "
        f"in the edge table, {len(feature_names)} features per node"
    )

    graph = {
        "task": task_type,
        "level": "graph",
        "graph_input": "own",
        "data": data,
        "num_node_features": len(feature_names),
        "y": y,  # [num_samples]: class index, or value
        "labelled": labelled,  # [num_samples] bool
        "class_names": class_names,
        "num_outputs": len(class_names) if class_names else 1,
    }
    samples = {
        "ids": sample_ids,
        "labels": labels,
        "split": split,
        "feature_names": feature_names,
        "scaling": scaling,
        "graph_node_ids": [
            nodes[node_col].to_numpy()[rows].tolist() for rows in rows_of.values()
        ],
    }
    return graph, samples


# ---------------------------------------------------------------- shared by the tools


def add_data_arguments(parser):
    """The command line arguments that carry the data files."""
    parser.add_argument(
        "--level",
        choices=["node", "graph", "own_graph"],
        default="node",
        help="node tasks, graph tasks on a shared graph, or graph tasks with one graph per sample",
    )
    parser.add_argument("--nodes", help="node table (node tasks, one graph per sample)")
    parser.add_argument("--nodes-ext", default="tabular")
    parser.add_argument(
        "--values",
        action="append",
        default=[],
        help="node-value table (graph tasks), repeatable",
    )
    parser.add_argument("--values-ext", action="append", default=[])
    parser.add_argument(
        "--samples",
        help="sample table (graph tasks), or graph table (one graph per sample)",
    )
    parser.add_argument("--samples-ext", default="tabular")
    parser.add_argument(
        "--structure",
        required=True,
        help="edge list or adjacency matrix file; the edge table with one graph per sample",
    )
    parser.add_argument("--structure-ext", default="tabular")


def load_data(params, args, saved_scaling=None):
    """Read the data files named by add_data_arguments into (graph, items).
    saved_scaling: the scaling of a trained model, to prepare new data the same way."""
    if args.level == "graph":
        expected = len(node_value_orientations(params["task"]["input_samples"]))
        if len(args.values) != expected or len(args.values_ext) != expected:
            fail(
                f"expected {expected} node-value table(s), each with --values and --values-ext"
            )
        return build_sample_graphs(
            params,
            list(zip(args.values, args.values_ext)),
            args.samples,
            args.samples_ext,
            args.structure,
            args.structure_ext,
            saved_scaling,
        )
    if args.level == "own_graph":
        return build_own_graphs(
            params,
            args.nodes,
            args.nodes_ext,
            args.structure,
            args.structure_ext,
            args.samples,
            args.samples_ext,
            saved_scaling,
        )
    graph, items = build_graph(
        params,
        args.nodes,
        args.nodes_ext,
        args.structure,
        args.structure_ext,
        saved_scaling,
    )
    target = (
        f"classes {graph['class_names']}" if graph["class_names"] else "numeric target"
    )
    if graph["task"] == "multilabel":
        target = (
            f"{len(graph['label_names'])} labels: {', '.join(graph['label_names'])}"
        )
    print(
        f"{len(items['ids'])} nodes ({graph['labelled'].sum()} labelled), "
        f"{graph['edge_index'].shape[1]} directed edges, {len(items['feature_names'])} features, {target}"
    )
    if graph["task"] == "multilabel":
        print(f"decision threshold {graph['threshold']:g}")
    return graph, items
