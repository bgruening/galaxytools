"""Plot explanation subgraphs and rankings from the score tables."""

import os
import re

import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

plt.switch_backend("Agg")

DPI = 300
EDGE_COLOURS = LinearSegmentedColormap.from_list(
    "importance", plt.get_cmap("Blues")(np.linspace(0.3, 1, 256))
)
NODE_COLOUR = "#d9d9d9"
OTHER_EDGE_COLOUR = "#bdbdbd"
CENTER_COLOUR = "#d55e00"
FOR_COLOUR, AGAINST_COLOUR = "#0072b2", "#e69f00"
BAR_COLOUR = "#0072b2"

# Legend words for signed scores (Integrated Gradients): what a positive and a negative score do.
SIGN_WORDS = {
    "regression": ("raises the value", "lowers the value"),
    "classification": ("for the prediction", "against the prediction"),
    "multilabel": ("for the prediction", "against the prediction"),
}


def safe_name(item_id):
    """An id as a file name: every character outside A-Za-z0-9_.- becomes _."""
    return re.sub(r"[^A-Za-z0-9_.-]", "_", str(item_id))


def save(fig, path):
    fig.savefig(path, format="png", dpi=DPI, bbox_inches="tight")
    plt.close(fig)


def shown(count, total, what):
    """'top 15 of 40 edges', or 'all features' when everything is shown."""
    return f"all {what}" if count == total else f"top {count} of {total} {what}"


def graph_layout(graph):
    """Node positions by Kamada-Kawai: nodes evenly spaced, few crossing edges (a molecule looks
    like its drawing), and no randomness, so a re-run gives the same figure. It places nodes at
    their distance in the graph; nodes in separate pieces have none, so they are given one step
    more than the longest distance: the pieces sit side by side instead of far apart."""
    undirected = graph.to_undirected()
    dist = dict(nx.shortest_path_length(undirected))
    far = 1 + max(max(d.values()) for d in dist.values())
    dist = {a: {b: dist[a].get(b, far) for b in graph} for a in graph}
    return nx.kamada_kawai_layout(undirected, dist=dist)


def connected_edges(edges, top_n, center=None):
    """The explanation subgraph: up to top_n of the most important edges, all in one piece.
    It grows from the explained node (center), or without one from the most important edge:
    each step adds the most important edge that touches what is already there. So the figure
    shows one connected part around the explained node, not loose edges from all over the graph.
    edges: (source, target, score) rows, largest first."""
    touches_center = center is not None and any(center in (s, t) for s, t, _ in edges)
    reached = {center} if touches_center else {edges[0][0], edges[0][1]}
    left = list(edges)
    chosen = []
    while left and len(chosen) < top_n:
        nearest = next(
            (i for i, (s, t, _) in enumerate(left) if s in reached or t in reached),
            None,
        )
        if nearest is None:  # nothing left that touches the subgraph
            break
        source, target, score = left.pop(nearest)
        chosen.append((source, target, score))
        reached.update((source, target))
    return chosen


def draw_graph(
    path, edges, node_scores, title, top_n, center=None, directed=False, whole=None
):
    """The explanation subgraph (see connected_edges) and its nodes, with center, the explained
    node, outlined. edges: (source, target, score) rows, largest first; node_scores: {node: score}.
    Edge colour and width and node size follow the size of the score. whole: (nodes, edge pairs)
    of the whole graph, to draw it all (one graph per sample, a molecule): the top_n edges are
    then highlighted and the others drawn thin and grey behind them."""
    top = edges[:top_n] if whole is not None else connected_edges(edges, top_n, center)
    graph = nx.DiGraph() if directed else nx.Graph()
    if center is not None:
        graph.add_node(center)
    if whole is not None:
        graph.add_nodes_from(whole[0])
        graph.add_edges_from(
            whole[1], size=None
        )  # not highlighted, unless among the top_n below
    for source, target, score in top:
        graph.add_edge(source, target, size=abs(score))
    highlighted = [e for e in graph.edges if graph.edges[e]["size"] is not None]
    others = [e for e in graph.edges if graph.edges[e]["size"] is None]
    edge_sizes = [graph.edges[e]["size"] for e in highlighted]
    node_sizes = [abs(node_scores.get(n, 0.0)) for n in graph.nodes]
    largest_edge, largest_node = max(edge_sizes), max(node_sizes) or 1.0
    widths = [1 + 5 * s / largest_edge for s in edge_sizes]
    markers = [
        200 + 600 * s / largest_node for s in node_sizes
    ]  # marker area in points squared

    fig, ax = plt.subplots(figsize=(7, 6))
    layout = graph_layout(graph)
    # arrows=True draws each edge as its own patch that stops at the node's border; an
    # undirected graph gets no arrow heads. The grey edges first, so they lie behind.
    nx.draw_networkx_edges(
        graph,
        layout,
        ax=ax,
        edgelist=others,
        edge_color=OTHER_EDGE_COLOUR,
        width=0.8,
        arrows=True,
        arrowsize=8,
        node_size=markers,
    )
    nx.draw_networkx_edges(
        graph,
        layout,
        ax=ax,
        edgelist=highlighted,
        edge_color=edge_sizes,
        edge_cmap=EDGE_COLOURS,
        edge_vmin=0,
        edge_vmax=largest_edge,
        width=widths,
        arrows=True,
        arrowsize=12,
        node_size=markers,
    )
    nx.draw_networkx_nodes(
        graph,
        layout,
        ax=ax,
        node_color=NODE_COLOUR,
        node_size=markers,
        edgecolors=[CENTER_COLOUR if n == center else "#525252" for n in graph.nodes],
        linewidths=[3 if n == center else 0.8 for n in graph.nodes],
    )
    nx.draw_networkx_labels(graph, layout, ax=ax, font_size=8)

    colours = plt.cm.ScalarMappable(
        norm=Normalize(vmin=0, vmax=largest_edge), cmap=EDGE_COLOURS
    )
    fig.colorbar(colours, ax=ax, shrink=0.7).set_label("edge Absolute score")
    handles = [
        Line2D(
            [],
            [],
            marker="o",
            linestyle="",
            markersize=9,
            markerfacecolor=NODE_COLOUR,
            markeredgecolor="#525252",
            label="larger node = more important",
        )
    ]
    if center is not None:
        handles.append(
            Line2D(
                [],
                [],
                marker="o",
                linestyle="",
                markersize=9,
                markerfacecolor=NODE_COLOUR,
                markeredgecolor=CENTER_COLOUR,
                markeredgewidth=3,
                label="explained node",
            )
        )
    if others:
        handles.append(
            Line2D([], [], color=OTHER_EDGE_COLOUR, linewidth=1.5, label="other edges")
        )
    ax.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0),
        ncol=len(handles),
        frameon=False,
        fontsize=9,
    )
    if whole is None:
        subtitle = f"Explanation subgraph ({len(top)} edges)"
    else:
        subtitle = f"{len(highlighted)} of {graph.number_of_edges()} edges highlighted"
    ax.set_title(f"{title}\n{subtitle}", fontsize=10)
    ax.axis("off")
    save(fig, path)


def draw_features(path, names, scores, title, top_n, signed=None, what="features"):
    """Horizontal bars of the top_n scores by size, largest at the top. signed: None when the
    scores are sizes, else the legend words for a positive and a negative score. what: what the
    bars are (features or nodes), for the title."""
    ranked = np.argsort(-np.abs(np.asarray(scores, dtype=float)), kind="stable")
    order = ranked[:top_n][::-1]
    names = [str(names[i]) for i in order]
    values = [float(scores[i]) for i in order]

    fig, ax = plt.subplots(figsize=(6, 1.2 + 0.3 * len(values)))
    if signed:
        colours = [FOR_COLOUR if v >= 0 else AGAINST_COLOUR for v in values]
        ax.barh(names, values, color=colours)
        ax.axvline(0, color="#525252", linewidth=0.8)
        ax.legend(
            handles=[
                Patch(color=FOR_COLOUR, label=signed[0]),
                Patch(color=AGAINST_COLOUR, label=signed[1]),
            ],
            loc="best",
            fontsize=8,
        )
        ax.set_xlabel("Score")
    else:
        ax.barh(names, values, color=BAR_COLOUR)
        ax.set_xlabel("Absolute score")
    ax.set_title(f"{title}\n{shown(len(values), len(scores), what)}", fontsize=10)
    ax.tick_params(axis="y", labelsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, path)


# ---------------------------------------------------------------- all figures of one run


def of_item(rows, item):
    """The rows of one item, without the item column."""
    return [row[1:] for row in rows if row[0] == item]


def figure_path(folder, item, kind):
    return os.path.join(folder, f"{safe_name(item)}_{kind}.png")


def item_title(summary_row, architecture, label):
    """Item, prediction (with the true label when known) and method, from the summary row.
    Multi-label: the yes or no for the chosen label, with its probability."""
    item, true, prediction, method = summary_row[:4]
    if architecture["task"] == "multilabel":
        answer = "yes" if float(prediction) >= architecture["threshold"] else "no"
        text = f"{item}: {label} predicted {answer} (probability {prediction})"
    else:
        text = f"{item}: predicted {prediction}"
    if true != "":
        text += f", true {true}"
    return f"{text}\n{method}"


def draw_item(folder, item, title, tables, top_n, signed, center, directed, whole):
    """The graph figure and the feature figure of one explained item. whole: see draw_graph."""
    edges, nodes, features = (of_item(rows, item) for rows in tables)
    # The rows hold only what the item's graph layers reach (scores of 0 are left out), so for a
    # node this is its neighbourhood. A model without graph layers has no edges: no graph figure.
    if edges:
        draw_graph(
            figure_path(folder, item, "graph"),
            edges,
            dict(nodes),
            title,
            top_n,
            center,
            directed,
            whole,
        )
    names, scores = zip(*features)
    draw_features(
        figure_path(folder, item, "features"), names, scores, title, top_n, signed
    )


def draw_overall(folder, title, tables, top_n):
    """Overall figures: bar charts of the most important features and nodes over all items. With
    one graph per sample there are no overall nodes (every graph is different), so only the
    features are drawn. No overall graph: a graph is shown per explained item only."""
    _, nodes, features = (of_item(rows, "overall") for rows in tables)
    if nodes:
        names, scores = zip(*nodes)
        draw_features(
            figure_path(folder, "overall", "nodes"),
            names,
            scores,
            title,
            top_n,
            what="nodes",
        )
    names, scores = zip(*features)
    draw_features(
        figure_path(folder, "overall", "features"), names, scores, title, top_n
    )


def draw_figures(
    folder, tables, summary, architecture, method, label, top_n, whole_graphs
):
    """All figures of one run: a graph and a feature figure per explained item (summary row), and
    the overall ones. tables: the edge, node and feature rows; label: multi-label, the chosen label;
    whole_graphs: {item: (nodes, edge pairs)} of the items drawn whole (one graph per sample).
    """
    # Only Integrated Gradients gives signed scores: Saliency gives sizes, GNNExplainer 0 to 1.
    signed = (
        SIGN_WORDS[architecture["task"]] if method == "integrated_gradients" else None
    )
    node_task = architecture["level"] == "node"
    directed = not architecture["data_prep"].get("undirected")
    for row in summary:
        item = row[0]
        if item == "overall":
            items = "node" if node_task else "sample"
            draw_overall(
                folder,
                f"Overall ranking across all {items}s\n{row[3]}",
                tables,
                top_n,
            )
        else:
            draw_item(
                folder,
                item,
                item_title(row, architecture, label),
                tables,
                top_n,
                signed,
                item if node_task else None,
                directed,
                whole_graphs.get(item),
            )
