"""The network: layers chosen one by one on the tool form."""

import torch
import torch.nn.functional as F
from safetensors.torch import load_file
from torch_geometric.nn import (
    ChebConv,
    GATConv,
    GATv2Conv,
    GCNConv,
    GINConv,
    global_add_pool,
    global_max_pool,
    global_mean_pool,
    GPSConv,
    GraphNorm,
    ResGatedGraphConv,
    SAGEConv,
    TransformerConv,
)

# Activations are small modules, one per layer: prelu learns its slope below 0, and that
# slope is saved with the weights. The others have nothing to learn.
ACTIVATIONS = {
    "relu": torch.nn.ReLU,
    "elu": torch.nn.ELU,
    "leaky_relu": torch.nn.LeakyReLU,
    "prelu": torch.nn.PReLU,
    "gelu": torch.nn.GELU,
    "tanh": torch.nn.Tanh,
    "sigmoid": torch.nn.Sigmoid,
    "softplus": torch.nn.Softplus,
    "linear": torch.nn.Identity,
}

# Graph-level tasks: how the node outputs of one sample become one vector.
POOLING = {"mean": global_mean_pool, "max": global_max_pool, "sum": global_add_pool}


def flatten_layer(form_layer):
    """The form nests the type-specific settings in a conditional; merge them into one dict."""
    spec = {k: v for k, v in form_layer.items() if k != "layer_selection"}
    spec.update(form_layer["layer_selection"])
    return spec


def normalization_of(spec):
    """The normalization of a layer: none, batch, layer or graph. Older specs only have the
    batch_norm checkbox, which means batch or none."""
    if "normalization" in spec:
        return spec["normalization"]
    return "batch" if spec.get("batch_norm") else "none"


def make_norm(kind, width):
    """Batch normalizes each feature over all nodes; layer normalizes each node over its own
    features; graph normalizes each feature over the nodes of one sample."""
    if kind == "batch":
        return torch.nn.BatchNorm1d(width)
    if kind == "layer":
        return torch.nn.LayerNorm(width)
    if kind == "graph":
        return GraphNorm(width)
    return torch.nn.Identity()


def gin_mlp(in_dim, out_dim):
    """The small MLP inside a GIN layer."""
    return torch.nn.Sequential(
        torch.nn.Linear(in_dim, out_dim),
        torch.nn.ReLU(),
        torch.nn.Linear(out_dim, out_dim),
    )


class GPSLayer(torch.nn.Module):
    """GraphGPS layer (Rampasek et al. 2022): a GIN layer over the edges and attention over all
    nodes of each graph, each with a residual and a normalization, added, then an MLP. GPSConv
    keeps the width, so a Linear layer first brings the input to the chosen units."""

    def __init__(self, in_dim, out_dim, heads, attn_type, normalization="none"):
        super().__init__()
        self.project = torch.nn.Linear(in_dim, out_dim)
        # GPSConv always normalizes inside; with none it keeps its default (batch norm).
        # Layer norm in "node" mode is the same per-node layer norm as in the other layers.
        norm = {"layer": "layer_norm", "graph": "graph_norm"}.get(
            normalization, "batch_norm"
        )
        norm_kwargs = {"mode": "node"} if normalization == "layer" else None
        self.gps = GPSConv(
            out_dim,
            GINConv(gin_mlp(out_dim, out_dim)),
            heads=heads,
            attn_type=attn_type,
            norm=norm,
            norm_kwargs=norm_kwargs,
        )

    def forward(self, x, edge_index, batch=None):
        # batch keeps the attention inside each sample's graph (None: one graph, all nodes)
        return self.gps(self.project(x), edge_index, batch)


def heads_and_width(spec, out_dim):
    """Attention layers: number of heads, and the output width (heads side by side with concat)."""
    heads = int(spec.get("heads", 1))
    concat = bool(spec.get("concat", True))
    return heads, concat, heads * out_dim if concat else out_dim


def make_layer(spec, in_dim, out_dim):
    """One layer from its form settings. Returns (layer, its output width)."""
    kind = spec["layer_type"]
    if kind == "GCNConv":
        return GCNConv(in_dim, out_dim), out_dim
    if kind == "SAGEConv":
        return SAGEConv(in_dim, out_dim, aggr=spec.get("aggr", "mean")), out_dim
    if kind in ("GATConv", "GATv2Conv", "TransformerConv"):
        heads, concat, width = heads_and_width(spec, out_dim)
        layer_class = {
            "GATConv": GATConv,
            "GATv2Conv": GATv2Conv,
            "TransformerConv": TransformerConv,
        }[kind]
        return layer_class(in_dim, out_dim, heads=heads, concat=concat), width
    if kind == "ChebConv":
        return ChebConv(in_dim, out_dim, K=int(spec["K"])), out_dim
    if kind == "ResGatedGraphConv":
        return ResGatedGraphConv(in_dim, out_dim), out_dim
    if kind == "GPSConv":
        return (
            GPSLayer(
                in_dim,
                out_dim,
                int(spec["heads"]),
                spec["attn_type"],
                normalization_of(spec),
            ),
            out_dim,
        )
    if kind == "GINConv":
        return GINConv(gin_mlp(in_dim, out_dim)), out_dim
    if kind == "Linear":
        return torch.nn.Linear(in_dim, out_dim), out_dim
    raise ValueError(f"unknown layer type '{kind}'")


def apply_layer(layer, x, edge_index, batch=None):
    """A plain Linear layer looks only at the node features; graph layers also use the edges;
    the GraphGPS layer also needs to know which nodes belong to which sample."""
    if isinstance(layer, torch.nn.Linear):
        return layer(x)
    if isinstance(layer, GPSLayer):
        return layer(x, edge_index, batch)
    return layer(x, edge_index)


class ConfigurableGNN(torch.nn.Module):
    """Hidden layers and dense head layers exactly as listed on the tool form, then an
    output layer with one unit per class (classification) or a single unit (regression).
    Graph-level models pool the node outputs of each sample between the hidden layers
    and the dense head. Returns raw outputs [num_nodes or num_samples, num_outputs]."""

    def __init__(
        self,
        in_dim,
        num_outputs,
        hidden_layers,
        output_layer,
        dense_layers=(),
        output_activation="linear",
        pooling=None,
        num_nodes=None,
    ):
        super().__init__()
        # Hidden layers and the dense head share these lists. Only layers includes the output.
        self.layers = torch.nn.ModuleList()
        self.norms = torch.nn.ModuleList()
        self.activations = torch.nn.ModuleList()
        self.dropouts = []
        self.skips = torch.nn.ModuleList()
        self.residual = []
        self.num_hidden = len(hidden_layers)
        self.pooling = pooling  # None for node tasks
        self.num_nodes = num_nodes  # nodes per sample, for concatenate pooling
        width = in_dim
        for spec in hidden_layers:
            width = self.add_layer(spec, width)
        if pooling == "concatenate":
            width *= num_nodes  # the dense head sees every node's outputs side by side
        # The dense head is a list of Linear layers, built and applied like hidden layers.
        for spec in dense_layers:
            width = self.add_layer(spec, width)
        # The output layer never concatenates heads: its width must be num_outputs.
        output, _ = make_layer(dict(output_layer, concat=False), width, num_outputs)
        self.layers.append(output)
        # Regression only: value = activation(raw output * target_scale + target_shift).
        # Classification applies softmax outside the model (the loss works on the raw outputs).
        self.output_activation = output_activation
        self.output_function = ACTIVATIONS.get(output_activation, torch.nn.Identity)()
        self.target_shift = 0.0
        self.target_scale = 1.0
        self.target_std = None  # regression: the spread of the training targets, saved for explanations
        # Classification only: the loss weight per class, kept for the model export.
        self.class_weights = None

    def add_layer(self, spec, width):
        """One hidden or dense layer with its normalization, activation, dropout and optional
        residual connection; returns its width."""
        in_width = width
        layer, width = make_layer(spec, width, int(spec["units"]))
        self.layers.append(layer)
        self.norms.append(make_norm(normalization_of(spec), width))
        self.activations.append(ACTIVATIONS[spec["activation"]]())
        self.dropouts.append(float(spec["dropout"]))
        residual = bool(spec.get("residual", False))
        self.residual.append(residual)
        # Residual: the layer's input is added to its output; a Linear layer matches the widths if needed.
        needs_projection = residual and in_width != width
        self.skips.append(
            torch.nn.Linear(in_width, width, bias=False)
            if needs_projection
            else torch.nn.Identity()
        )
        return width

    def run_layer(self, k, x, edge_index, batch=None):
        out = apply_layer(self.layers[k], x, edge_index, batch)
        if isinstance(self.norms[k], GraphNorm):
            out = self.norms[k](out, batch)  # graph norm works per sample
        else:
            out = self.norms[k](out)
        out = self.activations[k](out)
        out = F.dropout(out, p=self.dropouts[k], training=self.training)
        if self.residual[k]:
            out = out + self.skips[k](x)
        return out

    def forward(self, x, edge_index, batch=None):
        """batch: [num_nodes] sample of each node (graph-level tasks only)."""
        for k in range(self.num_hidden):
            x = self.run_layer(k, x, edge_index, batch)
        x = self.pool(x, batch)
        for k in range(self.num_hidden, len(self.norms)):  # the dense head
            x = self.run_layer(k, x, edge_index)
        # No activation on the output: logits for classification, a raw value for regression.
        return apply_layer(self.layers[-1], x, edge_index, batch)

    def pool(self, x, batch):
        """Graph-level: node outputs [nodes of all samples, width] -> one row per sample.
        Node level: unchanged."""
        if self.pooling is None:
            return x
        if self.pooling == "concatenate":
            # A batch holds whole samples one after another, each with all nodes in the same order.
            return x.view(-1, self.num_nodes * x.shape[1])
        return POOLING[self.pooling](x, batch)

    def to_value(self, output):
        """Regression: raw outputs [num_nodes, 1] -> predicted values on the original scale."""
        value = output[:, 0] * self.target_scale + self.target_shift
        return self.output_function(value)


def load_model(architecture, weights_path):
    """Rebuild a trained model from the architecture file and the weights the training tool saved.
    The model is returned in evaluation mode."""
    pooling = architecture["pooling"]
    # Only concatenate pooling needs the node count (it only exists for one graph shared by all samples).
    num_nodes = len(architecture["node_ids"]) if pooling == "concatenate" else None
    model = ConfigurableGNN(
        architecture["in_dim"],
        architecture["num_outputs"],
        architecture["hidden_layers"],
        architecture["output_layer"],
        architecture["dense_layers"],
        architecture["output_activation"],
        pooling,
        num_nodes,
    )
    weights = load_file(weights_path)
    try:
        model.load_state_dict(weights, strict=True)
    except RuntimeError as error:
        raise ValueError(
            "The weights do not match the model architecture. "
            "Select both files from the same training run."
        ) from error
    # These are plain attributes, not weights, so they come from the architecture file.
    model.target_shift = architecture["target_shift"]
    model.target_scale = architecture["target_scale"]
    model.class_weights = architecture["class_weights"]
    return model.eval()


def graph_layer_count(architecture):
    """How many steps along the edges the model looks: each layer that uses the edges sees one
    step further, a ChebConv of order K sees K - 1 steps. Linear layers see none. The output
    layer counts too, because in a node task it can be a graph layer."""
    steps = 0
    for spec in architecture["hidden_layers"] + [architecture["output_layer"]]:
        if spec["layer_type"] == "ChebConv":
            steps += int(spec["K"]) - 1
        elif spec["layer_type"] != "Linear":
            steps += 1
    return steps
