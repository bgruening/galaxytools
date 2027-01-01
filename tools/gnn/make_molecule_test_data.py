"""Writes molecule tables for the graph tasks where every sample has its own graph.

Three tables per dataset, in the format the Galaxy tool reads:
  <name>_nodes    graph_id, node_id, one column per atom feature (MUTAG tabular, ESOL csv)
  <name>_edges    graph_id, source, target (each bond once)
  <name>_graphs   graph_id, label, split (70% train, 15% val, 15% test, at random)

MUTAG (188 molecules, mutagenic or not; Debnath et al. 1991) comes from TUDataset through
PyTorch Geometric. ESOL (1,128 molecules, measured log solubility; Delaney 2004) comes from
MoleculeNet as SMILES and needs RDKit to read them (only here, not in the Galaxy tool):

    uv run --no-project --with rdkit --with torch_geometric --with torch --with pandas \
        python make_molecule_test_data.py OUT_FOLDER [N]

With N, a random sample of N molecules of each dataset is written; test-data/ holds 60.
"""

import sys
import tempfile
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

out = Path(sys.argv[1])
limit = int(sys.argv[2]) if len(sys.argv) > 2 else None
out.mkdir(parents=True, exist_ok=True)
downloads = Path(tempfile.gettempdir()) / "gnn_molecule_downloads"
rng = np.random.default_rng(0)


def write(name, graphs, nodes_ext):
    """graphs: list of (graph id, node feature table, list of (source, target), label)."""
    if limit:
        graphs = [
            graphs[i] for i in sorted(rng.choice(len(graphs), limit, replace=False))
        ]
    nodes, edges = [], []
    for graph_id, features, bonds, _ in graphs:
        table = features.copy()
        table.insert(0, "node_id", [f"a{i}" for i in range(len(table))])
        table.insert(0, "graph_id", graph_id)
        nodes.append(table)
        edges += [(graph_id, f"a{i}", f"a{j}") for i, j in bonds]
    nodes = pd.concat(nodes)
    split = rng.choice(["train", "val", "test"], size=len(graphs), p=[0.7, 0.15, 0.15])
    nodes.to_csv(
        out / f"{name}_nodes.{nodes_ext}",
        sep="," if nodes_ext == "csv" else "\t",
        index=False,
        lineterminator="\n",
    )
    pd.DataFrame(edges, columns=["graph_id", "source", "target"]).to_csv(
        out / f"{name}_edges.tabular", sep="\t", index=False, lineterminator="\n"
    )
    pd.DataFrame(
        {
            "graph_id": [g[0] for g in graphs],
            "label": [g[3] for g in graphs],
            "split": split,
        }
    ).to_csv(out / f"{name}_graphs.tabular", sep="\t", index=False, lineterminator="\n")
    print(
        f"{name}: {len(graphs)} graphs, {len(nodes)} nodes, {len(edges)} edges -> {out}"
    )


def mutag():
    from torch_geometric.datasets import TUDataset

    atoms = ["C", "N", "O", "F", "I", "Cl", "Br"]  # MUTAG's one-hot node features
    graphs = []
    for k, data in enumerate(TUDataset(str(downloads), "MUTAG")):
        features = pd.DataFrame(data.x.numpy().astype(int), columns=atoms)
        i, j = data.edge_index.numpy()
        bonds = [(a, b) for a, b in zip(i, j) if a < b]  # stored in both directions
        graphs.append(
            (
                f"mutag{k:03d}",
                features,
                bonds,
                "mutagenic" if int(data.y) == 1 else "not_mutagenic",
            )
        )
    write("mutag", graphs, "tabular")


def esol():
    from rdkit import Chem

    path = downloads / "delaney-processed.csv"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        urllib.request.urlretrieve(
            "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/delaney-processed.csv",
            path,
        )
    table = pd.read_csv(path)
    elements = ["C", "N", "O", "S", "F", "Cl", "Br", "I", "P"]
    graphs = []
    for k, row in table.iterrows():
        molecule = Chem.MolFromSmiles(row["smiles"])
        features = pd.DataFrame(
            [
                {
                    **{f"is_{e}": int(atom.GetSymbol() == e) for e in elements},
                    "degree": atom.GetDegree(),
                    "hydrogens": atom.GetTotalNumHs(),
                    "aromatic": int(atom.GetIsAromatic()),
                    "in_ring": int(atom.IsInRing()),
                    "charge": atom.GetFormalCharge(),
                }
                for atom in molecule.GetAtoms()
            ]
        )
        bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in molecule.GetBonds()]
        graphs.append(
            (
                f"esol{k:04d}",
                features,
                bonds,
                row["measured log solubility in mols per litre"],
            )
        )
    write("esol", graphs, "csv")


mutag()
esol()
