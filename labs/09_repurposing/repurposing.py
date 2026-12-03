"""IO, validation, and ranking evaluation shared by the BDHB practical."""
from dataclasses import dataclass
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parent / "data"
FEATURES = ["distance", "target_count", "pathway_overlap"]
KEY = ["disease_id", "drug_id"]
K = 5


@dataclass(frozen=True)
class Inputs:
    graph: nx.Graph
    targets: dict
    modules: dict
    drugs: pd.DataFrame
    diseases: pd.DataFrame
    pairs: pd.DataFrame


def _read(root, name, columns, key):
    table = pd.read_csv(root / f"{name}.csv", keep_default_na=False)
    if list(table.columns) != columns or table.empty or table.duplicated(key).any():
        raise ValueError(f"{name}: expected {columns} with unique keys {key}")
    if table.eq("").any().any():
        raise ValueError(f"{name}: empty fields")
    return table


def load_inputs(root=DATA):
    """Validate all IDs and the complete common ranking universe before analysis."""
    root = Path(root)
    proteins = _read(root, "proteins", ["protein_id"], ["protein_id"])
    edges = _read(root, "interactions", ["protein_a", "protein_b"], ["protein_a", "protein_b"])
    drugs = _read(root, "drugs", ["drug_id", "pathways"], ["drug_id"])
    diseases = _read(root, "diseases", ["disease_id", "pathways", "split"], ["disease_id"])
    target_rows = _read(root, "targets", ["drug_id", "protein_id"], ["drug_id", "protein_id"])
    module_rows = _read(root, "modules", ["disease_id", "protein_id"], ["disease_id", "protein_id"])
    features = _read(root, "pair_features", KEY + FEATURES, KEY)
    labels = _read(root, "associations", KEY + ["status"], KEY)
    protein_ids = set(proteins.protein_id)
    edge_pairs = [tuple(sorted(row)) for row in edges.itertuples(index=False, name=None)]
    if (
        not set(edges.to_numpy().ravel()) <= protein_ids
        or any(a == b for a, b in edge_pairs)
        or len(set(edge_pairs)) != len(edges)
    ):
        raise ValueError("Invalid protein interaction endpoints")
    graph = nx.Graph()
    graph.add_nodes_from(sorted(protein_ids))
    graph.add_edges_from(edge_pairs)
    targets = target_rows.groupby("drug_id")["protein_id"].agg(tuple).to_dict()
    modules = module_rows.groupby("disease_id")["protein_id"].agg(tuple).to_dict()
    if set(targets) != set(drugs.drug_id) or set(modules) != set(diseases.disease_id):
        raise ValueError("Missing or unknown drug/disease in membership tables")
    if not (set(target_rows.protein_id) | set(module_rows.protein_id)) <= protein_ids:
        raise ValueError("Unknown protein in membership tables")
    if set(diseases.split) != {"train", "test"}:
        raise ValueError("Expected fixed train and test disease assignments")
    expected = {(d, r) for d in modules for r in targets}
    for table in (features, labels):
        if set(table[KEY].itertuples(index=False, name=None)) != expected:
            raise ValueError("Expected exactly the complete disease × drug candidate universe")
    if set(labels.status) != {"known", "unlabeled"}:
        raise ValueError("Expected known and unlabeled pairs")
    if not set(labels.loc[labels.status.eq("known"), "disease_id"]) == set(modules):
        raise ValueError("Each disease needs at least one known association")
    values = features[FEATURES].to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Features must be finite and nonnegative")
    pairs = features.merge(labels, on=KEY, validate="one_to_one").merge(
        diseases[["disease_id", "split"]], on="disease_id", validate="many_to_one"
    )
    return Inputs(graph, targets, modules, drugs, diseases, pairs.sort_values(KEY).reset_index(drop=True))


def module_distances(graph, module):
    """Find the smallest hop count from any module protein in one search."""
    module = tuple(module)
    if not module or not set(module) <= graph.nodes:
        raise ValueError("Expected nonempty module with valid graph proteins")
    return nx.multi_source_dijkstra_path_length(graph, module, weight=None)


def degree_pools(graph, distances, module):
    """Use reachable non-module proteins. Each pool contains one exact degree."""
    module = set(module)
    pools = {}
    for protein in sorted(set(distances) - module):
        pools.setdefault(graph.degree(protein), []).append(protein)
    return pools


def rank_and_measure(heldout, scores, method):
    """Rank high-to-low within disease. Break score ties by drug ID."""
    if set(heldout.split) != {"test"} or heldout.duplicated(KEY).any():
        raise ValueError("Supply the unique held-out pairs only")
    scores = np.asarray(scores)
    if scores.shape != (len(heldout),) or not np.isfinite(scores).all():
        raise ValueError("Supply one finite prediction score for every held-out pair")
    ranked = heldout[KEY + ["status"]].assign(score=scores, method=method).sort_values(
        ["disease_id", "score", "drug_id"], ascending=[True, False, True]
    )
    ranked["rank"] = ranked.groupby("disease_id").cumcount() + 1
    rows = []
    for disease_id, group in ranked.groupby("disease_id", sort=True):
        known = int(group.status.eq("known").sum())
        if not known:
            raise ValueError(f"No known association for {disease_id}")
        recovered = int(group.loc[group["rank"] <= K, "status"].eq("known").sum())
        rows.append((method, disease_id, recovered, known, recovered / known))
    return ranked, pd.DataFrame(rows, columns=["method", "disease_id", "known_in_top5", "known_total", "recall_at5"])


def write_rankings(results, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    ranked, metrics = zip(*results)
    ranked = pd.concat(ranked, ignore_index=True)
    metrics = pd.concat(metrics, ignore_index=True)
    ranked.to_csv(output_dir / "rankings.csv", index=False)
    metrics.to_csv(output_dir / "metrics.csv", index=False)
    print(metrics.to_string(index=False))
    print("\nMacro recall@5 (each disease counts once):")
    print(metrics.groupby("method").recall_at5.mean().to_string())
    return ranked, metrics
