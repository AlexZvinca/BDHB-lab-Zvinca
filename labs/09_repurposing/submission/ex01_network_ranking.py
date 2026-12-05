"""Student skeleton for graph distances and a degree-matched control."""
import argparse
from collections import Counter
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from repurposing import DATA, degree_pools, load_inputs, module_distances


def observed_proximity(targets, distances):
    """Return mean nearest-module distance, or None if any target is unreachable."""
    # TODO 1: a distance dictionary lookup gives the nearest module distance.
    # Retain exact matches (distance zero). A missing lookup invalidates the
    # candidate; averaging only mapped targets would change its denominator.
    target_distances = []

    for target in targets:
        if target not in distances:
            return None

        target_distances.append(distances[target])

    return float(np.mean(target_distances))


def matched_distances(target_degrees, pools, distances, replicates, rng):
    """Return a float array with one mean distance per degree-matched draw."""
    # TODO 2: target_degrees is a Counter mapping exact degree to multiplicity.
    # Use rng.choice(..., replace=False) within each degree group and replicate.
    # Groups are disjoint, so concatenating draws keeps all proteins distinct.
    # Raise ValueError if any pool is too small; avoid replacing or dropping proteins.
    null_scores = []

    for _ in range(replicates):
        sampled_targets = []

        for degree, count in target_degrees.items():
            pool = pools.get(degree, ())

            if len(pool) < count:
                raise ValueError(
                    f"Insufficient proteins with degree {degree}"
                )

            sampled = rng.choice(
                pool,
                size=count,
                replace=False
            )

            sampled_targets.extend(sampled)

        mean_distance = np.mean(
            [distances[target] for target in sampled_targets]
        )

        null_scores.append(mean_distance)

    return np.array(null_scores, dtype=float)


def describe_match(observed, null_scores):
    """Return the null mean and z-score, with None for zero null variance."""
    # TODO 3: z = (observed - mean) / population SD (ddof=0).
    # A degenerate null has a mean but no usable z-score.
    mean = float(np.mean(null_scores))
    sd = float(np.std(null_scores, ddof=0))

    if sd == 0:
        return mean, None

    z_score = (observed - mean) / sd

    return mean, float(z_score)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--disease", default="D03")
    parser.add_argument("--replicates", type=int, default=500)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--out", type=Path, default=Path("outputs/ex01"))
    parser.add_argument("--check-input", action="store_true")
    args = parser.parse_args()
    if args.replicates < 2:
        parser.error("--replicates must be at least 2")
    inputs = load_inputs(args.data)
    if args.disease not in inputs.modules:
        parser.error(f"unknown disease {args.disease}")
    graph, module = inputs.graph, inputs.modules[args.disease]
    distances = module_distances(graph, module)
    pools = degree_pools(graph, distances, module)
    if args.check_input:
        print(f"{args.disease}: {len(module)} module proteins; {len(distances)} reachable; "
              f"{len(inputs.targets)} candidate drugs; {len(pools)} degree pools")
        return

    rng = np.random.default_rng(args.seed)
    rows = []
    for drug_id, targets in sorted(inputs.targets.items()):
        count = len(targets)
        raw = observed_proximity(targets, distances)
        if raw is None:
            rows.append((drug_id, count, None, None, None, "unreachable"))
            continue
        degrees = Counter(graph.degree(protein) for protein in targets)
        if any(len(pools.get(degree, ())) < count for degree, count in degrees.items()):
            rows.append((drug_id, count, raw, None, None, "insufficient_degree_pool"))
            continue
        null = matched_distances(degrees, pools, distances, args.replicates, rng)
        null_mean, z_score = describe_match(raw, null)
        rows.append((drug_id, count, raw, null_mean, z_score, "ok" if z_score is not None else "constant_null"))
    ranking = pd.DataFrame(rows, columns=["drug_id", "target_count", "distance", "null_mean", "z_score", "status"])
    ranking["raw_rank"] = sorted_ranks(ranking, "distance")
    ranking["matched_rank"] = sorted_ranks(ranking, "z_score")
    args.out.mkdir(parents=True, exist_ok=True)
    ranking.sort_values(["matched_rank", "drug_id"]).to_csv(args.out / "network_ranking.csv", index=False)
    path_rows = []
    for drug_id, targets in sorted(inputs.targets.items()):
        for target in targets:
            if target not in distances:
                continue
            nearest = min(
                (nx.shortest_path(graph, target, p) for p in module if nx.has_path(graph, target, p)),
                key=lambda path: (len(path), path),
            )
            path_rows.append((drug_id, target, nearest[-1], len(nearest) - 1, " -> ".join(nearest)))
    pd.DataFrame(path_rows, columns=["drug_id", "target", "disease_protein", "distance", "path"]).to_csv(
        args.out / "network_paths.csv", index=False
    )
    print(ranking.sort_values(["matched_rank", "drug_id"]).head(10).to_string(index=False))


def sorted_ranks(frame, column):
    """Give finite scores ascending ranks using drug ID to break ties."""
    order = frame.loc[frame[column].notna()].sort_values([column, "drug_id"]).index
    return pd.Series(range(1, len(order) + 1), index=order, dtype="Int64").reindex(frame.index)


if __name__ == "__main__":
    main()
