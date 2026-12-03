"""Student skeleton for held-out disease ranking and feature ablation."""
import argparse
from pathlib import Path

from repurposing import DATA, FEATURES, K, load_inputs, rank_and_measure, write_rankings


def train_ranker(train_features, proxy_labels):
    """Fit and return a pipeline with scaling and logistic regression."""
    # TODO 1: fit StandardScaler and LogisticRegression(max_iter=1000)
    # as a single pipeline on the given training features and proxy labels.
    raise NotImplementedError("TODO 1: fit a supervised ranking baseline")


def score_heldout(model, heldout_features):
    """Return one score per held-out pair, with larger scores ranking higher."""
    # TODO 2: use the continuous score for proxy label 1, preserving row order.
    # Hard class labels would collapse nearly all candidates into ties.
    raise NotImplementedError("TODO 2: score the held-out candidate pairs")


def compare_rankers(train, heldout):
    """Return three (ranked pairs, per-disease metrics) results."""
    # TODO 3: compare raw distance, a full-feature model, and a fresh model
    # trained without pathway_overlap. Use rank_and_measure() for every run.
    # train.status == "known" gives the proxy labels, with other pairs coded 0.
    # heldout.status is used by the metric helper only. Keep the same rows,
    # training split, candidate IDs, ranking order rules, and k across methods.
    # Use method names 'distance', 'logistic', and 'without_pathway'.
    raise NotImplementedError("TODO 3: compare baseline, full, and ablated rankings")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--out", type=Path, default=Path("outputs/ex02"))
    parser.add_argument("--tracking-dir", type=Path, default=Path("mlruns"))
    parser.add_argument("--check-input", action="store_true")
    args = parser.parse_args()
    pairs = load_inputs(args.data).pairs
    train = pairs.loc[pairs.split.eq("train")]
    heldout = pairs.loc[pairs.split.eq("test")]
    if args.check_input:
        print(f"{train.disease_id.nunique()} training diseases, {len(train)} pairs")
        print(f"{heldout.disease_id.nunique()} held-out diseases, {len(heldout)} pairs")
        print(f"Features: {', '.join(FEATURES)}")
        return
    from tracking import log_comparison

    _, metrics = write_rankings(compare_rankers(train, heldout), args.out)
    log_comparison(metrics, train, heldout, args.out, args.tracking_dir, "exercise02", K)


if __name__ == "__main__":
    main()
