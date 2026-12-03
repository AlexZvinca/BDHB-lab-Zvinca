"""Reproduce the lecture rankings from frozen held-out model scores."""
import argparse
from pathlib import Path

import pandas as pd

from repurposing import DATA, KEY, load_inputs, rank_and_measure, write_rankings


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--out", type=Path, default=Path("outputs/demo02"))
    args = parser.parse_args()
    pairs = load_inputs(args.data).pairs
    heldout = pairs.loc[pairs.split.eq("test")]
    scores = pd.read_csv(args.data / "reference_scores.csv")
    if set(scores.columns) != set(KEY + ["logistic", "without_pathway"]):
        raise ValueError("Reference score columns differ from the demo contract")
    if set(scores[KEY].itertuples(index=False, name=None)) != set(
        heldout[KEY].itertuples(index=False, name=None)
    ):
        raise ValueError("Reference scores must cover exactly the held-out candidate pairs")
    heldout = heldout.merge(scores, on=KEY, validate="one_to_one")
    distance = rank_and_measure(heldout, -heldout.distance, "distance")
    full = rank_and_measure(heldout, heldout.logistic, "logistic")
    ablated = rank_and_measure(heldout, heldout.without_pathway, "without_pathway")
    ranked, _ = write_rankings([distance, full, ablated], args.out)
    first = heldout.disease_id.iloc[0]
    print(f"\n{first} top five by method")
    print(ranked.loc[ranked.disease_id.eq(first) & ranked["rank"].le(5)].to_string(index=False))
    compare = (
        ranked.loc[ranked.disease_id.eq(first) & ranked.status.eq("known")]
        .pivot(index="drug_id", columns="method", values="rank")
    )
    print(f"\n{first} ranks of known associations")
    print(compare.to_string())


if __name__ == "__main__":
    main()
