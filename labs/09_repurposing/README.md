# Drug Repurposing: From Networks to Predictions

**Big Data in Health & Bioinformatics · Master's practical**

[Lecture slides (PowerPoint)](../../docs/presentations/09_repurposing.pptx) · [Assignment and rubric](assignment.md)

Use the BDHB Codespace environment or install the small dependency set in a local Python 3.11+ environment. Open a terminal in this practical folder. Both demos run offline against bundled or in-code teaching data.

```bash
python demo01_network.py
python demo02_compare_rankings.py
python ex01_network_ranking.py --check-input
python ex02_ml_ranking.py --check-input
```

For a standalone environment, run `python -m pip install -r requirements.txt` before the commands above. On Windows, use an activated Python environment with the same commands.

| File | In the lab |
|---|---|
| `demo01_network.py` | Trace two drugs with the same distance. Enumerate possible target sets at matching degrees and compare both drugs against their own null distributions. |
| `ex01_network_ranking.py` | Complete the graph distance and null calculations on the full teaching graph. |
| `demo02_compare_rankings.py` | Reproduce held-out rankings and compare top-five recovery using frozen scores from the lecture model and its ablated version. |
| `ex02_ml_ranking.py` | Build and evaluate fresh supervised models on the same split. This exercise runs independently of Exercise 1. |

Use the [assignment and rubric](assignment.md) for the assessed tasks. The [data dictionary](data/README.md) defines the inputs, the feature table, and the known/unlabeled distinction. The demos make one hand calculation and one ranking comparison explicit. They leave the Monte Carlo sampling and supervised model fitting to the exercises.

When the exercise TODOs are complete, run:

```bash
python ex01_network_ranking.py --disease D03 --replicates 500 --seed 42
python ex02_ml_ranking.py
```

The `--check-input` commands validate the bundle and exit before the TODOs. Optional `--out` sets the output directory. With the defaults, look for `outputs/ex01/network_ranking.csv`, `outputs/ex01/network_paths.csv`, and `outputs/ex02/{metrics,rankings}.csv`. Demo 2 saves its comparison separately in `outputs/demo02/`.
