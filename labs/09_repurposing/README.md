# Drug Repurposing: From Networks to Predictions

**Big Data in Health & Bioinformatics · Master's practical**

[Lecture slides (PowerPoint)](../../docs/presentations/09_repurposing.pptx) · [Assignment and rubric](assignment.md)

Use the BDHB Codespace environment or install the dependencies in a local Python 3.11+ environment. Run these commands from the repository root. Both demos run offline against bundled or in-code teaching data.

```bash
python labs/09_repurposing/demo01_network.py
python labs/09_repurposing/demo02_compare_rankings.py
python labs/09_repurposing/ex01_network_ranking.py --check-input
python labs/09_repurposing/ex02_ml_ranking.py --check-input
```

For a standalone environment, run `python -m pip install -r labs/09_repurposing/requirements.txt` first. The same Python commands work on Windows in an activated environment.

| File | In the lab |
|---|---|
| `demo01_network.py` | Trace two drugs with the same distance. Enumerate possible target sets at matching degrees and compare both drugs against their own null distributions. |
| `ex01_network_ranking.py` | Complete the graph distance and null calculations on the full teaching graph. |
| `demo02_compare_rankings.py` | Reproduce held-out rankings and compare top-five recovery using frozen scores from the lecture model and its ablated version. |
| `ex02_ml_ranking.py` | Build and evaluate fresh supervised models on the same split and compare their results in MLflow. This exercise runs independently of Exercise 1. |

Use the [assignment and rubric](assignment.md) for the assessed tasks. The [data dictionary](data/README.md) defines the inputs, the feature table, and the known/unlabeled distinction. The demos make one hand calculation and one ranking comparison explicit. They leave the Monte Carlo sampling and supervised model fitting to the exercises.

When the exercise TODOs are complete, run:

```bash
python labs/09_repurposing/ex01_network_ranking.py --disease D03 --replicates 500 --seed 42
python labs/09_repurposing/ex02_ml_ranking.py
```

The `--check-input` commands validate the bundle and exit before the TODOs. Optional `--out` sets the output directory. With the defaults, look for `outputs/ex01/network_ranking.csv`, `outputs/ex01/network_paths.csv`, and `outputs/ex02/{metrics,rankings}.csv`. Demo 2 saves its comparison separately in `outputs/demo02/`.

## Compare the runs in MLflow

Demo 2 tracks the frozen scores. Exercise 2 tracks the results from your own fits. Both write to the local `./mlruns` store under the experiment **BDHB Drug Repurposing** and print their comparison run ID. An optional `--tracking-dir` overrides the store location.

From the same directory where you ran the script, open the UI:

```bash
mlflow ui --backend-store-uri ./mlruns --host 127.0.0.1 --port 5000
```

In Codespaces, open port **5000** from the **Ports** tab. Locally, open [localhost:5000](http://localhost:5000). Find your `exercise02` parent run and compare its three child runs by `macro_recall_at5` and the disease-level metrics. The parent run holds the split manifest and both output CSVs. Keep `mlruns/` local.
