# Assignment · Prioritizing drug–disease pairs

Work with the simulated graph and the fixed split described in the [data dictionary](data/README.md). Run each demo before attempting its corresponding exercise.

## Exercise 1 · Does the network ranking survive degree matching?

Complete the three TODOs in `ex01_network_ranking.py`. Use the supplied nearest-module distance dictionary. Average that distance across all targets of a drug. Preserve an exact target/module overlap as distance zero. Mark a candidate with any unreachable target as unscorable and explain the choice.

For each null draw, preserve the number of targets at each exact protein degree. Sample distinct proteins within each draw. Distinct draws may reuse proteins. The supplied pools contain reachable proteins outside the disease module. Compute the mean null distance and the standardized score `z = (d − μ) / σ`, using the population standard deviation of the simulated null. A lower z means the observed network distance is unusually small for that candidate's baseline. The driver reports insufficient pools, and your calculation should leave the z-score unavailable for a constant null.

Run for `D03` and compare two candidates with valid scores whose ordering changes between raw distance and adjusted score. Use the ranking table to report their target counts, distances, null means, z-scores, and ranks. Use the path table to explain one candidate's graph connection. State one graph or annotation assumption that could affect your interpretation.

## Exercise 2 · Does a supervised model recover more known associations?

Complete the three TODOs in `ex02_ml_ranking.py`. Keep the fixed disease split. Fit a StandardScaler and logistic regression in a single pipeline on the training rows. Use known associations as label 1 and unlabeled pairs as the label 0 training proxy. Score the held-out candidates with the model's continuous positive-class score.

Compare three rankings on the exact same 72 candidates per held-out disease:

- Raw proximity (smaller distances rank higher).
- Logistic regression with distance, target count, and pathway overlap.
- A fresh logistic regression fit with distance and target count only.

Report the number of known associations recovered in the top five for each disease and the mean of per-disease recall@5. Pick one candidate for `D06`, `D09` or `D12` whose rank changes appreciably and explain the shift using its features and the ablation result. Report what recall@5 says about this known-association catalog and what additional evidence could justify following up a candidate. The scripts use the prepared features and remain independent of your Exercise 1 output.

Open the **BDHB Drug Repurposing** experiment in MLflow and compare the three methods under your `exercise02` run. Record the parent run ID, the three macro recall@5 values, and one held-out disease where removing pathway overlap changes recovery. Use the disease-level metrics to support that comparison. The [lab README](README.md#compare-the-runs-in-mlflow) shows how to open the local UI.

## Submission

Submit the two completed Python scripts and one short Markdown report with the comparison tables and your interpretation. Include the disease, replicate count, and seed for Exercise 1 and the MLflow run ID for Exercise 2. Keep the generated outputs and MLflow store local.

| Criterion | Points |
|---|---:|
| Mean nearest-module distance, including zero and unreachable handling | 2 |
| Degree-matched sampling and valid null summary | 2 |
| Analysis of a rank change using the path and null evidence | 1 |
| Training-only preprocessing and valid full and ablated rankings | 2 |
| Fair held-out comparison and correct per-disease and macro recall@5 backed by the MLflow runs | 2 |
| Interpretation of the ablation and a concrete biological follow-up | 1 |
