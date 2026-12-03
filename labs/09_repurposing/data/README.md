# Teaching dataset

This bundle is simulated. All identifiers and links are fictional. The design includes nearby distractors, distant known pairs with pathway overlap, degree concentration around a hub, and one disconnected protein pair. The labels model what a catalog happens to list. Features and labels share designed scenario structure, so the results illustrate the protocol and give no estimate of real-world repurposing performance.

| File | Unit and meaning |
|---|---|
| `proteins.csv` | One protein identifier. The graph has 123 nodes. |
| `interactions.csv` | One undirected, unweighted protein interaction per row. |
| `drugs.csv` | 72 drug identifiers with semicolon-separated pathway signatures. |
| `targets.csv` | A drug–target protein membership. Each drug has one to three targets. |
| `diseases.csv` | 12 diseases with pathway signatures and the fixed split. |
| `modules.csv` | A disease–protein membership. Each disease module contains three proteins. |
| `pair_features.csv` | One candidate pair per row. Contains the full 12 × 72 universe and three features detailed below. |
| `associations.csv` | Candidate-pair catalog status, stored separately from features and graph edges. Each disease has three known entries. |
| `reference_scores.csv` | Frozen held-out model scores for Demo 2 only. Exercise 2 reads `pair_features.csv` and `associations.csv` through the course loader. |

**Features.** `distance` is the mean across a drug's targets of each target's shortest unweighted distance to any member of the disease module. Overlap between a target and a disease protein contributes zero. `target_count` is the size of the drug's target set. `pathway_overlap` is Jaccard similarity between two annotation sets, the size of the intersection divided by the size of the union. Pathway terms are independently accessible as annotation inputs and are deliberately informative in the synthetic scenarios. The synthetic annotation design and simulated labels make the result a teaching example. Real annotations can leak label information when sourced from indication records.

**Graph policy.** Drug and disease IDs identify protein sets, so the path traverses the protein interaction graph. The labels and direct drug–disease links never serve as graph edges. Missing graph identifiers are an input error. A candidate with unreachable targets has an undefined network distance. All logged feature rows in this bundle have reachable targets. Two proteins in a separate component are included to make the reachability rule visible. Degree-matched control draws use only reachable non-module proteins. Observed targets remain eligible for draws when they meet those rules. The module stays fixed. Allowing observed target/module overlap while excluding the module from draws defines a baseline of proteins outside the module.

**Split and labels.** `D03`, `D06`, `D09` and `D12` are held out. The same drug IDs can occur in training and testing because the evaluation question is performance for unseen diseases and a fixed drug library. `known` entries are the positive catalog examples. `unlabeled` entries have unknown status and are coded 0 only as a training proxy. Rankings use a fixed, deterministic drug-ID tie break within each disease. Recall@5 divides recovered known entries by the number of known entries for that disease. Macro recall@5 gives each disease equal weight. The model score estimates the proxy label under the teaching setup and should be treated as a ranking score.

**Reproducibility.** `python tools/build_dataset.py` regenerates the core CSVs using seed 31, with no external data. The demo reference scores were produced with scikit-learn 1.5.2 using a training-fitted StandardScaler and LogisticRegression with default L2 regularization and `max_iter=1000`. One fit used all three features and another fit omitted pathway overlap. Preserve these frozen scores to reproduce the lecture. The degree-matched control in Exercise 1 is a simplified, fixed-module teaching variant of the network proximity approach in [Guney et al. (2016)](https://www.nature.com/articles/ncomms10331).
