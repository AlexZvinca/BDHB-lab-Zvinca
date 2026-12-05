Exercise 1

--disease D03 --replicates 500 --seed 42

For disease D03, I compared drugs R016 and R033. R016 has one target and an observed distance of 1.0, while R033 has two targets and an average distance of 1.5. Initially, R016 ranks second and R033 third.

After degree matching, R033 moves to second place with a Z-score of -3.988, while R016 drops to third with a Z-score of -3.409. This shows that R033's proximity is more unusual compared with proteins of similar connectivity.

For R033, one shortest path is P03_08 → P03_07 → P03_06, connecting a drug target to a disease protein through two edges.

One limitation is that the analysis assumes the protein interaction network is reliable and complete enough. Missing or incorrect connections could change shortest paths and drug rankings. Network proximity alone does not prove that a drug is actually effective.

Exercise 2

MLflow parent run ID: 596c4bd5c45e445886a282a9d95aad38

I trained logistic regression models and compared three drug-ranking methods using four held-out diseases.

The full logistic model achieved the highest macro Recall@5 (0.8333), compared with 0.5000 without pathway information and 0.4167 using network distance alone.

For disease D09, the known association R051 ranked 47th using distance, 3rd using the full model, and 41st without pathway information. The full model recovered all three known associations for D09, while the other methods recovered only two. This suggests that pathway overlap contributed useful information to the ranking.

However, Recall@5 only measures recovery of associations already labeled as known in the dataset. Unlabeled drugs may still be useful candidates. Further investigation would require independent biological evidence from experiments.