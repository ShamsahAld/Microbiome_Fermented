# Decisions

- AGP cohort: stool samples only (`sample_type == "Stool"`).
- Consumers = fermented_plant_frequency "Daily" or "Regularly (3-5 times/week)"; non-consumers = "Never". Middle categories dropped for a clear contrast.
- Samples with < 1,000 reads dropped.
- One sample per person (`host_subject_id`), keeping the one with the most reads, to avoid non-independent samples.
- Result: 2,368 consumers, 6,642 non-consumers.
- AGP only records fermented *plant* intake; dairy ferments (kefir, laban) are not captured here.
- ASVs kept if present in >= 1% of cohort samples: 1,940 of 301,708 ASVs, retaining 96.4% of reads.
- Taxonomy: QIIME 2 2024.10 (Singularity image quay.io/qiime2/amplicon:2024.10), classify-sklearn with the Greengenes2 2024.09 V4 (515F/806R) classifier (SHA256 6cafb03b…). 1,591 of 1,940 ASVs (82%) assigned to genus.
- ASVs without a genus labelled by their deepest known rank (e.g. Lachnospiraceae_unclassified) instead of being dropped.
- Genera kept if present in >= 10% of samples: 239 of 505 genera, retaining 96.1% of reads.
- Robustness (200 permutations; observed difference tested against each of 5 non-consumer subsets):
  - Modularity lower in consumers (0.603 vs 0.674–0.703): p ≤ 0.01 for all 5 subsets. Main finding.
  - Fewer negative edges in consumers (7 vs 9–15): p ≤ 0.02 in 4 of 5 subsets. Supporting finding.
  - Total edges: significant for 2 of 5 subsets only; not reported as a group difference.
  - Clustering, connected genera, largest cluster: not significant.
- Network comparison: 132 shared edges (Jaccard 0.61), all with the same sign; hub degree rho = 0.88; module ARI = 0.60. Differential edges (27 consumer-only, 59 non-consumer-only) reflect differences in correlation strength around the |r| = 0.3 threshold and are reported descriptively, not as tested findings.
- Graphlets (2-4 nodes, 15 orbits): GDV per genus and GDV similarity (Milenkovic & Przulj 2008) between networks. Median similarity 0.85 (shared core). Lowest similarity: the Peptoniphilaceae-type anaerobe cluster (Fenollaria, Finegoldia, Peptoniphilus_A, Anaerococcus, Ezakiella), more connected in non-consumers; Lachnospiraceae_unclassified and Brotaphodocola more connected in consumers. Consistent with the differential-edge analysis. Graphlet counts reported descriptively (no test).
- Graphlets recomputed on positive edges only (postdoc advice: graphlet methods assume unsigned graphs; positive and negative interactions should be analysed separately). Negative networks (7 and 15 edges) are too small for graphlets.
- Platforms: linux-64 (HPC, GitHub) and macOS (osx-arm64, osx-64; FastSpar and QIIME 2 run via Docker). win-64 removed because the pipeline uses bash scripts.

- Python hash randomisation made Louvain modules vary between runs despite a fixed seed; fixed with PYTHONHASHSEED=0 in pixi.toml, and robustness was rerun with it (reports/precomputed).
