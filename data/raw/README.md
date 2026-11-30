# Raw data

Downloaded by `pixi run download` and `pixi run fetch-agp`; never edited, made
read-only, and not stored in Git.

| Path | Source | How it is checked |
| --- | --- | --- |
| `agp/agp_16s.biom` | redbiom, context `Deblur_2021.09-Illumina-16S-V4-150nt-ac8c0b`, IDs in `metadata/agp_cohort_ids.txt` | md5 of the table's data (sample IDs, ASV IDs, counts) in `metadata/agp_biom_data.md5`, because the file embeds its creation date |
| `agp/agp_metadata.tsv` | same | columns and rows sorted after fetching, then md5 in `metadata/agp_checksums.md5` |
| `agp/*.ambiguities` | same | md5 in `metadata/agp_checksums.md5` |
| `reference/gg2-2024.09-v4-classifier.qza` | data.qiime2.org (Greengenes2 2024.09, sklearn 1.4.2) | md5 in `metadata/sources.tsv` |

American Gut data are de-identified and in the public domain (McDonald et al. 2018).
