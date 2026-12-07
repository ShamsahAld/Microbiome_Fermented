# metadata

Small text files that describe and check the data. They are committed to Git;
the data themselves are not.

- `agp_cohort_ids.txt`: the 9,010 American Gut sample IDs in the cohort
  (written by `scripts/select_samples.py`, read by `scripts/fetch_agp.sh`).
- `agp_checksums.md5`: md5 of the downloaded metadata table (columns and rows
  sorted by `scripts/normalize_metadata.py`) and of the two redbiom ambiguity files.
- `agp_biom_data.md5`: md5 of the 16S table's data only, checked by
  `scripts/check_biom.py`, because the biom file also stores its creation date.
- `sources.tsv`: reference files downloaded by `scripts/download.sh`
  (name, URL, md5, how to unpack, destination). Currently the Greengenes2 V4 classifier.
