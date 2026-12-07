# Precomputed robustness results

`pixi run robustness` (scripts/robustness.py) takes 4-5 hours, so it is not part of
`pixi run reproduce`. These three tables are its output from the HPC run
(sbatch scripts/robustness.sbatch; 5 subsamples, 200 permutations, seed 7501).
The report uses results/robustness/ when it exists and these files otherwise.

These tables were regenerated with `PYTHONHASHSEED=0` (set in `pixi.toml`); the
rerun reproduced them exactly.
