# Invariant measures of full-line TASEP with a particle sink at the origin

Zenodo: [doi:10.5281/zenodo.24912813](https://doi.org/10.5281/zenodo.24912813) (all versions).

Yitzchak Shmalo

`main.tex` and [`main.pdf`](main.pdf) are the paper. `code/` and `data/` hold the numerical checks of Section 10.

- `code/sample_stationary.cpp`: coupling-from-the-past sampler of the finite open chain (compile with `g++ -O3 -std=c++17`). Its samples are `data/phase_samples.csv` and `data/weak_phase_samples.csv`; `python3 code/summarize_phases.py [weak]` writes `data/phase_summary.tsv` and `data/weak_phase_summary.tsv`. `code/summarize_stationary.py` summarizes `data/stationary_samples.csv`.
- `code/check_hierarchy.py`, `code/check_discrepancies.py`, `code/check_reservoir_currents.py`, `code/perturb.py`: exact finite-chain and transition checks; outputs in `data/*_checks.txt`.
- `code/capacity.py` checks the local current certificate `data/capacity11.json` behind the enclosure of the capacity C at kappa = 1 (smaller windows: `capacity7.json`, `capacity9.json`).
- `code/series.py` and `data/series.csv`: exact finite-chain dilute series.
- `code/coupling.cpp` and `data/coupling.csv`, `data/large*.csv`: long graphical simulations.
- `code/weak_sink_uniformized.c` (arguments `L alpha exit kappa T`): uniformized simulation of the chain on [-L, L]; `data/weak_sink_uniformized_exit025.txt` is the run with `L = 64`, `alpha = 0.2`, exit rate 0.25, `kappa = 0.1`, `T = 2e6` (currents on the first line, then the density profile).
- `code/sample_stationary_exit025_1024.cpp` is the same sampler restricted to kappa = 0.1, n = 129, alpha = 0.2, exit rate 0.25, with 1,024 samples (seed 9131777); its samples are `data/weak_phase_samples_exit025_1024.csv`.
- `python3 code/capacity.py data/capacity11.json` prints the two endpoints of the enclosure (C-bounds), 7274873/67108864 and 8043727/67108864.
