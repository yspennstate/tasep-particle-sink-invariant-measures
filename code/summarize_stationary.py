"""Summarize independent coupling-from-the-past replicates by open-chain setting."""
import csv
import statistics
from collections import defaultdict
from pathlib import Path

root = Path(__file__).resolve().parents[1]
groups = defaultdict(list)
with (root / "data/stationary_samples.csv").open() as src:
    for row in csv.DictReader(src):
        groups[(int(row["n"]),float(row["alpha"]),float(row["kappa"]))].append(row)

with (root / "data/stationary_summary.csv").open("w") as dest:
    writer = csv.writer(dest)
    writer.writerow(["n","alpha","kappa","replicates","mean_right_density","mean_right_current",
                     "f_density_minus_current","se_difference","mean_left_current","se_left_current",
                     "max_replay_blocks"])
    for (n,alpha,kappa),rows in sorted(groups.items()):
        obs = [(float(row["right_density"]),float(row["right_current"])) for row in rows]
        density = statistics.mean(r for r,j in obs)
        current = statistics.mean(j for r,j in obs)
        influence = [(1-2*density)*r-j for r,j in obs]
        left = [float(row["left_current"]) for row in rows]
        writer.writerow([n,alpha,kappa,len(rows),round(density,7),round(current,7),
                         round(density*(1-density)-current,7),
                         round(statistics.stdev(influence)/len(rows)**.5,7),
                         round(statistics.mean(left),7),round(statistics.stdev(left)/len(rows)**.5,7),
                         max(int(row["blocks"]) for row in rows)])
