"""Independent stationary replicates at three right-boundary exit rates."""
import collections
import csv
import statistics
import sys
from pathlib import Path

root=Path(__file__).resolve().parents[1]
if sys.argv[1:] not in ([], ["weak"]):
    raise SystemExit("usage: summarize_phases.py [weak]")
prefix = "weak_phase" if sys.argv[1:] else "phase"
groups=collections.defaultdict(list)
with (root / "data" / (prefix + "_samples.csv")).open() as f:
    for row in csv.DictReader(f):
        groups[int(row["n"]),float(row["alpha"]),float(row["exit_rate"])].append(row)
with (root / "data" / (prefix + "_summary.tsv")).open("w") as f:
    columns=("left_density","right_density","left_current","right_current")
    print("n","alpha","exit_rate","reps",*(s for c in columns for s in (c,"se_"+c)),"max_blocks",sep="\t",file=f)
    for key,rows in sorted(groups.items()):
        values=[]
        for c in columns:
            data=[float(r[c]) for r in rows]
            values.extend([f"{statistics.mean(data):.5f}",f"{statistics.stdev(data)/len(data)**.5:.5f}"])
        print(*key,len(rows),*values,max(int(r["blocks"]) for r in rows),sep="\t",file=f)
