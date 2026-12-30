"""Summarize serial rim comparisons using only Python's standard library."""
import csv
import statistics
import sys
from collections import defaultdict
from pathlib import Path


def load(path):
    groups = defaultdict(list)
    with path.open(encoding="utf-8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key = row["case"], row["mode"], row["radius"]
            groups[key].append(row)
    if len(groups) != 24:
        raise ValueError(f"{path}: expected six bodies, two operations and two sizes")
    times = {}
    for key, rows in groups.items():
        if [r["rep"] for r in rows] != ["0", "1", "2", "3"]:
            raise ValueError(f"{path}: incomplete repeats for {key}")
        if len({r["status"] for r in rows}) != 1:
            raise ValueError(f"{path}: inconsistent outcomes for {key}")
        if rows[0]["status"] != "ok":
            times[key] = rows[0]["status"]
            continue
        if any(r["ids_ok"] != "true" or r["stable"] != "true" for r in rows):
            raise ValueError(f"{path}: inconsistent history for {key}")
        times[key] = statistics.median(float(r["total_ms"]) for r in rows[1:])
    return times


def cell(value):
    return f"{value:.2f}" if isinstance(value, float) else value


if __name__ == "__main__":
    files = [Path(p) for p in sys.argv[1:]]
    if not files:
        raise SystemExit("Pass one or more result TSV files")
    tables = [load(p) for p in files]
    if any(t.keys() != tables[0].keys() for t in tables):
        raise ValueError("Different selections")
    print("| Case | Operation | mm | " + " | ".join(p.stem for p in files) + " |")
    print("|---|---|---:|" + "---:|" * len(tables))
    for key in tables[0]:
        print("| " + " | ".join([*key, *(cell(t[key]) for t in tables)]) + " |")
