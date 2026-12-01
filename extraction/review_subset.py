#!/usr/bin/env python3
"""
Re-review (re-threshold) a list of fronds across batches, one window per batch.

    python review_subset.py <MASTER folder> <list.csv>

list.csv needs batch, filename and frond columns.
If it has a 'stipe_missing_from_mask' column with any 'yes' values, only those rows are used;
otherwise every row is. Each frond's sliders start at its current saved threshold, and the
new values replace the old ones in that batch's thresholds.csv (other fronds untouched).

Afterwards re-measure just the touched batches; the script prints the command.
"""
import os, sys, csv
from review import review_folder

def read_csv(p):
    with open(p, newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def main():
    if len(sys.argv) < 3:
        sys.exit("Usage: python review_subset.py <MASTER folder> <list.csv>")
    master, lst = sys.argv[1], sys.argv[2]
    root = os.path.dirname(os.path.abspath(master))
    reg = {b["batch"]: os.path.join(root, *b["output_folder"].split("/"))
           for b in read_csv(os.path.join(master, "batch_registry.csv"))}
    rows = read_csv(lst)
    col = next((c for c in rows[0] if c.lower().startswith("stipe_missing")), None) if rows else None
    if col and any(r[col].strip().lower() in ("yes", "y") for r in rows):
        rows = [r for r in rows if r[col].strip().lower() in ("yes", "y")]
    by_batch = {}
    for r in rows:
        stem = os.path.splitext(r["filename"])[0]
        by_batch.setdefault(r["batch"], set()).add((stem, str(int(float(r["frond"])))))
    print(f"{len(rows)} fronds in {len(by_batch)} batches: {', '.join(sorted(by_batch))}")
    for i, (b, only) in enumerate(sorted(by_batch.items()), 1):
        if b not in reg:
            print(f"  [{b}] not in batch_registry.csv, skipped"); continue
        review_folder(reg[b], only=only, label=f"batch {b} ({i}/{len(by_batch)}) ")
    print("\nDone. Re-measure the touched batches with:")
    print(f'  python extraction\\run_measure_all.py "{master}" --batches {" ".join(sorted(by_batch))} --overlay')

if __name__ == "__main__":
    main()
