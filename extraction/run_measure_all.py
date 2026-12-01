#!/usr/bin/env python3
"""
Run measure.py on every capture batch and write one raw per-frond table.

WHAT IT DOES
    For each batch in MASTER/batch_registry.csv, runs measure.py on that batch's
    capture folder with the batch's original settings, drops the fronds listed in
    MASTER/exclusions.csv, and stacks everything into MASTER/fronds_raw.csv.
    The capture folders are only read, never written to.

OUTPUTS (in MASTER)
    fronds_raw.csv                      raw measurements, one row per frond (input to R 01)
    remeasure/raw/measurements_<b>.csv  per-batch measure.py output (before exclusions)
    remeasure/overlays/<b>/             overlay PNGs, with --overlay

INPUTS (in MASTER)
    batch_registry.csv   batch, output_folder (relative to MASTER's parent), measure_args
    exclusions.csv       batch, filename, frond, reason

USAGE
    python extraction/run_measure_all.py "C:/.../ImageJ_Analysis/MASTER"
    python extraction/run_measure_all.py MASTER --batches wed r     # re-measure some batches only
    python extraction/run_measure_all.py MASTER --overlay           # also draw overlays (slower)
    python extraction/run_measure_all.py MASTER --no-measure        # restack from last raw results

Hand corrections are not applied here: they go in MASTER/manual_edits.csv and are
applied in R (analysis/_traits.R) so they carry through to every index.
"""
import argparse, csv, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))


def read_csv(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("master", help="MASTER folder (holds batch_registry.csv and exclusions.csv)")
    ap.add_argument("--batches", nargs="*", help="batch ids to re-measure (default: all)")
    ap.add_argument("--overlay", action="store_true", help="also draw overlay PNGs")
    ap.add_argument("--no-measure", action="store_true", help="restack from the last raw results")
    args = ap.parse_args()

    master = os.path.abspath(args.master)
    root = os.path.dirname(master)                     # capture folders are relative to this
    out_dir = os.path.join(master, "remeasure")
    registry = read_csv(os.path.join(master, "batch_registry.csv"))
    ids = [b["batch"] for b in registry]
    todo = set() if args.no_measure else (set(args.batches) if args.batches else set(ids))
    if todo - set(ids):
        sys.exit(f"Unknown batch id(s): {', '.join(sorted(todo - set(ids)))}")
    excl = {(e["batch"], e["filename"], e["frond"]) for e in read_csv(os.path.join(master, "exclusions.csv"))}

    stacked, cols = [], None
    for b in registry:
        bid = b["batch"]
        raw_path = os.path.join(out_dir, "raw", f"measurements_{bid}.csv")
        if bid in todo:
            folder = os.path.join(root, *b["output_folder"].split("/"))
            if not os.path.isdir(folder):
                sys.exit(f"[{bid}] capture folder not found: {folder}")
            cmd = [sys.executable, os.path.join(HERE, "measure.py"), folder, "--out", raw_path]
            cmd += b["measure_args"].split()
            if args.overlay:
                cmd += ["--overlay", "--overlay-dir", os.path.join(out_dir, "overlays", bid)]
            print(f"=== [{bid}] {b['output_folder']} {b['measure_args']}".rstrip(), flush=True)
            res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode != 0:
                print(res.stdout[-2000:], res.stderr[-2000:])
                sys.exit(f"[{bid}] measure.py failed")
            for line in res.stdout.splitlines():
                if any(k in line for k in ("MISSING", "NO THRESHOLD", "EMPTY", "WARNING")):
                    print("   ", line.strip())
        elif not os.path.exists(raw_path):
            sys.exit(f"[{bid}] no raw results yet; re-measure it (drop --no-measure or add it to --batches)")

        rows = read_csv(raw_path)
        cols = cols or (["batch"] + [c for c in rows[0].keys() if c != "batch"])
        kept = [dict(r, batch=bid) for r in rows if (bid, r["filename"], r["frond"]) not in excl]
        stacked += kept
        print(f"[{bid}] {len(rows)} fronds measured, {len(rows) - len(kept)} excluded, {len(kept)} kept")

    out_path = os.path.join(master, "fronds_raw.csv")
    with open(out_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader(); w.writerows(stacked)
    n_tip = sum(r["main_axis_direction"] == "tip_first" for r in stacked)
    print(f"\nWrote {out_path}: {len(stacked)} fronds, {len({r['filename'] for r in stacked})} specimens "
          f"({n_tip} main axes traced tip-first; base-referenced columns already corrected).")
    print("Next: run analysis/01_build_dataset.R")


if __name__ == "__main__":
    main()
