#!/usr/bin/env python3
"""
Add tree-size columns to the Kowhai results CSV (stats_kowhai.csv).

SeDucR's experiments/run_exp_kowhai.py keeps the simulated inputs in its work
folder (./work_kowhai/ by default), as

    kowhai_sptreemultrec_nH<..>_nP<..>_nR1_rB<..>_pC<..>_pJ<..>_rep<..>_d<..>.newick
    kowhai_gtreemultrec_nH<..>_nP<..>_nR1_rB<..>_pC<..>_pJ<..>_rep<..>_d<..>.txt

(one copy per value of d, all identical for a given replicate). For each row of
the CSV, this script finds the files of the matching replicate and adds:

    genetree_leaves    total number of leaves over all gene trees of the replicate
    speciestree_leaves number of leaves of the species tree

If a replicate's files are missing, both columns are left empty for its rows.

Usage:
    python3 add_tree_sizes_kowhai.py --workdir /path/to/work_kowhai \
        --csv stats_kowhai.csv --out stats_kowhai_sizes.csv

No third-party packages are needed.
"""

import argparse
import csv
import glob
import os
import re
import sys

PATTERN = re.compile(
    r"kowhai_gtreemultrec_nH(?P<nh>[^_]+)_nP(?P<np>[^_]+)_nR[^_]+_rB(?P<rb>[^_]+)"
    r"_pC(?P<pc>[^_]+)_pJ(?P<pj>[^_]+)_rep(?P<repl>[^_]+)_d(?P<d>[^_.]+)\.txt$")


def count_leaves(newick):
    """Number of leaves of a Newick tree: commas + 1, ignoring commas inside
    quoted labels ('...' or "...") and comments ([...])."""
    commas = 0
    quote = None
    comment_depth = 0
    for ch in newick:
        if quote:
            if ch == quote:
                quote = None
        elif comment_depth:
            if ch == '[':
                comment_depth += 1
            elif ch == ']':
                comment_depth -= 1
        elif ch in ("'", '"'):
            quote = ch
        elif ch == '[':
            comment_depth = 1
        elif ch == ',':
            commas += 1
    return commas + 1


def read_trees(path):
    """Return the non-empty ';'-terminated Newick strings in a file."""
    with open(path) as f:
        text = f.read()
    return [p.strip() for p in text.replace("\n", " ").split(";") if p.strip()]


def key_of(nh, np_, rb, pc, pj, repl):
    """Numeric key, so that e.g. '1' and '1.0' match."""
    return (int(float(nh)), int(float(np_)), float(rb), float(pc), float(pj), int(float(repl)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workdir", required=True, help="Kowhai work folder of run_exp_kowhai.py (e.g. work_kowhai)")
    ap.add_argument("--csv", required=True, help="input results CSV (e.g. stats_kowhai.csv)")
    ap.add_argument("--out", required=True, help="output CSV with the two extra columns")
    args = ap.parse_args()

    # index the gene tree files: one per replicate is enough
    files = {}
    for path in glob.glob(os.path.join(args.workdir, "kowhai_gtreemultrec_*.txt")):
        m = PATTERN.search(os.path.basename(path))
        if m:
            k = key_of(m["nh"], m["np"], m["rb"], m["pc"], m["pj"], m["repl"])
            files.setdefault(k, path)
    if not files:
        sys.exit(f"No kowhai_gtreemultrec_*.txt files found in {args.workdir}")

    with open(args.csv, newline="") as fin:
        reader = csv.DictReader(fin)
        fields = list(reader.fieldnames) + ["genetree_leaves", "speciestree_leaves"]
        rows = list(reader)

    cache, missing = {}, set()
    for row in rows:
        k = key_of(row["nh"], row["np"], row["rb"], row["pc"], row["pj"], row["repl"])
        if k not in cache:
            gfile = files.get(k)
            sfile = gfile and gfile.replace("kowhai_gtreemultrec_", "kowhai_sptreemultrec_")[:-4] + ".newick"
            if gfile and os.path.exists(sfile):
                g = sum(count_leaves(t) for t in read_trees(gfile))
                s = read_trees(sfile)
                cache[k] = (g, count_leaves(s[0]) if s else "")
            else:
                cache[k] = ("", "")
                missing.add(k)
        row["genetree_leaves"], row["speciestree_leaves"] = cache[k]

    with open(args.out, "w", newline="") as fout:
        writer = csv.DictWriter(fout, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {len(rows)} rows for {len(cache)} replicates to {args.out}")
    if missing:
        print(f"{len(missing)} replicate(s) without input files; their columns are empty:", file=sys.stderr)
        for k in sorted(missing):
            print("  nH=%d nP=%d rB=%g pC=%g pJ=%g rep=%d" % k, file=sys.stderr)


if __name__ == "__main__":
    main()
