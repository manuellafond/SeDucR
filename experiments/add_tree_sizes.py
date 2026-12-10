#!/usr/bin/env python3
"""
Add tree-size columns to the WGD results CSV.

For each row of the input CSV (e.g. stats_wgd_all.csv), this script reads the
input files of the corresponding replicate,

    <datadir>/WGD<planted_wgds>Simphy_S1_G100_Duprate-<duprate>/sim_<simid>/all_genetrees_edited.txt
    <datadir>/WGD<planted_wgds>Simphy_S1_G100_Duprate-<duprate>/sim_<simid>/s_tree.newick

(the same paths as in SeDucR's experiments/run_exp.py) and adds two columns:

    genetree_leaves    total number of leaves over all gene trees of the replicate
    speciestree_leaves number of leaves of the species tree

If a replicate's files are missing, both columns are left empty for its rows.

Usage:
    python3 add_tree_sizes.py --data /home/manuel/git/wgddata_full \
        --csv stats_wgd_all.csv --out stats_wgd_all_sizes.csv

No third-party packages are needed.
"""

import argparse
import csv
import os
import sys


def count_leaves(newick):
    """Number of leaves of a Newick tree.

    A rooted tree in Newick format has one more leaf than it has commas, as
    long as commas inside quoted labels ('...' or "...") and inside comments
    ([...]) are ignored, which is what this function does.
    """
    commas = 0
    quote = None      # current quote character, if inside a quoted label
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
    """Return the list of Newick strings in a file (one or more trees, ';'-terminated)."""
    with open(path) as f:
        text = f.read()
    trees = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        # a line may contain several ';'-terminated trees
        for part in line.split(';'):
            part = part.strip()
            if part:
                trees.append(part)
    return trees


def replicate_dir(datadir, wgd, duprate, simid):
    return os.path.join(datadir, f"WGD{wgd}Simphy_S1_G100_Duprate-{duprate}", f"sim_{simid}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True, help="folder containing the WGD<k>Simphy_S1_G100_Duprate-<r> folders")
    ap.add_argument("--csv", required=True, help="input results CSV (e.g. stats_wgd_all.csv)")
    ap.add_argument("--out", required=True, help="output CSV with the two extra columns")
    args = ap.parse_args()

    cache = {}       # (wgd, duprate, simid) -> (genetree_leaves, speciestree_leaves) or None
    missing = set()

    with open(args.csv, newline="") as fin:
        reader = csv.DictReader(fin)
        fields = list(reader.fieldnames) + ["genetree_leaves", "speciestree_leaves"]
        rows = list(reader)

    for row in rows:
        key = (row["planted_wgds"], row["duprate"], row["simid"])
        if key not in cache:
            d = replicate_dir(args.data, *key)
            gfile = os.path.join(d, "all_genetrees_edited.txt")
            sfile = os.path.join(d, "s_tree.newick")
            if os.path.exists(gfile) and os.path.exists(sfile):
                g = sum(count_leaves(t) for t in read_trees(gfile))
                strees = read_trees(sfile)
                s = count_leaves(strees[0]) if strees else ""
                cache[key] = (g, s)
            else:
                cache[key] = ("", "")
                missing.add(d)
        row["genetree_leaves"], row["speciestree_leaves"] = cache[key]

    with open(args.out, "w", newline="") as fout:
        writer = csv.DictWriter(fout, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {len(rows)} rows for {len(cache)} replicates to {args.out}")
    if missing:
        print(f"{len(missing)} replicate folder(s) had missing files; their columns are empty:", file=sys.stderr)
        for d in sorted(missing):
            print("  " + d, file=sys.stderr)


if __name__ == "__main__":
    main()
