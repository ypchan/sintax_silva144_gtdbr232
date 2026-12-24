#!/usr/bin/env python3
"""Recompute ties at the longest eligible contig from inputs/ and verify the frozen TSV."""

import argparse
import csv
import hashlib
import sys
from collections import Counter
from pathlib import Path

from build_longest import EXCLUDED, check, copies, fasta
from build_sintax import EXCLUDED_SSU

COLUMNS = [
    "uid",
    "previous_id",
    "ssu_bp",
    "sha256",
    "eligible_copies",
    "max_contig_bp",
    "lineages_at_max_length",
]


def tied_groups(rows):
    best = {}
    counts = Counter()
    for row in rows:
        key = row["uid"]
        counts[key] += 1
        length = int(row["contig_bp"])
        if key not in best or length > best[key][0]:
            best[key] = (length, row["id"], {row["tax_gtdb"]})
        elif length == best[key][0]:
            best[key][2].add(row["tax_gtdb"])
    return {
        uid: (rid, counts[uid], bp, len(labels))
        for uid, (bp, rid, labels) in best.items()
        if len(labels) > 1
    }


def audit(folder):
    groups = tied_groups(copies(folder))
    rows = []
    for uid, seq in fasta(folder / "unique.fa"):
        if uid in groups:
            previous, count, bp, n = groups[uid]
            values = (
                uid,
                previous,
                len(seq),
                hashlib.sha256(seq.encode()).hexdigest(),
                count,
                bp,
                n,
            )
            rows.append(dict(zip(COLUMNS, map(str, values))))
    path = Path(__file__).resolve().parents[1] / "data/excluded_ssu.tsv"
    with path.open() as f:
        check(
            rows == list(csv.DictReader(f, delimiter="\t")),
            "Exclusions differ from the frozen table",
        )
    check(
        groups.keys() == EXCLUDED.keys()
        and {r["uid"]: r["sha256"] for r in rows} == EXCLUDED
        and set(EXCLUDED.values()) == EXCLUDED_SSU
        and sum(int(r["eligible_copies"]) for r in rows) == 95,
        "Exclusion list mismatch",
    )
    print(f"Verified {len(rows)} ties and 95 eligible copies", file=sys.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, epilog="Example: python3 scripts/audit_exclusions.py"
    )
    parser.add_argument("--inputs", type=Path, default=Path("inputs"))
    audit(parser.parse_args().inputs)
