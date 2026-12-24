#!/usr/bin/env python3
"""Join GTDB R232 taxonomy and all SSU copies to create the original 201031 groups."""

import argparse
import csv
import gzip
import json
import re
import sys
import tempfile
from collections import Counter
from pathlib import Path

from build_longest import NAME, check, sha
from build_sintax import DNA, SHA, fasta

TEMPLATE_SHA = "b1e7c1b46ab3e2e14bfcff37b5660dad80c9e7d5640199bc25c292ffe5ab96e5"
FROZEN = {
    "unique.fa": "e9f0988b60b8bbbe2e7f8420e9f3b06e8bfa655a8f69f8a7aaf2910f3a143c57",
    "copies.tsv": "e23de7fe89603b82b2962def8c3bf9a958c1e3bad25c7a75aac19eb078690192",
}
MINIMUM = {"Archaea": 900, "Bacteria": 1200}


def verified(path):
    check(sha(path) == SHA[path.name], f"R232 input checksum mismatch: {path}")
    return path


def taxonomy(raw):
    db = {}
    for filename, domain, n in [
        ("ar53_taxonomy_r232.tsv.gz", "Archaea", 22343),
        ("bac120_taxonomy_r232.tsv.gz", "Bacteria", 878998),
    ]:
        start = len(db)
        with gzip.open(verified(raw / filename), "rt") as f:
            for line in f:
                genome, tax = line.rstrip("\r\n").split("\t")
                parts = tax.split(";")
                check(genome not in db and parts[0] == "d__" + domain and len(parts) == 7, genome)
                db[genome] = tax
        check(len(db) - start == n, filename)
    return db


def parse(title, seq, db):
    genome, locus = title.split(None, 1)[0].split("~", 1)
    if genome.startswith("GC"):
        genome = ("RS_" if genome.startswith("GCF_") else "GB_") + genome
    attrs = dict(re.findall(r"\[([a-zA-Z_]+)=([^\]]+)\]", title))
    bp = int(attrs["contig_len"])
    tax = db[genome]
    domain = tax.partition(";")[0][3:]
    if bp <= 10000 or len(seq) < MINIMUM[domain]:
        return None
    location = attrs["location"]
    check(
        tax in title and DNA.fullmatch(seq) and bp >= len(seq) and locus and location,
        f"Invalid SSU header: {title[:140]}",
    )
    return genome, locus, location, bp, tax, domain


def prepare(raw, dest):
    if dest.exists():
        for f, h in FROZEN.items():
            check(sha(dest / f) == h, f"Existing file mismatch: {dest / f}")
        check(
            json.loads((dest / "inputs.json").read_text())["sha256"] == FROZEN,
            "Unexpected inputs.json",
        )
        print("Verified existing inputs", file=sys.stderr)
        return
    db = taxonomy(raw)
    source = verified(raw / "ssu_all_r232.fna.gz")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "inputs"
        stage.mkdir()
        keys = {}
        genomes = set()
        counts = Counter()
        n = 0
        with (
            (stage / "unique.fa").open("w") as f,
            (stage / "copies.tsv").open("w", newline="") as table,
        ):
            writer = csv.writer(table, delimiter="\t", lineterminator="\n")
            writer.writerow(
                [
                    "id",
                    "uid",
                    "genome",
                    "locus",
                    "location",
                    "contig_bp",
                    "ssu_bp",
                    "tax_gtdb",
                    "row",
                ]
            )
            for n, (title, seq) in enumerate(fasta(source), 1):
                record = parse(title, seq, db)
                if record is None:
                    continue
                genome, locus, location, bp, tax, domain = record
                if seq not in keys:
                    keys[seq] = f"U{len(keys) + 1:07d}"
                    f.write(f">{keys[seq]}\n{seq}\n")
                writer.writerow(
                    [f"R{n:07d}", keys[seq], genome, locus, location, bp, len(seq), tax, n]
                )
                counts[domain] += 1
                genomes.add(genome)
        check(
            n == 1133006
            and counts == {"Archaea": 8327, "Bacteria": 665828}
            and len(genomes) == 217640
            and len(keys) == 201031,
            "Unexpected GTDB counts",
        )
        check(
            {k: sha(stage / k) for k in FROZEN} == FROZEN,
            "Generated copy or sequence order differs",
        )
        summary = {
            "name": NAME,
            "release": "R232",
            "records": n,
            "eligible": counts,
            "genomes": len(genomes),
            "unique": len(keys),
            "contig_gt": 10000,
            "min_ssu": MINIMUM,
            "arb_template": TEMPLATE_SHA,
            "raw_sha256": {
                k: SHA[k]
                for k in [source.name, "ar53_taxonomy_r232.tsv.gz", "bac120_taxonomy_r232.tsv.gz"]
            },
            "sha256": FROZEN,
        }
        (stage / "inputs.json").write_text(json.dumps(summary, indent=2) + "\n")
        check(not dest.exists(), f"Directory appeared: {dest}")
        stage.rename(dest)
    print(f"Verified {n:,} raw copies and {len(keys):,} groups before exclusions", file=sys.stderr)


if __name__ == "__main__":
    p = argparse.ArgumentParser(
        description=__doc__, epilog="Example: python3 scripts/prepare_gtdb.py --raw raw"
    )
    p.add_argument("--raw", type=Path, default=Path("raw"))
    args = p.parse_args()
    try:
        prepare(args.raw, Path("inputs"))
    except (OSError, KeyError, ValueError) as exc:
        sys.exit(f"ERROR: {exc}")
