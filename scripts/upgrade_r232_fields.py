#!/usr/bin/env python3
"""Upgrade the verified 201010-sequence R232 ARB in the current server directory.

Reads no_ties_201010/verified.json, longest_contig/representatives.tsv under
that directory and its original *.arb (or a checksum-identical top-level file).
Writes a separate *_fields_v2.arb in the current directory. No realignment.
Local ARB_* accession version 1 uses 1..ssu_bp, separate from gtdb_location.
Example: python3 scripts/upgrade_r232_fields.py -t 2
"""

import argparse
import csv
import fcntl
import json
import os
import resource
import shutil
import sys
import tempfile
import time
import zlib
from collections import Counter
from contextlib import ExitStack
from pathlib import Path

import build_longest as b
from build_longest import check, note

BASE = "no_ties_201010"
SOURCE = b.NAME + ".arb"
TARGET = b.NAME + "_fields_v2.arb"
DOMAINS = {"d__Archaea": 5577, "d__Bacteria": 195433}
SELECTED = {"R1055011", "R0973659", "R0657924", "R0712006"}
COLUMNS = (
    "name",
    "acc",
    "full_name",
    "tax_gtdb",
    "gtdb_genome",
    "gtdb_locus",
    "gtdb_location",
    "contig_bp",
    "ssu_bp",
    "version",
    "start",
    "stop",
)


class CheckedSina:
    """Audit logs for fresh, single-use SINA steps before consuming their outputs."""

    def __init__(self, runner):
        self.runner = runner

    def run(self, detail: Path, *args):
        check(not detail.exists(), f"Unexpected log: {detail}")
        self.runner.run(detail, *args)
        with detail.open("rb") as f:
            for line in f:
                if b"loadKey failed" in line:
                    example = line.split(b"loadKey failed", 1)[1][:160].decode(errors="replace")
                    raise ValueError(
                        f"{detail.parent.name}/{detail.name}: loadKey failed{example.strip()}"
                    )


def inputs(root: Path):
    base = root / BASE
    manifest = json.loads((base / "verified.json").read_text())
    check(
        manifest["records"] == b.N
        and manifest["source_copies"] == 674060
        and manifest["columns"] == b.WIDTH
        and set(manifest["excluded_ssus"]) == set(b.EXCLUDED)
        and manifest["selection"]["multiple_lineages_at_max_length"] == 0
        and manifest["selection"]["sha256"]["representatives.tsv"] == b.REP_SHA,
        "Expected the no-ties R232 build with 201010 records",
    )
    table = base / "longest_contig/representatives.tsv"
    check(b.sha(table) == b.REP_SHA, "Wrong representatives.tsv")
    source = base / SOURCE
    if not source.is_file():
        source = root / SOURCE
    check(
        source.is_file() and b.sha(source) == manifest["sha256"],
        "Original ARB checksum mismatch",
    )
    return source, table, manifest["sha256"]


def selected_rows(table: Path, probe: bool) -> dict:
    """Choose examples by ID, including both domains and a resolved conflict."""
    counts = Counter()
    result = {}
    ids, uids = set(), set()
    conflict = False
    with table.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            name, uid = row["id"], row["uid"]
            domain = row["tax_gtdb"].split(";", 1)[0]
            check(
                name not in ids
                and uid not in uids
                and uid not in b.EXCLUDED
                and row["lineages_at_max_length"] == "1",
                f"Invalid representative {name}",
            )
            ids.add(name)
            uids.add(uid)
            counts[domain] += 1
            multi = int(row["lineages_per_sequence"]) > 1
            if not probe or name in SELECTED or counts[domain] <= 4 or (multi and not conflict):
                result[name] = row
            conflict |= multi
    check(
        counts == DOMAINS and len(ids) == b.N and conflict,
        "Wrong representative population",
    )
    return result


def read_old(sina, original: Path, folder: Path, rows: dict, probe: bool):
    """Read a private ARB copy. Join both exports by name, never by file order."""
    folder.mkdir()
    option = []
    if probe:
        ids = folder / "names.txt"
        ids.write_text("".join(k + "\n" for k in rows))
        option = ["--select-file", ids]
    aligned = folder / "old.fa.gz"
    metadata = folder / "old.csv"
    sina.run(
        folder / "export.log",
        "--prealigned",
        "-i",
        original,
        "-o",
        aligned,
        "-o",
        metadata,
        "--fields",
        "full_name,acc",
        "--fasta-write-dna",
        *option,
    )
    with metadata.open(encoding="utf-8-sig", newline="") as f:
        for item in csv.DictReader(f):
            k = item["name"]
            check(
                k in rows
                and "acc" not in rows[k]
                and (item.get("acc") or "").startswith("ARB_")
                and item.get("full_name") == rows[k]["tax_gtdb"],
                f"Original metadata mismatch: {k}",
            )
            rows[k]["acc"] = item["acc"]
    check(all("acc" in r for r in rows.values()), "Missing original metadata")
    packed = {}
    sample, queries = {}, {}
    for k, seq in b.fasta(aligned):
        check(k in rows, f"Unexpected source ID {k}")
        row = rows[k]
        uid = row["uid"]
        dna = seq.replace("-", "")
        check(
            uid not in packed and len(seq) == b.WIDTH and len(dna) == int(row["ssu_bp"]),
            f"Unexpected alignment for {k}",
        )
        packed[uid] = zlib.compress(seq.encode(), 1)
        domain = row["tax_gtdb"].split(";", 1)[0]
        if domain not in sample:
            sample[domain] = uid
            queries[uid] = dna
    check(
        len(packed) == len(rows) and sample.keys() == DOMAINS.keys(),
        "Incomplete old alignment export",
    )
    return packed, sample, queries


def convert(sina, original, table, folder, probe):
    rows = selected_rows(table, probe)
    note("PROBE" if probe else "EXPORT", f"Reading {len(rows):,} prealigned records")
    packed, sample, queries = read_old(sina, original, folder, rows, probe)
    db, key, count = b.build(sina, folder, rows.values(), packed, b.FIELD_MODE, report=not probe)
    check(count == len(rows) and key == "tax_gtdb", "Incomplete conversion")
    note(
        "CHECK",
        f"Verified {count:,} IDs, alignments, accessions and all metadata fields",
    )
    if not probe:
        del rows, packed
        b.search_queries(sina, folder, db, sample, queries, ["tax_gtdb", "full_name"])
        note("SEARCH", "Both LCA fields agreed in both domains. No loadKey failures.")
    return db


def upgrade(root: Path, threads: int, probe_only: bool):
    source, table, digest = inputs(root)
    base = root / BASE
    target = root / TARGET
    report = base / "fields_v2_verified.json"
    if not probe_only and (os.path.lexists(target) or os.path.lexists(report)):
        check(
            target.is_file() and report.is_file(),
            "Incomplete prior publication. Inspect output and report.",
        )
        old = json.loads(report.read_text())
        check(
            old["source_sha256"] == digest
            and old["sha256"] == b.sha(target)
            and old["records"] == b.N
            and old["columns"] == list(COLUMNS)
            and old["selection"] == b.REP_SHA
            and old["mode"] == b.FIELD_MODE
            and old.get("loadkey_failures") == 0,
            "Existing output differs",
        )
        note("DONE", f"Already verified: {target}")
        return
    sina = CheckedSina(b.Sina.detect(threads))
    note("START", f"SINA 1.7.2 | threads={threads} | original={source}")
    with tempfile.TemporaryDirectory(prefix=".r232-fields-", dir=root) as tmp:
        folder = Path(tmp)
        original = folder / "source.arb"
        shutil.copyfile(source, original)
        check(b.sha(original) == digest, "Source changed while copying")
        try:
            small = convert(sina, original, table, folder / "probe", True)
            note("PROBE", "All requested fields survived readback")
            with (small.parent / "fields.csv").open(encoding="utf-8-sig", newline="") as f:
                examples = sorted(
                    csv.DictReader(f), key=lambda row: (row["name"] not in SELECTED, row["name"])
                )
            preview = csv.DictWriter(sys.stdout, fieldnames=COLUMNS, extrasaction="ignore")
            preview.writeheader()
            preview.writerows(examples[:4])
            sys.stdout.flush()
            if probe_only:
                note("DONE", "Probe only. No production ARB written.")
                return
            db = convert(sina, original, table, folder / "full", False)
            check(
                b.sha(source) == digest and b.sha(table) == b.REP_SHA,
                "Input changed during conversion",
            )
            result = {
                "records": b.N,
                "columns": list(COLUMNS),
                "alignment_width": b.WIDTH,
                "probe_examples": examples[:4],
                "selection": b.REP_SHA,
                "mode": b.FIELD_MODE,
                "loadkey_failures": 0,
                "local_coordinates": "ARB_* accession version 1 covers the full ungapped SSU, 1..ssu_bp inclusive. gtdb_location retains the original GTDB value.",
                "source_sha256": digest,
                "sha256": b.sha(db),
                "database": TARGET,
                "lca_field": "tax_gtdb",
                "lca_tested": ["tax_gtdb", "full_name"],
                "domains": DOMAINS,
                "sina": "1.7.2",
            }
            pending = folder / "verified.json"
            b.write_json(pending, result)
            check(
                base.stat().st_dev == folder.stat().st_dev,
                "Expected one filesystem for output and report",
            )
            os.link(db, target)
            try:
                os.link(pending, report)
            except BaseException:
                if target.samefile(db):
                    target.unlink()
                raise
            note(
                "DONE",
                f"{b.N:,} records | {target} | {target.stat().st_size:,} bytes | {report}",
            )
        except BaseException:
            # Keep diagnostics in the run log without retaining database-sized intermediates.
            for path in sorted(folder.glob("*/*.log")):
                with path.open("rb") as f:
                    f.seek(max(0, path.stat().st_size - 3000))
                    note(
                        "DETAIL",
                        f"{path.parent.name}/{path.name} " + f.read().decode(errors="replace"),
                    )
            raise


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "-t",
        "--threads",
        type=b.positive_int,
        default=2,
        help="SINA threads (default 2)",
    )
    parser.add_argument(
        "--probe-only",
        action="store_true",
        help="Round-trip a subset and show four example records",
    )
    args = parser.parse_args()
    root = Path.cwd()
    base = root / BASE
    check(
        (base / "verified.json").is_file(),
        "Run in the GTDB directory containing no_ties_201010/verified.json",
    )
    start = time.monotonic()
    with ExitStack() as stack:
        for path in [root / ".lock", base / ".lock"]:
            if path.is_file():
                lock = stack.enter_context(path.open("rb"))
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        log = base / "upgrade_fields_v2.log"
        check(
            not log.is_symlink() and (not log.exists() or log.stat().st_nlink == 1),
            "Unsafe log path",
        )
        lock = stack.enter_context(log.open("a"))
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        b.configure_log(log)
        try:
            upgrade(root, args.threads, args.probe_only)
        except Exception as err:
            note("ERROR", str(err))
            raise
        finally:
            peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            child = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
            note(
                "TIME",
                f"{b.duration(time.monotonic() - start)} | peak RSS MiB Python={peak / 1024:.0f}, child={child / 1024:.0f}",
            )


def run_cli():
    try:
        main()
    except (
        OSError,
        ValueError,
        KeyError,
        TypeError,
        csv.Error,
        EOFError,
        zlib.error,
    ) as err:
        sys.exit(f"[ERROR] {err}")


if __name__ == "__main__":
    run_cli()
