#!/usr/bin/env python3
"""Make separate tar.gz assets or verify the contents of an incoming release."""

import argparse
import hashlib
import json
import os
import sys
import tarfile
import tempfile
from collections import Counter
from pathlib import Path

from build_longest import NAME, REP_SHA, N, check, sha
from build_sintax import DNA, DOMAINS, EXCLUDED_SSU, HEADER

ARB = NAME + ".arb"
ASSETS = {
    "GTDB_R232_SINTAX.tar.gz": ("gtdb232_longest.sintax.fa", "gtdb232_longest"),
    "GTDB_R232_ARB.tar.gz": (ARB, None),
    "SILVA_144_SINTAX.tar.gz": ("SILVA_144_SSURef_NR99.sintax.fa", "silva144"),
}


def audit_fasta(stream, db):
    """Check the two-line records produced by this formatter."""
    domains = Counter()
    ids = set()
    for line in stream:
        check(line.startswith(b">"), "Missing FASTA header")
        header = line[1:].rstrip(b"\r\n").decode("ascii")
        check(HEADER.fullmatch(header), f"Invalid SINTAX header: {header[:80]}")
        key, tax = header.split(";tax=")
        check(key not in ids, f"Duplicate ID: {key}")
        ids.add(key)
        domain = tax[2:].rstrip(";").split(",")[0]
        domains[domain] += 1
        seq = stream.readline().rstrip(b"\r\n")
        check(DNA.fullmatch(seq.decode("ascii")), f"Invalid sequence at {key}")
        if db == "silva144":
            check(",s:" not in tax, f"Unexpected SILVA species at {key}")
        else:
            check(
                len(key) == 8 and key.startswith("R") and key[1:].isdigit(), f"Wrong GTDB ID: {key}"
            )
            check(
                len(seq) >= {"Archaea": 900, "Bacteria": 1200}[domain], f"Short sequence at {key}"
            )
            check(hashlib.sha256(seq).hexdigest() not in EXCLUDED_SSU, f"Excluded SSU at {key}")
    check(domains == DOMAINS[db], f"Wrong {db} counts: {domains}")
    return dict(domains)


def inspect(path: Path, name: str, db):
    with tarfile.open(path, "r|gz") as tar:
        item = tar.next()
        check(
            item is not None and item.isfile() and item.name == name and item.size > 0,
            f"Expected exactly one regular file named {name}",
        )
        payload = tar.extractfile(item)
        if db:
            result = audit_fasta(payload, db)
        else:
            check(
                b"binary version of the gbtum data file" in payload.read(128),
                "Unrecognized ARB binary header",
            )
            result = {"arb_bytes": item.size}
        check(tar.next() is None, f"Unexpected additional member in {path.name}")
    return result


def verify(folder):
    hashes = {}
    for line in (folder / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, name = line.split()
        check(name in ASSETS and name not in hashes, f"Unexpected checksum entry: {name}")
        hashes[name] = digest
    check(hashes.keys() == ASSETS.keys(), "Expected three archive checksums")
    for name, (filename, db) in ASSETS.items():
        path = folder / name
        check(
            path.is_file() and not path.is_symlink() and sha(path) == hashes[name],
            f"Archive checksum mismatch: {name}",
        )
        audit = inspect(path, filename, db)
        print("Verified", name, audit, file=sys.stderr)


def pack(args):
    root = args.build
    report = json.loads(args.report.read_text())
    ref = json.loads((root / "references/verified.json").read_text())
    f = next(iter(ASSETS.values()))[0]
    check(
        report["records"] == N == ref["records"] and ref["selection"] == REP_SHA,
        "Wrong record count or selection",
    )
    check(
        report["sha256"] == sha(args.arb) and report["lca_field"] == "tax_gtdb",
        "Wrong ARB or classification key",
    )
    if "mode" in report:
        check(report["mode"] in ("sina_equals_v1", "sina_equals_v2"), "Unknown ARB schema")
    check(ref["files"][f] == sha(root / "references" / f), "Wrong GTDB SINTAX reference")
    paths = {
        f: root / "references" / f,
        ARB: args.arb,
        "SILVA_144_SSURef_NR99.sintax.fa": args.silva,
    }
    check(not os.path.lexists(args.out), f"Output exists: {args.out}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        with (stage / "SHA256SUMS").open("w", encoding="ascii") as sums:
            for asset, (member, _) in ASSETS.items():
                source = paths[member]
                check(source.is_file(), f"Missing {source}")
                with tarfile.open(stage / asset, "w:gz", compresslevel=4) as tar:
                    entry = tarfile.TarInfo(member)
                    entry.size = source.stat().st_size
                    with source.open("rb") as inp:
                        tar.addfile(entry, inp)
                print(sha(stage / asset), asset, sep="  ", file=sums)
        verify(stage)
        check(not os.path.lexists(args.out), f"Destination appeared: {args.out}")
        stage.rename(args.out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(
        description=__doc__, epilog="Example: python3 scripts/release.py verify release"
    )
    sub = p.add_subparsers(dest="command", required=True)
    build = sub.add_parser("pack", help="Verify build receipts and make a new archive directory")
    build.add_argument("--build", type=Path, default=Path("no_ties_201010"))
    build.add_argument("--arb", type=Path, required=True)
    build.add_argument("--report", type=Path, required=True, help="Matching ARB verification JSON")
    build.add_argument("--silva", type=Path, required=True, help="Uncompressed SILVA SINTAX FASTA")
    build.add_argument("--out", type=Path, default=Path("release"))
    sub.add_parser(
        "verify", help="Check hashes and inspect each archive without extracting"
    ).add_argument("folder", type=Path)
    args = p.parse_args()
    try:
        if args.command == "pack":
            pack(args)
        else:
            verify(args.folder)
    except (OSError, ValueError, KeyError, EOFError, tarfile.TarError) as exc:
        sys.exit(f"ERROR: {exc}")
