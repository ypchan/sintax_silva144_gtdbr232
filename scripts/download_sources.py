#!/usr/bin/env python3
"""Download original files for SILVA 144 and GTDB R232 using aria2c."""

import argparse
import os
import subprocess
import sys
from pathlib import Path

from build_sintax import RANKS, SHA, SILVA, check, digest

GTDB = "https://data.gtdb.ecogenomic.org/releases/release232/232.0/"
SILVA_BASE = "https://www.arb-silva.de/fileadmin/silva_databases/release_144/"
TEMPLATE = "SILVA_144_SSURef_NR99_opt.arb.gz"
SOURCES = {
    "gtdb": [
        (GTDB, f)
        for f in [
            "ar53_taxonomy_r232.tsv.gz",
            "bac120_taxonomy_r232.tsv.gz",
            "genomic_files_all/ssu_all_r232.fna.gz",
        ]
    ],
    "silva": [(SILVA_BASE, "Exports/" + SILVA), (SILVA_BASE, "Exports/taxonomy/" + RANKS)],
    "template": [(SILVA_BASE, "ARB_files/" + TEMPLATE)],
}
DIGESTS = {**SHA, TEMPLATE: "9e7f0867e6981cb0e23f792b2a9a4c63607f12b794b98c3f2bd9e15934ddba43"}


def fetch(dest: Path, url: str, expected: str, verify_only: bool):
    if not dest.is_file():
        check(not verify_only, f"Missing input: {dest}")
        temp = dest.with_suffix(dest.suffix + ".part")
        check(not temp.is_symlink() and not dest.is_symlink(), "Refusing a linked destination")
        if not temp.exists() or digest(temp) != expected:
            subprocess.run(
                [
                    "aria2c",
                    "--no-conf=true",
                    "--continue=true",
                    "--max-connection-per-server=4",
                    "--split=4",
                    "--auto-file-renaming=false",
                    "--file-allocation=none",
                    "--max-tries=4",
                    "--retry-wait=5",
                    "--checksum=sha-256=" + expected,
                    "--dir=" + str(dest.parent),
                    "--out=" + temp.name,
                    url,
                ],
                check=True,
                stdout=sys.stderr,
            )
        check(digest(temp) == expected, f"Downloaded checksum mismatch: {temp}")
        os.link(temp, dest)
        temp.unlink()
    check(digest(dest) == expected, f"SHA256 mismatch: {dest}")
    print("Verified", dest, file=sys.stderr)


def main():
    p = argparse.ArgumentParser(
        description=__doc__, epilog="Example: python3 scripts/download_sources.py gtdb template"
    )
    p.add_argument("groups", nargs="+", choices=(*SOURCES, "all"))
    p.add_argument("--out", type=Path, default=Path("raw"))
    p.add_argument("--verify-only", action="store_true")
    args = p.parse_args()
    if not args.verify_only:
        args.out.mkdir(parents=True, exist_ok=True)
    for group in SOURCES if "all" in args.groups else dict.fromkeys(args.groups):
        for base, rel in SOURCES[group]:
            name = Path(rel).name
            fetch(args.out / name, base + rel, DIGESTS[name], args.verify_only)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as err:
        sys.exit(f"ERROR: {err}")
