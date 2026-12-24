#!/usr/bin/env python3
"""Build a GTDB R232 SSU reference with one longest-contig record per exact sequence."""

import argparse
import csv
import fcntl
import gzip
import hashlib
import json
import logging
import math
import os
import re
import resource
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
import zlib
from collections import Counter
from dataclasses import dataclass
from itertools import islice
from pathlib import Path

NAME = "gtdbr232_10kcontig_arc900_bac1200"
TEMPLATE = "SILVA_144_SSURef_NR99_opt.arb"
WIDTH = 50000
N = 201010
PROBE_SIZE = 64
BATCH_SIZE = 25000
RULE = "exact_dna_longest_contig_exclude_lineage_ties_v2"
REP_SHA = "c6122629f7addb8af03d2f5b2fbe992eb8758358c339359ae7b1ff7e505f9f6a"
# Frozen from all 201,031 groups before selecting a source. Keep original UID and row numbers.
EXCLUDED = {
    "U0000439": "94bd90508cbaf1efe7050fbcfc3583f2673af72a1614df401429c34d9a11f9c8",
    "U0000443": "f1abe45e10c2f3ef734281b4cb49b8db433e0a1183363770231ad6a961eb01f5",
    "U0000444": "d7ed622a926300a23a7fd191f71181911f4c5e66c497470219a5e4a5e27e1564",
    "U0000592": "ea98d6cf9ad24eb07d79859af8d4a5c2837e2a4ceb23c9ecd5b9b0340f25e7dd",
    "U0000593": "17688fe1d4fdb7d3207f634aacf0313eeed10c63783da53f5ba188a144e0c5a7",
    "U0000595": "07dce70c50ee3cc905f69ee333e788d1d820a4427c9ac942342e0db10fe239af",
    "U0001043": "dd5d45ef4e929b2f4e697d358ef54a07f994c1c8988d37a693dfe6fbefd0e826",
    "U0003343": "d31fe154f0357b88c5ffd162c057ff10dc596aec8380fc892da49eb03642f900",
    "U0004196": "163d80c356cbc06ecdaf0e449feaa0e8503f93b66b4d81f9feda37191491fc27",
    "U0005023": "cc467c482d20b37a7eef2e7ca4b24f0676ef435ee9dd2d980205a4de068d3739",
    "U0006707": "1c11ccce355c4161da80fec338571405585e9dbdee785c26490d0f05da7e17f3",
    "U0009756": "d7f0eb70a9d8b5d3feddd4de2b11eeba1568e0b6f2bb79c31b25b344e80ea202",
    "U0010675": "37b5f7adc6efd9f15bc8828e3cd9752877e726fb248337bf07755f8306055f4e",
    "U0010725": "3922bb7e6b49fe2d4e7161ec1221148103ce161f62206ef04418dca4f69b1bda",
    "U0013666": "9468622e481d965e5a3f902bce14030626ef55de9ebac5cc87f32132e354eb19",
    "U0050321": "4bc250ad6dd1c3035bc4100d37373003a789cbc86d17242fa392865f20ff4687",
    "U0050323": "e9e73171af7fcd5fd7adcf742f3c264fd071d248974ed4446902db18516ece6c",
    "U0050475": "9852de079fee9590e3fcb50690d643c4d86bd0bcd042133c40d5790bdfd63299",
    "U0050476": "0edb20ccafa47aa1597acd4905887513f02acdf234fe8a1f1d26727ed26ded0e",
    "U0051329": "57e09ad3e31252275bccb52fb3b71934c6f5a475de82490ce464cbc557646074",
    "U0124624": "1720a69958f93a8768c4f6bf2df5521d7a741108974b9cc230dbe5d5966ee40a",
}
FILTERED_SHA = {
    "unique.fa": "f86e33d724ca1de4c19c1cc066984309b36ddcff7e0fa54d4f3ee819b4d0fe9b",
    "copies.tsv": "1f17061eba0d6f9a8b86919d4681a442a15f7fc0413e15486792f77bcd7671ae",
}
LOG = logging.getLogger("gtdb232")
LOG.propagate = False


def check(ok: bool, msg: str) -> None:
    if not ok:
        raise ValueError(msg)


def duration(seconds: float) -> str:
    minutes, sec = divmod(round(seconds), 60)
    hours, minutes = divmod(minutes, 60)
    return f"{hours:02d}:{minutes:02d}:{sec:02d}"


def configure_log(path: Path) -> None:
    """Append to the main log and echo to stderr, unless already redirected there."""
    path.parent.mkdir(parents=True, exist_ok=True)
    for handler in list(LOG.handlers):
        LOG.removeHandler(handler)
        handler.close()
    LOG.setLevel(logging.INFO)
    sink = logging.FileHandler(path, mode="a", encoding="utf-8")
    handlers = [sink]
    if not os.path.samestat(os.fstat(2), path.stat()):
        handlers.append(logging.StreamHandler(sys.stderr))
    for handler in handlers:
        handler.setFormatter(logging.Formatter("%(asctime)s  %(message)s", "%Y-%m-%d %H:%M:%S"))
        LOG.addHandler(handler)


def note(tag: str, text: str) -> None:
    LOG.info("[%s] %s", tag, " ".join(text.splitlines()))


def positive_int(text: str) -> int:
    number = int(text)
    if number < 1:
        raise argparse.ArgumentTypeError("threads must be a positive integer")
    return number


def arguments():
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="Input: inputs/{unique.fa,copies.tsv,inputs.json} from prepare_gtdb.py. "
        f"Output: {NAME}.arb and verified.json. Example: python3 scripts/build_longest.py --references --threads 2",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("no_ties_201010"),
        help="Output and restart directory (default: no_ties_201010)",
    )
    parser.add_argument(
        "--arb", type=Path, help="Original SILVA 144 NR99 opt template, plain or gzipped"
    )
    parser.add_argument(
        "-t",
        "--threads",
        type=positive_int,
        default=2,
        help="SINA worker threads per call (default: 2). Python stages use one thread.",
    )
    parser.add_argument(
        "--log", type=Path, help="Append progress to this file (default: OUT/build_longest.log)"
    )
    parser.add_argument(
        "--realign",
        action="store_true",
        help="Ignore old alignment cache in the source directory. Reuse verified batches in the new output only.",
    )
    parser.add_argument(
        "--references",
        action="store_true",
        help="Also export plain SSU taxonomy and SINTAX references.",
    )
    parser.add_argument(
        "--schema",
        choices=("v1", "v2"),
        default="v1",
        help="v1 = nine fields, v2 adds SINA local version/start/stop",
    )
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument(
        "--prepare-only",
        action="store_true",
        help="Validate input and select representatives without SINA",
    )
    modes.add_argument(
        "--probe-only",
        action="store_true",
        help="Stop after testing the first alignment and a nine-record ARB round trip",
    )
    return parser.parse_args()


def sha(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(2**20), b""):
            h.update(b)
    return h.hexdigest()


@dataclass(frozen=True)
class Sina:
    executable: str
    threads: int

    @classmethod
    def detect(cls, threads: int):
        exe = shutil.which("sina")
        check(exe is not None, "SINA 1.7.2 missing. Activate py3.10 and check PATH.")
        version = subprocess.check_output([exe, "--version"], stderr=subprocess.STDOUT, text=True)
        check(re.search(r"\b1\.7\.2\b", version), "Expected SINA 1.7.2, got " + version.strip())
        return cls(str(Path(exe).absolute()), threads)

    def run(self, detail: Path, *args):
        """Keep verbose tool output out of the main log. Run one child at a time."""
        cmd = [self.executable, "--threads", str(self.threads), *map(str, args)]
        start = time.monotonic()
        with detail.open("a", encoding="utf-8") as f:
            print(time.strftime("%F %T"), shlex.join(cmd), file=f, flush=True)
            with subprocess.Popen(
                cmd, stdout=f, stderr=subprocess.STDOUT, cwd=detail.parent
            ) as child:
                try:
                    while True:
                        try:
                            code = child.wait(timeout=300)
                            break
                        except subprocess.TimeoutExpired:
                            note(
                                "RUNNING",
                                f"{detail.parent.name}/{detail.stem} | elapsed={duration(time.monotonic() - start)} | pid={child.pid}",
                            )
                except BaseException:
                    if child.poll() is None:
                        child.terminate()
                        try:
                            child.wait(timeout=10)
                        except subprocess.TimeoutExpired:
                            child.kill()
                    raise
            print(time.strftime("%F %T"), f"exit={code}", file=f, flush=True)
        check(code == 0, f"SINA exited {code}. See {detail}")


def write_json(p, data):
    tmp = p.with_suffix(".writing")
    tmp.write_text(json.dumps(data, indent=2) + "\n")
    tmp.replace(p)


def filter_inputs(source: Path, dest: Path) -> dict:
    """Remove every copy of each tied sequence before alignment and representative selection."""
    info = json.loads((source / "inputs.json").read_text())
    check(
        info["unique"] == 201031
        and info["name"] == NAME
        and info["arb_template"]
        == "b1e7c1b46ab3e2e14bfcff37b5660dad80c9e7d5640199bc25c292ffe5ab96e5"
        and info["sha256"]
        == {
            "unique.fa": "e9f0988b60b8bbbe2e7f8420e9f3b06e8bfa655a8f69f8a7aaf2910f3a143c57",
            "copies.tsv": "e23de7fe89603b82b2962def8c3bf9a958c1e3bad25c7a75aac19eb078690192",
        },
        "Wrong original R232 release",
    )
    for k, v in info["sha256"].items():
        check(sha(source / k) == v, "Bad original input " + k)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        out = Path(tmp) / "inputs"
        out.mkdir()
        dropped = {}
        with (out / "unique.fa").open("w") as f:
            for uid, seq in fasta(source / "unique.fa"):
                if uid in EXCLUDED:
                    dropped[uid] = hashlib.sha256(seq.encode()).hexdigest()
                else:
                    f.write(f">{uid}\n{seq}\n")
        check(dropped == EXCLUDED, "Excluded sequence fingerprint mismatch")
        lineages = {}
        with (source / "copies.tsv").open() as inp, (out / "copies.tsv").open("w") as f:
            f.write(next(inp))
            for line in inp:
                fields = line.split("\t")
                uid = fields[1]
                if uid not in EXCLUDED:
                    f.write(line)
                    continue
                bp = int(fields[5])
                if uid not in lineages or bp > lineages[uid][0]:
                    lineages[uid] = (bp, set())
                if bp == lineages[uid][0]:
                    lineages[uid][1].add(fields[7])
        check(
            lineages.keys() == EXCLUDED.keys() and all(len(v[1]) > 1 for v in lineages.values()),
            "Not a confirmed lineage tie",
        )
        info.update(
            rule=RULE,
            unique=N,
            genomes=217636,
            eligible={"Archaea": 8327, "Bacteria": 665733},
            excluded_unique=len(EXCLUDED),
            excluded_eligible_copies=95,
            sha256=FILTERED_SHA,
        )
        for k, v in FILTERED_SHA.items():
            check(sha(out / k) == v, "Filtered input mismatch " + k)
        write_json(out / "inputs.json", info)
        out.rename(dest)
    return info


def unpack(base):
    dest = base / "inputs"
    if not dest.exists():
        source = Path.cwd() / "inputs"
        check(
            base != Path.cwd() and (source / "inputs.json").is_file(),
            "Run scripts/prepare_gtdb.py first, and use a separate --out directory",
        )
        return filter_inputs(source, dest)
    info = json.loads((dest / "inputs.json").read_text())
    check(
        info.get("rule") == RULE
        and info["unique"] == N
        and info["sha256"] == FILTERED_SHA
        and info["arb_template"]
        == "b1e7c1b46ab3e2e14bfcff37b5660dad80c9e7d5640199bc25c292ffe5ab96e5",
        "Old or incompatible inputs. Use --out no_ties_201010 to isolate this build.",
    )
    for k, v in FILTERED_SHA.items():
        check(sha(dest / k) == v, "Bad filtered input " + k)
    return info


def fasta(p):
    op = gzip.open if p.suffix == ".gz" else open
    with op(p, "rt") as f:
        name = None
        parts = []
        for line in f:
            if line.startswith(">"):
                if name:
                    yield name, "".join(parts).upper().replace("U", "T").replace(".", "-")
                name = line[1:].split()[0]
                parts = []
            elif line.strip() and not line.startswith(";"):
                parts.append(line.strip())
        if name:
            yield name, "".join(parts).upper().replace("U", "T").replace(".", "-")


def copies(src):
    with (src / "copies.tsv").open(newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def representatives(src):
    with (src.parent / "longest_contig" / "representatives.tsv").open(newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def group_rows(rows):
    """Select the longest contig per exact DNA sequence, breaking ties by input row."""
    # The FASTA has exactly one uid per distinct normalized sequence.
    winners = {}
    counts = Counter()
    for r in rows:
        lineage = r["tax_gtdb"].split(";")
        check(
            len(lineage) == 7
            and all(v.startswith(a + "__") and len(v) > 3 for v, a in zip(lineage, "dpcofgs")),
            "Incomplete GTDB lineage " + r["id"],
        )
        k = r["uid"]
        counts[k] += 1
        prev = winners.get(k)
        if prev is None or (int(r["contig_bp"]), -int(r["row"])) > (
            int(prev["contig_bp"]),
            -int(prev["row"]),
        ):
            winners[k] = r
    return winners, counts


def select_records(src):
    winners, counts = group_rows(copies(src))
    dom = Counter(r["tax_gtdb"].split(";", 1)[0] for r in winners.values())
    check(len(winners) == N and sum(counts.values()) == 674060, "Wrong record count")
    check(dom == {"d__Archaea": 5577, "d__Bacteria": 195433}, "Wrong domain counts")
    target = src.parent / "longest_contig"
    with tempfile.TemporaryDirectory(dir=src.parent) as t:
        stage = Path(t) / "longest_contig"
        stage.mkdir()
        lineages = Counter()
        ties = Counter()
        longest_tax = set()
        with (stage / "copy_to_record.tsv").open("w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(["copy_id", "uid", "arb_id", "classification_retained", "is_max_length"])
            for r in copies(src):
                u = r["uid"]
                tax = r["tax_gtdb"]
                best = winners[u]
                same = best["tax_gtdb"] == tax
                top = int(r["contig_bp"]) == int(best["contig_bp"])
                w.writerow([r["id"], u, best["id"], int(same), int(top)])
                lineages[u, tax] += 1
                if top:
                    ties[u] += 1
                    longest_tax.add((u, tax))
        diversity = Counter(u for u, line in lineages)
        top_diversity = Counter(u for u, line in longest_tax)
        phyla = Counter(u for u, p in {(u, line.split(";")[1]) for u, line in lineages})
        # Use literal GTDB rank labels, keeping every suffix.
        check(
            len(lineages) == 206376
            and sum(v > 1 for v in diversity.values()) == 3600
            and sum(v > 1 for v in phyla.values()) == 101
            and sum(v > 1 for v in top_diversity.values()) == 0,
            "Unexpected source classification counts",
        )
        with (
            (stage / "representatives.tsv").open("w", newline="") as f,
            (stage / "conflict_winners.tsv").open("w", newline="") as multi,
        ):
            names = [
                *next(iter(winners.values())),
                "source_copies",
                "lineages_per_sequence",
                "phyla_per_sequence",
                "copies_with_winning_taxonomy",
                "copies_at_max_length",
                "lineages_at_max_length",
            ]
            writers = [
                csv.DictWriter(file, fieldnames=names, delimiter="\t", lineterminator="\n")
                for file in (f, multi)
            ]
            for w in writers:
                w.writeheader()
            for u, r in winners.items():
                row = dict(
                    r,
                    source_copies=counts[u],
                    lineages_per_sequence=diversity[u],
                    phyla_per_sequence=phyla[u],
                    copies_with_winning_taxonomy=lineages[u, r["tax_gtdb"]],
                    copies_at_max_length=ties[u],
                    lineages_at_max_length=top_diversity[u],
                )
                writers[0].writerow(row)
                if diversity[u] > 1:
                    writers[1].writerow(row)
        summary = {
            "rule": RULE,
            "source_copies": sum(counts.values()),
            "unique_sequences": len(winners),
            "arb_records": len(winners),
            "removed": sum(counts.values()) - len(winners),
            "by_domain": dom,
            "prior_records": len(lineages),
            "removed_from_prior": len(lineages) - len(winners),
            "sequences_with_multiple_lineages": sum(x > 1 for x in diversity.values()),
            "sequences_with_multiple_phyla": sum(x > 1 for x in phyla.values()),
            "sequences_with_tied_longest_contigs": sum(x > 1 for x in ties.values()),
            "multiple_lineages_at_max_length": sum(x > 1 for x in top_diversity.values()),
            "representative": "Exclude all cross-lineage maximum ties, then earliest row within the winning lineage",
            "sha256": {p.name: sha(p) for p in stage.glob("*.tsv")},
        }
        write_json(stage / "summary.json", summary)
        if target.exists():
            check(
                json.loads((target / "summary.json").read_text()) == summary
                and all(sha(target / k) == v for k, v in summary["sha256"].items()),
                "Different longest_contig data in target",
            )
        else:
            stage.rename(target)
    return summary


def validate_map(src):
    seq = {}
    seen_bases = set()
    for k, s in fasta(src / "unique.fa"):
        check(
            k not in EXCLUDED and k not in seq and s not in seen_bases,
            "Duplicate uid or sequence in unique.fa",
        )
        seq[k] = len(s)
        seen_bases.add(s)
    del seen_bases
    check(len(seq) == N, "Unique sequence count")
    prev = 0
    seen = set()
    cnt = Counter()
    genomes = set()
    for r in copies(src):
        pos = int(r["row"])
        key = r["uid"]
        d = r["tax_gtdb"].split(";")[0]
        check(
            pos > prev and r["id"] == f"R{pos:07d}" and seq[key] == int(r["ssu_bp"]),
            "Copy map mismatch",
        )
        check(
            seq[key] >= {"d__Archaea": 900, "d__Bacteria": 1200}[d] and int(r["contig_bp"]) > 10000,
            "Ineligible copy",
        )
        cnt[d] += 1
        prev = pos
        seen.add(key)
        genomes.add(r["genome"])
    check(
        seen == seq.keys()
        and len(genomes) == 217636
        and cnt == {"d__Archaea": 8327, "d__Bacteria": 665733},
        "Incorrect totals",
    )
    note(
        "INPUT",
        f"{sum(cnt.values()):,} copies | {len(genomes):,} genomes | {len(seq):,} unique SSUs",
    )


def private_arb(args, work, expected):
    local = work / "template.arb"
    if local.exists():
        check(sha(local) == expected, "Incorrect private template")
        return local
    opts = [Path("raw") / (TEMPLATE + ".gz"), Path("raw") / TEMPLATE]
    paths = [args.arb.resolve()] if args.arb else opts
    for p in paths:
        if not p.is_file():
            continue
        tmp = work / "template.writing"
        op = gzip.open if p.suffix == ".gz" else open
        with op(p, "rb") as fi, tmp.open("wb") as fo:
            shutil.copyfileobj(fi, fo, 2**20)
        if sha(tmp) == expected:
            tmp.replace(local)
            return local
    raise ValueError("Supply the original SILVA 144 SSURef NR99 opt ARB or .arb.gz with --arb")


def batch(sina: Sina, folder: Path, ref: Path, items):
    """Only publish a batch after its IDs, sequence content and width pass validation."""
    folder.mkdir(exist_ok=True)
    query = folder / "query.fa"
    out = folder / "aligned.fa.gz"
    if not out.is_file():
        with query.open("w") as f:
            for k, s in items.items():
                f.write(">" + k + "\n" + s + "\n")
        with tempfile.TemporaryDirectory(dir=folder) as t:
            p = Path(t) / "stage.fa.gz"
            sina.run(
                folder / "align.log",
                "-i",
                query,
                "--db",
                ref,
                "-o",
                p,
                "--intype",
                "fasta",
                "--meta-fmt",
                "none",
                "--fasta-write-dna",
            )
            check(p.is_file(), "SINA alignment output missing")
            yield from check_aln(p, items, folder)
            p.rename(out)
    else:
        yield from check_aln(out, items, folder)


def check_aln(p, items, folder, write_missing=True):
    seen = set()
    for k, s in fasta(p):
        check(
            k in items and k not in seen and len(s) == WIDTH and s.replace("-", "") == items[k],
            f"ID, width or base mismatch {k}, {folder}",
        )
        seen.add(k)
        yield k, zlib.compress(s.encode(), 1)
    missing = sorted(items.keys() - seen)
    if missing:
        if write_missing:
            (folder / "missing.ids").write_text("\n".join(missing) + "\n")
        raise ValueError(f"{len(missing)} unaligned in {folder}. No partial DB published.")


def fields(r):
    return {
        "tax_gtdb": r["tax_gtdb"],
        "gtdb_genome": r["genome"],
        "gtdb_locus": r["locus"],
        "gtdb_location": r["location"],
        "contig_bp": r["contig_bp"],
        "ssu_bp": r["ssu_bp"],
        # Local ARB_* records describe the entire ungapped SSU. Preserve GTDB's
        # location verbatim in gtdb_location, separately from local coordinates.
        "version": "1",
        "start": "1",
        "stop": r["ssu_bp"],
    }


FIELD_MODE = "sina_equals_v2"


def meta_for(r, mode):
    check(
        mode in (FIELD_MODE, "sina_equals_v1"),
        "Only the complete GTDB metadata schema is supported",
    )
    meta = {"full_name": r["tax_gtdb"], **fields(r)}
    if mode == "sina_equals_v1":
        for key in ("version", "start", "stop"):
            meta.pop(key)
    if "acc" in r:
        meta["acc"] = r["acc"]
    return meta


def record(r, packed, mode):
    """SINA 1.7.2 rw_fasta.cpp reads '; key=value' before the first sequence line."""
    meta = meta_for(r, mode)
    name = r["id"]
    check(name and not any(c.isspace() for c in name), f"Invalid ARB ID {name!r}")
    for field, value in meta.items():
        check(
            value and value.strip() == value and not any(x in value for x in "\r\n\t\0"),
            f"Invalid {field} for {name}",
        )
    header = ">" + name + " " + meta.pop("full_name") + "\n"
    header += "".join(f"; {key}={value}\n" for key, value in meta.items())
    return header.encode() + zlib.decompress(packed) + b"\n"


def fingerprint(data):
    return hashlib.sha256(data).digest()


def build(sina: Sina, folder: Path, rows, packed, mode: str, *, report=False):
    """Convert to ARB and compare every exported sequence and metadata field."""
    folder.mkdir(exist_ok=True)
    db = folder / "candidate.arb"
    infile = folder / "expanded.fa.gz"
    ids = {}
    expected = {}
    taxkey = "tax_gtdb"
    with gzip.open(infile, "wb", compresslevel=1) as f:
        for i, r in enumerate(rows, 1):
            k = r["id"]
            uid = r["uid"]
            check(uid not in EXCLUDED and k not in ids, "Excluded or duplicate ID " + k)
            if uid not in expected:
                expected[uid] = fingerprint(zlib.decompress(packed[uid]))
            meta = meta_for(r, mode)
            if i == 1:
                cols = list(meta)
            check(list(meta) == cols, f"Inconsistent field set for {k}")
            ids[k] = (uid, fingerprint("\t".join(meta.values()).encode()))
            f.write(record(r, packed[uid], mode))
            if report and i % 100000 == 0:
                note("BUILD", f"Prepared {i:,}/{N:,} records")
    check(ids and len(ids) == len(expected), "Each sequence must occur exactly once")
    if report:
        note("BUILD", "Converting aligned FASTA to ARB")
    sina.run(
        folder / "convert.log",
        "--prealigned",
        "-i",
        infile,
        "--intype",
        "fasta",
        "--outtype",
        "arb",
        "-o",
        db,
    )
    check(db.is_file() and db.stat().st_size > 0, "No ARB created")
    back = folder / "readback.fa.gz"
    csvfile = folder / "fields.csv"
    if report:
        note("CHECK", "Reading back sequences and classification fields")
    sina.run(
        folder / "readback.log",
        "--prealigned",
        "-i",
        db,
        "-o",
        back,
        "-o",
        csvfile,
        "--fields",
        ",".join(cols),
        "--fasta-write-dna",
    )
    names = set()
    with csvfile.open(encoding="utf-8-sig", newline="") as f:
        cr = csv.DictReader(f)
        check({"name", *cols} <= set(cr.fieldnames or []), f"CSV columns {cr.fieldnames}")
        for row in cr:
            k = row["name"]
            check(k in ids and k not in names, f"Duplicate or unexpected ARB ID {k}")
            check(all(row.get(c) for c in cols), f"Empty metadata field for {k}")
            val = "\t".join(row[c] for c in cols)
            check(fingerprint(val.encode()) == ids[k][1], f"ARB metadata mismatch for {k}")
            names.add(k)
    check(names == ids.keys(), "Missing ARB taxonomy rows")
    for k, s in fasta(back):
        check(
            k in names and len(s) == WIDTH and fingerprint(s.encode()) == expected[ids[k][0]],
            f"ARB alignment mismatch {k}",
        )
        names.remove(k)
    check(not names, "Missing ARB alignments")
    return db, taxkey, len(ids)


def probe(sina: Sina, work: Path, src: Path, packed, mode=FIELD_MODE):
    # Include both unambiguous and conflict-resolved records in the import probe.
    available = [r for r in islice(representatives(src), PROBE_SIZE) if r["uid"] in packed]
    picked = next((r for r in available if int(r["lineages_per_sequence"]) > 1), None)
    check(picked is not None, "No conflict-resolved record available for the probe")
    samples = [picked] + [r for r in available if r["uid"] != picked["uid"]][:8]
    check(len({r["uid"] for r in samples}) == 9, "Expected nine distinct probe sequences")
    folder = Path(tempfile.mkdtemp(prefix="probe_fields_", dir=work))
    _db, _key, n = build(sina, folder, samples, packed, mode)
    check(n == 9, "Probe count")
    return mode


def search_check(sina: Sina, folder: Path, db: Path, src: Path, key: str):
    sample = {}
    for r in representatives(src):
        domain = r["tax_gtdb"].split(";")[0]
        sample.setdefault(domain, r["uid"])
        if len(sample) == 2:
            break
    queries = {k: s for k, s in fasta(src / "unique.fa") if k in sample.values()}
    search_queries(sina, folder, db, sample, queries, [key])


def search_queries(sina, folder, db, sample, queries, keys):
    """Exercise the SINA search and LCA path with one sequence per domain."""
    check(len(sample) == len(queries) == 2, "Expected both domains")
    query = folder / "test.fa"
    result = folder / "test.csv"
    with query.open("w") as f:
        for k, s in queries.items():
            f.write(">" + k + "\n" + s + "\n")
    sina.run(
        folder / "search.log",
        "--db",
        db,
        "-i",
        query,
        "-o",
        result,
        "--search",
        "--lca-fields",
        ",".join(keys),
        "--search-max-result",
        "1",
        "--search-min-sim",
        "0.5",
        "--fields",
        "nearest_slv," + ",".join("lca_" + k for k in keys),
    )
    with result.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    check(
        len(rows) == 2 and {r["name"] for r in rows} == set(sample.values()),
        "Search smoke test query IDs",
    )
    for r in rows:
        d = next(k for k, v in sample.items() if v == r["name"])
        check(
            r["nearest_slv"] and all(d in r["lca_" + k] for k in keys),
            f"Failed search for {d}: {r}",
        )
        check(len({r["lca_" + k] for k in keys}) == 1, f"LCA mismatch for {d}")


def align_all(sina: Sina, work: Path, ref: Path, src: Path, probe_only: bool, mode=FIELD_MODE):
    """Validate cached batches, then estimate time from newly completed full batches."""
    total_batches = math.ceil((N - PROBE_SIZE) / BATCH_SIZE)
    it = fasta(src / "unique.fa")
    packed = {}
    probe_items = dict(islice(it, PROBE_SIZE))
    action = (
        "Checking cached alignment of"
        if (work / "part_00" / "aligned.fa.gz").is_file()
        else "Aligning"
    )
    note("PROBE", f"{action} {len(probe_items)} SSUs and checking ARB metadata")
    packed.update(batch(sina, work / "part_00", ref, probe_items))
    mode = probe(sina, work, src, packed, mode)
    note("PROBE", "Passed | records=9 | taxonomy=tax_gtdb | full_name retained")
    if probe_only:
        return packed, mode

    fresh = 0
    elapsed = 0.0
    for i in range(1, total_batches + 1):
        items = dict(islice(it, BATCH_SIZE))
        check(items, f"No input for batch {i}")
        folder = work / f"part_{i:02}"
        cached = (folder / "aligned.fa.gz").is_file()
        tag = f"ALIGN {i:02}/{total_batches:02}"
        started = time.monotonic()
        if not cached:
            note(
                tag,
                f"Start | n={len(items):,} | threads={sina.threads} | work/{folder.name}/align.log",
            )
        packed.update(batch(sina, folder, ref, items))
        seconds = time.monotonic() - started
        action = "Reused" if cached else "Done"
        msg = (
            f"{action} | {len(packed):,}/{N:,} ({100 * len(packed) / N:.1f}%) | {duration(seconds)}"
        )
        if not cached:
            fresh += len(items)
            elapsed += seconds
            rate = fresh / max(elapsed, 1e-6)
            msg += f" | {rate:.1f} SSU/s | alignment ETA {duration((N - len(packed)) / rate)}"
        note(tag, msg)
    check(len(packed) == N and next(it, None) is None, "Incomplete alignment")
    return packed, mode


def import_cache(old: Path, src: Path, expected_template: str, probe_only: bool):
    """Read old alignment batches by original UID. Never reuse a previous ARB or index."""
    check(
        sha(old / "work/template.arb") == expected_template, "Previous template checksum mismatch"
    )
    check(
        sha(old / "inputs/unique.fa")
        == "e9f0988b60b8bbbe2e7f8420e9f3b06e8bfa655a8f69f8a7aaf2910f3a143c57",
        "Old alignment source mismatch",
    )
    entries = fasta(old / "inputs/unique.fa")
    kept = fasta(src / "unique.fa")
    packed = {}
    discarded = set()
    for i in range(1 + math.ceil((N + len(EXCLUDED) - PROBE_SIZE) / BATCH_SIZE)):
        queries = dict(islice(entries, PROBE_SIZE if i == 0 else BATCH_SIZE))
        folder = old / "work" / f"part_{i:02}"
        aligned = folder / "aligned.fa.gz"
        check(
            aligned.is_file(), f"Missing {aligned}. Use --realign to rebuild without old batches."
        )
        for uid, seq in queries.items():
            if uid in EXCLUDED:
                discarded.add(uid)
            else:
                check(next(kept, None) == (uid, seq), f"Filtered reference mismatch {uid}")
        for uid, data in check_aln(aligned, queries, folder, write_missing=False):
            if uid not in EXCLUDED:
                check(uid not in packed, "Duplicate cached UID")
                packed[uid] = data
        note("CACHE", f"{folder.name} | kept={len(packed):,} excluded={len(discarded)}")
        if probe_only:
            return packed
    check(
        discarded == set(EXCLUDED)
        and len(packed) == N
        and next(kept, None) is None
        and next(entries, None) is None,
        "Cache coverage mismatch",
    )
    return packed


def export_references(base: Path, src: Path, threads: int) -> None:
    """Publish a paired reference set only after FASTA and SINTAX readback."""
    import build_sintax as fmt

    check(set(EXCLUDED.values()) == fmt.EXCLUDED_SSU, "Inconsistent exclusion lists")
    dest = base / "references"
    stem = "gtdb232_longest"
    standard = "GTDB_R232_longest.fa.gz"
    expected = {standard, stem + ".sintax.fa", stem + ".headers.tsv.gz", "summary.json"}
    if dest.exists():
        old = json.loads((dest / "verified.json").read_text())
        check(
            old["selection"] == REP_SHA and old["records"] == N and set(old["files"]) == expected,
            "Incompatible previous reference export",
        )
        for name, h in old["files"].items():
            check(sha(dest / name) == h, f"Incorrect cached reference {name}")
        note("FASTA", f"Verified prior export | {dest}")
        return
    paths = [src / "unique.fa", base / "longest_contig/representatives.tsv"]
    with tempfile.TemporaryDirectory(dir=base) as temp:
        stage = Path(temp) / "references"
        stage.mkdir()
        with gzip.open(stage / standard, "wt", encoding="utf8", compresslevel=3) as f:

            def records():
                for r, (uid, seq) in zip(representatives(src), fasta(paths[0]), strict=True):
                    check(
                        r["uid"] == uid
                        and len(seq) == int(r["ssu_bp"])
                        and int(r["lineages_at_max_length"]) == 1
                        and uid not in EXCLUDED
                        and hashlib.sha256(seq.encode()).hexdigest() not in fmt.EXCLUDED_SSU,
                        f"Invalid or excluded sequence {uid}",
                    )
                    f.write(">" + r["id"] + " " + r["tax_gtdb"] + "\n" + seq + "\n")
                    title = " ".join(
                        r[k] for k in ("uid", "genome", "locus", "location", "tax_gtdb")
                    )
                    yield r["id"], fmt.gtdb_tax(r["tax_gtdb"]), seq, title

            target, stats = fmt.convert(records(), stem, stage, False, threads)
        check(stats["records"] == N, "Reference count mismatch")
        stats["sources"] = {p.name: sha(p) for p in paths}
        write_json(stage / "summary.json", stats)
        with gzip.open(stage / standard, "rt", encoding="utf8") as f:
            for (ref, tax, seq, _), (header, bases) in zip(
                fmt.longest_gtdb(paths), fmt.fasta(target), strict=True
            ):
                original = f.readline().rstrip().split(" ", 1)
                check(
                    original[0] == ">" + ref
                    and fmt.gtdb_tax(original[1]) == tax
                    and seq == bases == f.readline().rstrip()
                    and header == f"{ref};tax={tax};",
                    f"Reference readback mismatch {ref}",
                )
            check(not f.read(1), "Unexpected trailing data in reference")
        write_json(
            stage / "verified.json",
            {
                "records": N,
                "selection": REP_SHA,
                "files": {k: sha(stage / k) for k in sorted(expected)},
            },
        )
        check(not dest.exists(), "Reference output appeared during build")
        stage.rename(dest)
    note("FASTA", f"Verified {N:,} SSU and SINTAX records | {dest}")


def pipeline(args, base: Path) -> str:
    src = base / "inputs"
    final = base / (NAME + ".arb")
    mark = base / "verified.json"
    mode = "sina_equals_" + args.schema
    need_sina = not args.prepare_only and (args.probe_only or not final.exists())
    sina = Sina.detect(args.threads) if need_sina else None
    if sina:
        note("SINA", f"1.7.2 | threads={sina.threads} | {sina.executable}")
    note("INPUT", "Checking source mapping and exclusions | Python threads=1")
    info = unpack(base)
    note("EXCLUDE", "21 distinct SSUs, 95 eligible copies removed before selection")
    validate_map(src)
    summary = select_records(src)
    check(
        summary["sha256"]["representatives.tsv"] == REP_SHA,
        "Representative table differs from frozen R232 selection",
    )
    domains = summary["by_domain"]
    note(
        "SELECT",
        f"{summary['arb_records']:,} SSUs | Archaea {domains['d__Archaea']:,} | Bacteria {domains['d__Bacteria']:,} | conflicting ties={summary['multiple_lineages_at_max_length']}",
    )
    if args.references:
        export_references(base, src, args.threads)
    if args.prepare_only:
        return f"Inputs verified | {base / 'longest_contig' / 'representatives.tsv'}"
    if final.exists() and not args.probe_only:
        old = json.loads(mark.read_text()) if mark.exists() else {}
        check(
            old.get("selection") == summary
            and old.get("sha256") == sha(final)
            and old.get("mode") == mode,
            "Existing ARB differs. Use --out no_ties_201010 to keep both.",
        )
        return f"Previously verified | {final}"

    work = base / "work"
    work.mkdir(exist_ok=True)
    old = Path.cwd()
    if old != base and not args.realign and (old / "work/part_00/aligned.fa.gz").exists():
        packed = import_cache(old, src, info["arb_template"], args.probe_only)
        mode = probe(sina, work, src, packed, mode)
    else:
        ref = private_arb(args, work, info["arb_template"])
        note("TEMPLATE", f"SILVA 144 NR99 | {WIDTH:,} columns | {ref}")
        packed, mode = align_all(sina, work, ref, src, args.probe_only, mode)
    if args.probe_only:
        return "Probe passed | full build not requested"
    folder = Path(tempfile.mkdtemp(prefix="conversion_", dir=work))
    note("BUILD", f"Writing {N:,} records | {folder}")
    db, key, n = build(sina, folder, representatives(src), packed, mode, report=True)
    check(n == N, "Incorrect final SSU count")
    note("CHECK", f"Round trip passed for {n:,} records | testing both domains")
    search_check(sina, folder, db, src, key)
    result = {
        "sha256": sha(db),
        "taxonomy": "GTDB R232",
        "lca_field": key,
        "mode": mode,
        "version": "SINA 1.7.2",
        "threads": sina.threads,
        "records": n,
        "source_copies": 674060,
        "excluded_ssus": sorted(EXCLUDED),
        "selection": summary,
        "unique": len(packed),
        "columns": WIDTH,
        "reference": info["arb_template"],
        "logs": str(folder),
    }
    check(not final.exists(), "Target appeared during build")
    write_json(mark, result)
    db.rename(final)
    return f"{n:,} records | --lca-fields {key} | {final}"


def main() -> int:
    args = arguments()
    start = time.monotonic()
    base = args.out.resolve()
    base.mkdir(parents=True, exist_ok=True)
    log = (args.log or base / "build_longest.log").resolve()
    check(
        log
        not in {
            Path(__file__).resolve(),
            base / ".lock",
            base / "verified.json",
            base / (NAME + ".arb"),
        }
        and (args.arb is None or log != args.arb.resolve())
        and base / "inputs" not in log.parents
        and log.suffix.lower() not in {".pyz", ".arb", ".gz", ".fa", ".tsv", ".json"},
        "Choose a separate log file",
    )
    with (base / ".lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError(f"Another build is running in {base}") from None
        configure_log(log)
        lock.seek(0)
        lock.truncate()
        lock.write(str(os.getpid()) + "\n")
        lock.flush()
        task = "prepare" if args.prepare_only else "probe" if args.probe_only else "build"
        note("START", f"{task} | pid={os.getpid()} | {base}")
        try:
            message = pipeline(args, base)
        except KeyboardInterrupt:
            note(
                "STOP",
                f"Interrupted after {duration(time.monotonic() - start)}. Rerun to reuse complete batches.",
            )
            return 130
        except (
            OSError,
            ValueError,
            KeyError,
            EOFError,
            csv.Error,
            subprocess.SubprocessError,
            zlib.error,
        ) as err:
            note(
                "ERROR",
                f"{type(err).__name__} | {err} | elapsed={duration(time.monotonic() - start)}",
            )
            return 1
        own = resource.getrusage(resource.RUSAGE_SELF)
        child = resource.getrusage(resource.RUSAGE_CHILDREN)
        cpu = own.ru_utime + own.ru_stime + child.ru_utime + child.ru_stime
        note(
            "TIME",
            f"elapsed={duration(time.monotonic() - start)} | CPU={cpu:.1f}s | peak RSS MiB: Python={own.ru_maxrss / 1024:.0f}, child={child.ru_maxrss / 1024:.0f}",
        )
        note("DONE", message)
        return 0


def run_cli():
    try:
        sys.exit(main())
    except (OSError, ValueError) as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    run_cli()
