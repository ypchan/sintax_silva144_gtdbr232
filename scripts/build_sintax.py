#!/usr/bin/env python3
"""Convert entire SSU FASTA inputs to separate VSEARCH SINTAX databases (Python 3.10+)."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import logging
import os
import re
import shutil
import sys
import tempfile
import time
import urllib.request
from collections import Counter
from collections.abc import Iterable, Iterator
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from functools import lru_cache
from pathlib import Path

try:
    from rich_argparse import RawDescriptionRichHelpFormatter as HelpFormatter
except ImportError:
    HelpFormatter = argparse.RawDescriptionHelpFormatter

try:
    from rich.console import Console
    from rich.logging import RichHandler
    from rich.progress import BarColumn, Progress, TimeRemainingColumn
except ImportError:
    Console = None  # Standard-library mode on compute nodes without Rich.

Record = tuple[str, str, str, str]
BATCH_SIZE = 2048
DOMAINS = {
    "gtdb232": {"Archaea": 14472, "Bacteria": 1118438},
    "gtdb232_longest": {"Archaea": 5577, "Bacteria": 195433},
    "silva144": {"Archaea": 32178, "Bacteria": 626354, "Eukaryota": 247096},
}

SILVA = "SILVA_144_SSURef_NR99_tax_silva_trunc.fasta.gz"
RANKS = "tax_slv_ssu_144.txt.gz"
RANK_URL = (
    "https://www.arb-silva.de/fileadmin/silva_databases/release_144/Exports/taxonomy/" + RANKS
)
SHA = {
    RANKS: "88a4123775689299e5f14f8aa1da0a581519f3b3a5240c9233e7999651b0c74a",
    SILVA: "2cbdfb7b31e117d8b30dec40f80eebeb947e538d478fd341b8865b09027c2862",
    "unique.fa": "f86e33d724ca1de4c19c1cc066984309b36ddcff7e0fa54d4f3ee819b4d0fe9b",
    "representatives.tsv": "c6122629f7addb8af03d2f5b2fbe992eb8758358c339359ae7b1ff7e505f9f6a",
    "ssu_all_r232.fna.gz": "dc5268786cc6e758283b03f851e9c7478608afda4e7bf31c6f533b429e18919c",
    "ar53_taxonomy_r232.tsv.gz": "53c71cf120662c527ade15fa3994550f0012fdc0f37b2f32b0ca0eaa17424f84",
    "bac120_taxonomy_r232.tsv.gz": "d565d92730db443cd394a4b685ea682fe3691a3a1da3713804bbef2025d2cc71",
}
N = {db: sum(counts.values()) for db, counts in DOMAINS.items()}
RANK_CODES = dict(
    zip(["domain", "kingdom", "phylum", "class", "order", "family", "genus"], "dkpcofg")
)
DNA = re.compile("[ACGTRYSWKMBDHVN]+")
# Each SINTAX rank may occur at most once and in the specified order.
TAXON = r"[^,;:\s]+"
HEADER = re.compile(
    r"[^;\s]+;tax=d:" + TAXON + "".join(rf"(?:,{code}:{TAXON})?" for code in "kpcofgs") + ";"
)
LOG = logging.getLogger("sintax")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(p: Path, *, decompress: bool = False) -> str:
    h = hashlib.sha256()
    opener = gzip.open if decompress and p.suffix == ".gz" else open
    with opener(p, "rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def textfile(p):
    return (gzip.open if p.suffix == ".gz" else open)(p, "rt", encoding="utf-8-sig")


def fasta(p: Path) -> Iterator[tuple[str, str]]:
    """Preserve source order and multiplicity. Convert RNA notation to DNA."""
    with textfile(p) as f:
        title = None
        parts = []
        for line in f:
            if line.startswith(">"):
                if title is not None:
                    yield title, "".join(parts).upper().replace("U", "T")
                title = line[1:].rstrip("\r\n")
                parts = []
            elif bases := line.strip():
                if title is None:
                    raise ValueError("Bases before first FASTA header")
                parts.append(bases)
        if title is not None:
            yield title, "".join(parts).upper().replace("U", "T")


@lru_cache(maxsize=250000)
def label(value):
    # Keep suffixes such as Bacillota_I. Escape non-ASCII and reserved punctuation.
    return re.sub(
        r"[^A-Za-z0-9_.+()/\-]",
        lambda m: "".join(f"%{b:02X}" for b in m[0].encode()),
        "_".join(value.split()),
    )


@lru_cache(maxsize=200000)
def gtdb_tax(path):
    fields = path.split(";")
    check(
        len(fields) == 7 and all(x.startswith(k + "__") for k, x in zip("dpcofgs", fields)),
        f"Unexpected GTDB rank order: {path}",
    )
    return ",".join(x[0] + ":" + label(x[3:]) for x in fields if x[3:].strip())


EXCLUDED_COPIES = 96
EXCLUDED_SSU = frozenset(
    [
        "07dce70c50ee3cc905f69ee333e788d1d820a4427c9ac942342e0db10fe239af",
        "0edb20ccafa47aa1597acd4905887513f02acdf234fe8a1f1d26727ed26ded0e",
        "163d80c356cbc06ecdaf0e449feaa0e8503f93b66b4d81f9feda37191491fc27",
        "1720a69958f93a8768c4f6bf2df5521d7a741108974b9cc230dbe5d5966ee40a",
        "17688fe1d4fdb7d3207f634aacf0313eeed10c63783da53f5ba188a144e0c5a7",
        "1c11ccce355c4161da80fec338571405585e9dbdee785c26490d0f05da7e17f3",
        "37b5f7adc6efd9f15bc8828e3cd9752877e726fb248337bf07755f8306055f4e",
        "3922bb7e6b49fe2d4e7161ec1221148103ce161f62206ef04418dca4f69b1bda",
        "4bc250ad6dd1c3035bc4100d37373003a789cbc86d17242fa392865f20ff4687",
        "57e09ad3e31252275bccb52fb3b71934c6f5a475de82490ce464cbc557646074",
        "9468622e481d965e5a3f902bce14030626ef55de9ebac5cc87f32132e354eb19",
        "94bd90508cbaf1efe7050fbcfc3583f2673af72a1614df401429c34d9a11f9c8",
        "9852de079fee9590e3fcb50690d643c4d86bd0bcd042133c40d5790bdfd63299",
        "cc467c482d20b37a7eef2e7ca4b24f0676ef435ee9dd2d980205a4de068d3739",
        "d31fe154f0357b88c5ffd162c057ff10dc596aec8380fc892da49eb03642f900",
        "d7ed622a926300a23a7fd191f71181911f4c5e66c497470219a5e4a5e27e1564",
        "d7f0eb70a9d8b5d3feddd4de2b11eeba1568e0b6f2bb79c31b25b344e80ea202",
        "dd5d45ef4e929b2f4e697d358ef54a07f994c1c8988d37a693dfe6fbefd0e826",
        "e9e73171af7fcd5fd7adcf742f3c264fd071d248974ed4446902db18516ece6c",
        "ea98d6cf9ad24eb07d79859af8d4a5c2837e2a4ceb23c9ecd5b9b0340f25e7dd",
        "f1abe45e10c2f3ef734281b4cb49b8db433e0a1183363770231ad6a961eb01f5",
    ]
)


def all_gtdb(paths: list[Path]) -> Iterator[Record]:
    """Keep the original row IDs and skip all copies of the 21 excluded SSUs."""
    db = {}
    for p in paths[1:]:
        with textfile(p) as f:
            for line in f:
                genome, tax = line.rstrip("\r\n").split("\t")
                check(genome not in db, f"Duplicate assembly {genome}")
                db[genome] = gtdb_tax(tax)
    gtdb_tax.cache_clear()
    label.cache_clear()
    excluded = Counter()
    for num, (title, seq) in enumerate(fasta(paths[0]), 1):
        fingerprint = hashlib.sha256(seq.encode("ascii")).hexdigest()
        if fingerprint in EXCLUDED_SSU:
            excluded[fingerprint] += 1
            continue
        genome = title.partition("~")[0]
        yield f"R{num:07d}", db[genome], seq, title

    check(
        set(excluded) == EXCLUDED_SSU and sum(excluded.values()) == EXCLUDED_COPIES,
        "Unexpected GTDB exclusion counts",
    )


def longest_gtdb(paths: list[Path]) -> Iterator[Record]:
    """Format the already selected records one for one. No second selection."""
    with textfile(paths[1]) as f:
        rows = csv.DictReader(f, delimiter="\t")
        for (uid, seq), row in zip(fasta(paths[0]), rows, strict=True):
            check(uid == row["uid"] and len(seq) == int(row["ssu_bp"]), f"GTDB row mismatch {uid}")
            original = " ".join(
                [uid, row["genome"], row["locus"], row["location"], row["tax_gtdb"]]
            )
            yield row["id"], gtdb_tax(row["tax_gtdb"]), seq, original


def load_ranks(p):
    """SILVA taxonomy export. Resolve by full ancestry, never by the taxon name alone."""
    mapping = {}
    with textfile(p) as f:
        for line in f:
            cols = line.rstrip("\r\n").split("\t")
            if not cols[0].startswith("Eukaryota;"):
                continue
            check(len(cols) >= 3, "Invalid SILVA rank table")
            path = tuple(x.strip() for x in cols[0].rstrip(";").split(";"))
            code = RANK_CODES.get(cols[2].strip().lower())
            if code and code != "d":
                check(mapping.setdefault(path, code) == code, f"Conflicting ranks for {path}")
    check(mapping, "No recognized Eukaryota ranks found in " + str(p))
    return mapping


def silva_tax(path, ranks):
    parts = tuple(x.strip() for x in path.split(";"))
    domain = parts[0]
    if domain in ("Archaea", "Bacteria"):
        # In release 144 the seven ranked fields precede the free-text organism.
        check(len(parts) >= 7, f"Incomplete SILVA 144 taxonomy: {path}")
        return ",".join(k + ":" + label(x) for k, x in zip("dkpcofg", parts[:7]) if x)
    check(domain == "Eukaryota", f"Unknown SILVA domain: {domain}")
    result = {"d": domain}
    # The last field is the organism name, not a ranked taxon.
    for j in range(2, len(parts)):
        code = ranks.get(parts[:j])
        if code and parts[j - 1]:
            result[code] = label(parts[j - 1])
    return ",".join(k + ":" + result[k] for k in "dkpcofg" if k in result)


def all_silva(paths: list[Path]) -> Iterator[Record]:
    ranks = load_ranks(paths[1])

    # Keep the cache local to this rank table. The last field is free text.
    @lru_cache(maxsize=32768)
    def lineage(path: str) -> str:
        return silva_tax(path, ranks)

    for title, seq in fasta(paths[0]):
        acc, path = title.split(None, 1)
        ancestry, sep, _ = path.rpartition(";")
        key = (
            ancestry + sep
            if sep and (path.startswith("Eukaryota;") or ancestry.count(";") >= 6)
            else path
        )
        yield acc, lineage(key), seq, title


@lru_cache(maxsize=32768)
def tax_info(tax: str) -> tuple[str, str]:
    """Validate repeated lineages once, independently of the per-record ID."""
    if not tax.isascii() or not HEADER.fullmatch(f"x;tax={tax};"):
        raise ValueError(f"Invalid SINTAX taxonomy: {tax}")
    return tax.partition(",")[0][2:], "d" + "".join(re.findall(r",([a-z]):", tax))


def write_block(stream, checksum, data: bytes) -> None:
    checksum.update(data)
    stream.write(data)


def write_batches(
    records: Iterable[Record], target: Path, lookup: Path, db: str, threads: int, progress=None
) -> dict:
    """Overlap formatting with at most one outstanding batch per output stream."""
    counts = Counter()
    seen = set()
    bases = 0
    fa_hash, map_hash = hashlib.sha256(), hashlib.sha256()
    rows = []
    mapping = io.StringIO()
    table = csv.writer(mapping, delimiter="\t", lineterminator="\n")
    table.writerow(["id", "source_header"])
    start = time.monotonic()
    last = last_refresh = start
    task = progress.add_task(db, total=N[db]) if progress else None
    # Close the pool before either stream, including on errors and Ctrl-C.
    with (
        (
            gzip.open(target, "wb", compresslevel=4)
            if target.suffix == ".gz"
            else target.open("wb")
        ) as fa,
        gzip.open(lookup, "wb", compresslevel=3) as meta,
        (
            ThreadPoolExecutor(max_workers=min(threads - 1, 2)) if threads > 1 else nullcontext()
        ) as pool,
    ):
        pending = []

        def drain():
            for future in pending:
                future.result()
            pending.clear()

        def flush():
            drain()
            for stream, checksum, data in (
                (fa, fa_hash, "".join(rows).encode("ascii")),
                (meta, map_hash, mapping.getvalue().encode("utf-8")),
            ):
                if pool:
                    pending.append(pool.submit(write_block, stream, checksum, data))
                else:
                    write_block(stream, checksum, data)
            rows.clear()
            mapping.seek(0)
            mapping.truncate()

        for i, (ref, tax, seq, title) in enumerate(records, 1):
            if not DNA.fullmatch(seq):
                raise ValueError(f"Invalid DNA at row {i} ({ref}). No rows silently skipped.")
            if ref in seen:
                ref = f"{ref}_row{i}"
            if ref in seen or not ref.isascii() or not re.fullmatch(r"[^;\s]+", ref):
                raise ValueError(f"Invalid or duplicate ID at row {i}: {ref!r}")
            seen.add(ref)
            counts[tax_info(tax)] += 1
            rows.append(f">{ref};tax={tax};\n{seq}\n")
            table.writerow([ref, title])
            bases += len(seq)
            if len(rows) == BATCH_SIZE:
                flush()
                now = time.monotonic()
                if progress and now - last_refresh >= 0.2:
                    progress.update(task, completed=i, refresh=True)
                    last_refresh = now
                if now - last >= 10:
                    LOG.info(
                        "PROGRESS db=%s records=%d/%d rate=%.0f/s", db, i, N[db], i / (now - start)
                    )
                    last = now
        if rows:
            flush()
        drain()
    check(len(seen) == N[db], f"Expected {N[db]} records, got {len(seen)}")
    if progress:
        progress.update(task, completed=len(seen), refresh=True)
    domains, ranks, euk = Counter(), Counter(), Counter()
    for (domain, codes), count in counts.items():
        domains[domain] += count
        for code in codes:
            ranks[code] += count
        if domain == "Eukaryota":
            euk["domain_only" if len(codes) == 1 else "deeper"] += count
    if db in DOMAINS:
        check(domains == DOMAINS[db], f"Unexpected domain counts {domains}")
    if db == "silva144":
        check(euk["deeper"] > 0, "No Eukaryota ranks matched the FASTA. Check SILVA rank table.")
    return {
        "records": len(seen),
        "bases": bases,
        "domains": domains,
        "ranks": ranks,
        "eukaryota": euk,
        "uncompressed_sha256": fa_hash.hexdigest(),
        "filename": target.name,
        "headers_uncompressed_sha256": map_hash.hexdigest(),
        "headers_filename": lookup.name,
    }


def hashes(paths: list[Path], threads: int, *, decompress: bool = False) -> list[str]:
    def compute(path: Path) -> str:
        return digest(path, decompress=decompress)

    if threads == 1:
        return list(map(compute, paths))
    with ThreadPoolExecutor(max_workers=min(len(paths), threads)) as pool:
        return list(pool.map(compute, paths))


def output_names(db: str, compress: bool, *, flat: bool = False) -> tuple[str, str]:
    stem = "SILVA_144_SSURef_NR99" if flat and db == "silva144" else db
    return stem + ".sintax.fa" + (".gz" if compress else ""), db + ".headers.tsv.gz"


def convert(
    records: Iterable[Record],
    db: str,
    stage: Path,
    compress: bool,
    threads: int = 2,
    console=None,
    *,
    flat: bool = False,
) -> tuple[Path, dict]:
    target, lookup = (stage / name for name in output_names(db, compress, flat=flat))
    start = time.monotonic()
    bar = (
        Progress(
            "{task.description}",
            BarColumn(),
            "{task.completed:,}/{task.total:,}",
            "{task.percentage:>5.1f}%",
            TimeRemainingColumn(),
            console=console,
            auto_refresh=False,
        )
        if console
        else nullcontext()
    )
    with bar as progress:
        stats = write_batches(records, target, lookup, db, threads, progress)
    elapsed = time.monotonic() - start
    LOG.info(
        "WRITE_DONE records=%d bases=%d seconds=%.2f rate=%.0f/s",
        stats["records"],
        stats["bases"],
        elapsed,
        stats["records"] / max(elapsed, 1e-9),
    )
    start = time.monotonic()
    actual = hashes([target, lookup], threads, decompress=True)
    check(actual[0] == stats["uncompressed_sha256"], "FASTA readback mismatch")
    check(actual[1] == stats["headers_uncompressed_sha256"], "Header mapping readback mismatch")
    LOG.info("VERIFY_DONE files=2 seconds=%.2f FASTA=OK headers=OK", time.monotonic() - start)
    return target, stats


def rank_table(path, fetch):
    if path.is_file():
        return path
    check(fetch, f"Missing {path}. Use --fetch-ranks or download {RANK_URL}")
    check(path.suffix == ".gz", "Use a .gz path when downloading the SILVA rank table")
    path.parent.mkdir(parents=True, exist_ok=True)
    LOG.info("[RANKS] Fetching SILVA 144 SSU ranks")
    with tempfile.TemporaryDirectory(dir=path.parent) as d:
        temp = Path(d) / RANKS
        try:
            with urllib.request.urlopen(RANK_URL, timeout=30) as src, temp.open("wb") as out:
                shutil.copyfileobj(src, out)
            load_ranks(temp)
        except (OSError, ValueError, EOFError) as e:
            raise ValueError(f"{e}. Save {RANK_URL} as {path}, then retry.") from e
        check(not path.exists(), f"Rank file appeared during download: {path}")
        temp.rename(path)
    return path


def sources(args):
    if args.db == "silva144":
        p = args.silva.expanduser().resolve()
        check(p.is_file(), f"Missing {p}")
        ranks = (args.ranks or p.with_name(RANKS)).expanduser().resolve()
        check(ranks != p and ranks.name != p.name, "Use distinct names for the rank map and FASTA")
        return all_silva, [p, rank_table(ranks, args.fetch_ranks)]
    if args.db == "gtdb232":
        return all_gtdb, [
            args.raw / name
            for name in (
                "ssu_all_r232.fna.gz",
                "ar53_taxonomy_r232.tsv.gz",
                "bac120_taxonomy_r232.tsv.gz",
            )
        ]
    return longest_gtdb, [
        args.selected / "inputs/unique.fa",
        args.selected / "longest_contig/representatives.tsv",
    ]


INPUT_HELP = f"""Reference inputs (UTF-8, FASTA or tab-separated text)

silva144
  --silva  {SILVA}
  --ranks  {RANKS} beside the FASTA by default
  FASTA example
    >X.1 Bacteria;K;P;C;O;F;G;organism
    AUCGN
  Bacteria and Archaea use d,k,p,c,o,f,g. Eukaryota uses full ancestry
  from the rank table (lineage, numeric ID, rank). No species inferred.

gtdb232
  --raw directory with ssu_all_r232.fna.gz, ar53_taxonomy_r232.tsv.gz
  and bac120_taxonomy_r232.tsv.gz. Match the genome before '~' to the
  first TSV field. The second field holds ranks d,p,c,o,f,g,s.

gtdb232_longest
  --selected directory with inputs/unique.fa and
  longest_contig/representatives.tsv (id, uid, ssu_bp, genome, locus,
  location, tax_gtdb). UID and length must match in order.

Preserve order after the GTDB exclusions. Repeated IDs gain _rowN (1-based).
Normalize case and U to T. Empty sequences, gaps, invalid IUPAC bases,
unresolved ID collisions and unexpected release counts stop the build.
Output example
  >X.1;tax=d:Bacteria,k:K,p:P,c:C,o:O,f:F,g:G;
  ATCGN"""

DEFAULT_HELP = f"""Defaults and integrity checks

Database    silva144 (905,628 rows). Filtered all-copy R232 has 1,132,910 rows.
            gtdb232_longest only formats the existing 201,010-row subset.
Selection   Exclude 21 R232 sequences tied across lineages at maximum contig length.
            SILVA keeps all records. No further filtering or classification.
Network     Offline unless --fetch-ranks is used with a missing SILVA map.
Threads     2 by default. One formats while another writes both files.
            At 3, each file has its own writer. Higher limits add no workers.
            Use 1 for serial execution. Batches hold {BATCH_SIZE:,} records.
            Unique IDs and the GTDB genome lookup also consume memory.
Output      Current directory, then <db>/<db>.sintax.fa (plain by default),
            <db>.headers.tsv.gz (id, source_header) and summary.json.
            --flat writes directly in --out using <db>.summary.json.
            SILVA 144 with --flat writes SILVA_144_SSURef_NR99.sintax.fa.
            --gzip compresses FASTA at level 4. Mapping uses level 3.
Validation  Check release hashes, record and domain counts, then read back
            both outputs and compare SHA-256 of the uncompressed contents.
Restart     Append build_sintax.log. Publish only verified files.
            Restart incomplete builds from the beginning. Use a different
            --out for a completed build. Existing outputs are never replaced."""

EXAMPLES = """Examples
  python3 build_sintax.py --db silva144 --flat --fetch-ranks -t 2
  python3 build_sintax.py --db silva144 --fetch-ranks -t 2
  python3 build_sintax.py --db gtdb232 --raw ../raw --gzip -t 3 -o build
  python3 build_sintax.py --db gtdb232_longest --selected ./no_ties_201010

Optional terminal styling
  python3 -m pip install rich rich-argparse"""


def parse_args(argv=None) -> argparse.Namespace:
    root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(
        description=__doc__
        + "\nExclude 21 tied GTDB SSUs, retain all SILVA records. Write FASTA, header map and summary.json.",
        formatter_class=HelpFormatter,
        epilog=EXAMPLES,
        allow_abbrev=False,
        add_help=False,
    )
    src = parser.add_argument_group("Reference inputs")
    src.add_argument(
        "--db", choices=list(N), default="silva144", help="Source collection (default silva144)."
    )
    src.add_argument(
        "-i",
        "--silva",
        type=Path,
        metavar="FASTA",
        help="SILVA 144 SSURef NR99 trunc FASTA (default raw/ in repository).",
    )
    src.add_argument(
        "--ranks", type=Path, metavar="TSV", help=f"SILVA rank map (default {RANKS} beside FASTA)."
    )
    src.add_argument(
        "--fetch-ranks",
        action="store_true",
        help="Download the SILVA rank map if missing (default offline).",
    )
    src.add_argument(
        "--raw",
        type=Path,
        metavar="DIR",
        help="R232 SSU and taxonomy files (default ../raw relative to script).",
    )
    src.add_argument(
        "--selected",
        type=Path,
        metavar="DIR",
        help="Existing GTDB subset (default ../no_ties_201010 relative to script).",
    )
    opt = parser.add_argument_group("Output and execution")
    opt.add_argument(
        "-o",
        "--out",
        type=Path,
        metavar="DIR",
        default=Path.cwd(),
        help="Output root for results and build_sintax.log (default current directory).",
    )
    opt.add_argument(
        "--flat",
        action="store_true",
        help="Write files directly in --out with <db>.summary.json (default use a <db>/ subdirectory).",
    )
    opt.add_argument("--gzip", action="store_true", help="Compress FASTA (default plain .fa).")
    opt.add_argument(
        "-t",
        "--threads",
        type=int,
        default=2,
        metavar="N",
        help="Concurrency limit for writing and checks (default 2, serial 1, effective maximum 3).",
    )
    info = parser.add_argument_group("Help")
    info.add_argument("-h", "--help", action="help", help="Show this help and exit.")
    info.add_argument(
        "--help_input",
        action="version",
        version=INPUT_HELP,
        help="Show file names, fields and examples.",
    )
    info.add_argument(
        "--help_default",
        action="version",
        version=DEFAULT_HELP,
        help="Explain defaults, validation and restart.",
    )
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error("--threads must be positive")
    if args.db != "silva144" and (args.silva or args.ranks or args.fetch_ranks):
        parser.error("--silva, --ranks and --fetch-ranks require --db silva144")
    if args.db != "gtdb232" and args.raw:
        parser.error("--raw requires --db gtdb232")
    if args.db != "gtdb232_longest" and args.selected:
        parser.error("--selected requires --db gtdb232_longest")
    args.silva = args.silva or root / "raw" / SILVA
    args.raw = (args.raw or root / "raw").expanduser()
    args.selected = (args.selected or root / "no_ties_201010").expanduser()
    args.out = args.out.expanduser().resolve()
    return args


def setup_log(path: Path):
    console = None
    handlers = [logging.FileHandler(path, encoding="utf-8")]
    if not os.path.samestat(os.fstat(2), path.stat()):
        if Console and sys.stderr.isatty() and "NO_COLOR" not in os.environ:
            console = Console(stderr=True, width=min(shutil.get_terminal_size().columns, 108))
            handlers.append(RichHandler(console=console, show_path=False, show_time=False))
        else:
            handlers.append(logging.StreamHandler())
    logging.basicConfig(
        format="%(asctime)s %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        level=logging.INFO,
        handlers=handlers,
        force=True,
    )
    return console


def publish_flat(stage: Path, final: Path, names: tuple[str, ...]) -> None:
    """Link verified files without replacing existing paths. Publish the summary last."""
    created = []
    try:
        for name in names:
            os.link(stage / name, final / name)
            created.append(name)
    except (OSError, KeyboardInterrupt):
        for name in reversed(created):
            dest = final / name
            if dest.exists() and dest.samefile(stage / name):
                dest.unlink()
        raise


def build(args: argparse.Namespace, console) -> dict:
    db = args.db
    final = args.out if args.flat else args.out / db
    summary = f"{db}.summary.json" if args.flat else "summary.json"
    names = (*output_names(db, args.gzip, flat=args.flat), summary)
    for dest in [final / name for name in names] if args.flat else [final]:
        check(
            not dest.is_symlink() and not dest.exists(),
            f"Output already exists: {dest}. Use a new --out to rebuild.",
        )
    start = time.monotonic()
    generator, paths = sources(args)
    for path in paths:
        check(path.is_file(), f"Missing input: {path}")
        LOG.info("INPUT %s", path)
    values = hashes(paths, args.threads)
    for index, (path, value) in enumerate(zip(paths, values, strict=True)):
        key = (SILVA, RANKS)[index] if db == "silva144" else path.name
        if key in SHA:
            check(value == SHA[key], f"Input differs from verified release: {path}")
    LOG.info("INPUT_DONE files=%d seconds=%.2f", len(paths), time.monotonic() - start)

    # A paired FASTA and header map cannot safely resume mid-stream.
    with tempfile.TemporaryDirectory(dir=args.out, prefix=f".{db}-") as d:
        stage = Path(d)
        if not args.flat:
            stage = stage / db
            stage.mkdir()
        target, stats = convert(
            generator(paths), db, stage, args.gzip, args.threads, console, flat=args.flat
        )
        stats["sources"] = dict(zip((p.name for p in paths), values, strict=True))
        (stage / summary).write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")
        if args.flat:
            publish_flat(stage, final, names)
        else:
            check(
                not final.is_symlink() and not final.exists(), "Output appeared during conversion"
            )
            stage.rename(final)
    LOG.info("TASK_DONE db=%s fasta=%s domains=%s", db, final / target.name, dict(stats["domains"]))
    if db == "silva144":
        LOG.info(
            "EUKARYOTA domain_only=%d deeper=%d",
            stats["eukaryota"]["domain_only"],
            stats["eukaryota"]["deeper"],
        )
    return stats


def main(argv=None) -> int:
    start = time.monotonic()
    args = parse_args(argv)
    try:
        args.out.mkdir(exist_ok=True, parents=True)
        console = setup_log(args.out / "build_sintax.log")
        LOG.info(
            "TASK_START db=%s records=%d format=%s threads=%d writer_threads=%d out=%s",
            args.db,
            N[args.db],
            "gzip" if args.gzip else "plain",
            args.threads,
            min(args.threads - 1, 2),
            args.out,
        )
        stats = build(args, console)
    except KeyboardInterrupt:
        LOG.error("TASK_FAIL db=%s interrupted elapsed=%.2fs", args.db, time.monotonic() - start)
        return 130
    except (OSError, ValueError, KeyError, IndexError, EOFError, csv.Error) as exc:
        LOG.error("TASK_FAIL db=%s elapsed=%.2fs error=%s", args.db, time.monotonic() - start, exc)
        return 1
    elapsed = time.monotonic() - start
    LOG.info(
        "RUN_SUMMARY db=%s records=%d elapsed=%.2fs rate=%.0f/s",
        args.db,
        stats["records"],
        elapsed,
        stats["records"] / max(elapsed, 1e-9),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
