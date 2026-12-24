"""Offline SINA interface tests. Only synthetic inputs and JSON stand-ins for ARB."""

import contextlib
import csv
import gzip
import io
import json
import os
import tempfile
import unittest
import zlib
from pathlib import Path
from unittest.mock import patch

import build_longest as b
import upgrade_r232_fields as u


class SimulatedSina:
    fault = None
    calls = 0

    def run(self, log, *args):
        self.calls += 1
        log.write_text("SINA finished.\n")
        if self.fault == log.name:
            log.write_text(
                "16:24:43 [ARB I/O] loadKey failed: sequence 'R0' not found\nSINA finished.\n"
            )

        def arg(key):
            return args[args.index(key) + 1]

        source = arg("-i")
        dest = arg("-o")
        if "--search" in args:
            assert arg("--lca-fields") == "tax_gtdb,full_name"
            with dest.open("w") as f:
                out = csv.writer(f)
                out.writerow(["name", "nearest_slv", "lca_tax_gtdb", "lca_full_name"])
                for uid, dna in b.fasta(source):
                    rec = next(
                        row
                        for row in json.loads(arg("--db").read_text())
                        if row["seq"].replace("-", "") == dna
                    )
                    nearest = ".".join(rec[k] for k in ["acc", "version", "start", "stop"])
                    out.writerow(
                        [
                            uid,
                            nearest + "~1.000",
                            rec["tax_gtdb"],
                            "wrong" if self.fault == "lca" else rec["full_name"],
                        ]
                    )
            return
        assert "--prealigned" in args
        if "--outtype" in args:
            entries = []
            with gzip.open(source, "rt") as f:
                for line in f:
                    if line.startswith(">"):
                        name, label = line[1:].strip().split(" ", 1)
                        entries.append({"name": name, "full_name": label})
                    elif line.startswith(";"):
                        # Match SINA 1.7.2: a colon does not delimit a FASTA attribute.
                        key, sep, val = line[1:].partition("=")
                        if sep:
                            entries[-1][key.strip()] = val.strip()
                    else:
                        entries[-1]["seq"] = line.strip()
            if self.fault == "missing":
                del entries[0]["tax_gtdb"]
            if self.fault == "changed":
                entries[0]["contig_bp"] = "555"
            if self.fault == "seq":
                entries[0]["seq"] = entries[0]["seq"][::-1]
            if self.fault == "acc":
                entries[0]["acc"] = "wrong"
            dest.write_text(json.dumps(entries))
            return
        records = json.loads(source.read_text())
        if "--select-file" in args:
            selection = arg("--select-file").read_text().splitlines()
            records = [r for r in records if r["name"] in selection]
        table = [args[i + 1] for i, k in enumerate(args) if k == "-o"][1]
        with gzip.open(dest, "wt") as f:
            for r in reversed(records):
                f.write(">" + r["name"] + "\n" + r["seq"] + "\n")
        with table.open("w") as f:
            w = csv.DictWriter(f, ["name", *arg("--fields").split(",")], extrasaction="ignore")
            w.writeheader()
            w.writerows(records)


class TestUpgrade(unittest.TestCase):
    def setUp(self):
        output = contextlib.redirect_stdout(io.StringIO())
        output.__enter__()
        self.addCleanup(output.__exit__, None, None, None)
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.base = self.root / u.BASE
        self.source = self.base / u.SOURCE
        self.output = self.root / u.TARGET
        self.report = self.base / "fields_v2_verified.json"
        table = self.base / "longest_contig/representatives.tsv"
        table.parent.mkdir(parents=True)
        rows, entries = [], []
        for i in range(6):
            domain = "d__Archaea" if i == 5 else "d__Bacteria"
            tax = domain + ";p__P;c__C;o__O;f__F;g__G;s__G sp" + str(i)
            row = {
                "id": f"R{i}",
                "uid": f"U{i}",
                "genome": "RS_GCF_A.1",
                "locus": "x-#1",
                "location": "complement(1..5)",
                "ssu_bp": "5",
                "contig_bp": "85000",
                "tax_gtdb": tax,
                "lineages_per_sequence": str(i + 1),
                "lineages_at_max_length": "1",
            }
            rows.append(row)
            entries.append(
                {
                    "name": row["id"],
                    "full_name": tax,
                    "acc": f"ARB_{i}",
                    "seq": "T" * i + "A" * (5 - i) + "---",
                }
            )
        with table.open("w") as f:
            w = csv.DictWriter(f, list(rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        self.rows = rows
        self.source.write_text(json.dumps(entries))
        self.digest = b.sha(self.source)
        self.sina = SimulatedSina()
        for mocked in [
            patch.multiple(b, REP_SHA=b.sha(table), N=6, WIDTH=8),
            patch.object(u, "DOMAINS", {"d__Archaea": 1, "d__Bacteria": 5}),
            patch.object(b.Sina, "detect", return_value=self.sina),
        ]:
            mocked.start()
            self.addCleanup(mocked.stop)
        (self.base / "verified.json").write_text(
            json.dumps(
                {
                    "records": 6,
                    "source_copies": 674060,
                    "columns": 8,
                    "sha256": self.digest,
                    "excluded_ssus": list(b.EXCLUDED),
                    "selection": {
                        "multiple_lineages_at_max_length": 0,
                        "sha256": {"representatives.tsv": b.REP_SHA},
                    },
                }
            )
        )

    def test_equals_and_no_fallback(self):
        enc = zlib.compress(b"AAAAA---")
        rec = b.record(self.rows[0], enc, b.FIELD_MODE).decode()
        self.assertIn("\n; tax_gtdb=d__Bacteria;", rec)
        self.assertIn("\n; gtdb_locus=x-#1\n", rec)
        with self.assertRaises(ValueError):
            b.record(self.rows[0], enc, "full_name")
        with self.assertRaises(ValueError):
            b.record(dict(self.rows[0], location="x\n; x=y"), enc, b.FIELD_MODE)

    def test_success_reordered_repeat(self):
        os.link(self.source, self.root / u.SOURCE)
        u.upgrade(self.root, 2, False)
        report = json.loads(self.report.read_text())
        self.assertEqual(report["sha256"], b.sha(self.output))
        self.assertEqual(self.digest, b.sha(self.source))
        self.assertEqual(self.digest, b.sha(self.root / u.SOURCE))
        self.assertEqual(len(json.loads(self.output.read_text())), 6)
        calls = self.sina.calls
        u.upgrade(self.root, 2, False)
        self.assertEqual(self.sina.calls, calls)

    def test_probe(self):
        with contextlib.redirect_stdout(io.StringIO()) as out:
            u.upgrade(self.root, 2, True)
        self.assertEqual(set(next(csv.reader(io.StringIO(out.getvalue())))), set(u.COLUMNS))
        self.assertFalse(self.output.exists())
        self.assertFalse(self.report.exists())

    def test_bad_readbacks_fail_closed(self):
        for fault in ("seq", "missing", "changed", "acc", "lca"):
            with self.subTest(fault=fault):
                self.sina.fault = fault
                with self.assertRaises(ValueError):
                    u.upgrade(self.root, 2, False)
                self.assertFalse(self.output.exists())
                self.assertFalse(self.report.exists())
                self.assertEqual(self.digest, b.sha(self.source))

    def test_loadkey_zero_exit_stops_publication(self):
        for log in ["export.log", "convert.log", "readback.log", "search.log"]:
            self.sina.fault = log
            with self.subTest(log=log), self.assertRaisesRegex(ValueError, "loadKey failed"):
                u.upgrade(self.root, 2, False)
            self.assertFalse(self.report.exists())
            self.assertFalse(self.output.exists())

    def test_local_coordinates_are_separate(self):
        u.upgrade(self.root, 2, False)
        for item in json.loads(self.output.read_text()):
            self.assertEqual((item["version"], item["start"], item["stop"]), ("1", "1", "5"))
            self.assertEqual(item["gtdb_location"], "complement(1..5)")
        self.assertEqual(json.loads(self.report.read_text())["loadkey_failures"], 0)

    def test_source_mismatch(self):
        self.source.write_text("changed")
        with self.assertRaisesRegex(ValueError, "checksum"):
            u.upgrade(self.root, 2, False)
        self.assertEqual(self.sina.calls, 0)

    def test_no_clobber(self):
        self.output.write_text("existing")
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            u.upgrade(self.root, 2, False)
        self.assertEqual(self.output.read_text(), "existing")

    def test_top_level_only(self):
        self.source.rename(self.root / u.SOURCE)
        u.upgrade(self.root, 2, False)
        self.assertTrue(self.output.exists())


if __name__ == "__main__":
    unittest.main()
