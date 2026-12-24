"""Boundary checks for selection, schemas and release distribution."""

import csv
import io
import json
import tarfile
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import audit_exclusions
import build_longest as arb
import build_sintax as fmt
import prepare_gtdb
import release


class TestReferences(unittest.TestCase):
    def test_cutoffs_and_actual_length(self):
        for domain, n in prepare_gtdb.MINIMUM.items():
            tax = "d__" + domain + ";p__P;c__C;o__O;f__F;g__G;s__G a"
            header = (
                "RS_GCF_12.1~CP1.1-#1 " + tax + " [location=2..100] [ssu_len=8] [contig_len={}]"
            )
            db = {"RS_GCF_12.1": tax}
            self.assertIsNone(prepare_gtdb.parse(header.format(10000), "A" * n, db))
            self.assertIsNone(prepare_gtdb.parse(header.format(10001), "A" * (n - 1), db))
            self.assertEqual(prepare_gtdb.parse(header.format(10001), "A" * n, db)[3], 10001)

    def test_only_ties_at_the_maximum_count(self):
        rows = [
            {"uid": "u", "id": str(i), "contig_bp": length, "tax_gtdb": tax}
            for i, (length, tax) in enumerate([(8, "X"), (8, "Y"), (10, "X"), (10, "X"), (10, "Y")])
        ]
        self.assertEqual(audit_exclusions.tied_groups(rows[:4]), {})
        self.assertEqual(audit_exclusions.tied_groups(rows), {"u": ("2", 5, 10, 2)})

    def test_schemas(self):
        row = {
            "genome": "G",
            "locus": "L",
            "location": "4..1530",
            "ssu_bp": "1538",
            "contig_bp": "50000",
            "tax_gtdb": "d__Bacteria",
            "acc": "ARB_X",
        }
        one = arb.meta_for(row, "sina_equals_v1")
        two = arb.meta_for(row, "sina_equals_v2")
        self.assertEqual(set(two) - set(one), {"version", "start", "stop"})
        self.assertEqual(one["full_name"], one["tax_gtdb"])
        self.assertEqual(len(one), 8)

    def test_frozen_table(self):
        with (Path(__file__).resolve().parents[1] / "data/excluded_ssu.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual(len(rows), 21)
        self.assertEqual(sum(int(r["eligible_copies"]) for r in rows), 95)
        self.assertEqual({r["uid"]: r["sha256"] for r in rows}, arb.EXCLUDED)
        self.assertEqual(set(arb.EXCLUDED.values()), fmt.EXCLUDED_SSU)

    def test_wrong_archive_member(self):
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / "a.tar.gz"
            with tarfile.open(f, "w:gz") as archive:
                entry = tarfile.TarInfo("../escape")
                entry.size = 4
                archive.addfile(entry, io.BytesIO(b"oops"))
            with self.assertRaises(ValueError):
                release.inspect(f, "x", None)

    def test_pack_verify_and_damage(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            refs = root / "references"
            refs.mkdir()
            # A synthetic header tests the archive layer, not ARB interoperability.
            db = root / "test.arb"
            db.write_bytes(b"binary version of the gbtum data file")
            report = root / "verified.json"
            report.write_text(
                json.dumps(
                    {
                        "sha256": arb.sha(db),
                        "records": arb.N,
                        "lca_field": "tax_gtdb",
                        "mode": "sina_equals_v1",
                    }
                )
            )
            g = refs / "gtdb232_longest.sintax.fa"
            g.write_text(">R0000001;tax=d:Archaea;\n" + "A" * 900 + "\n")
            (refs / "verified.json").write_text(
                json.dumps(
                    {"selection": arb.REP_SHA, "records": arb.N, "files": {g.name: arb.sha(g)}}
                )
            )
            silva = root / "silva.fa"
            silva.write_text(">A;tax=d:Archaea;\nAAGT\n")
            args = SimpleNamespace(arb=db, build=root, report=report, silva=silva, out=root / "out")
            with patch.dict(
                release.DOMAINS, {"silva144": {"Archaea": 1}, "gtdb232_longest": {"Archaea": 1}}
            ):
                release.pack(args)
                with self.assertRaises(ValueError):
                    release.pack(args)
                (args.out / "GTDB_R232_ARB.tar.gz").write_bytes(b"bad")
                with self.assertRaisesRegex(ValueError, "checksum"):
                    release.verify(args.out)


if __name__ == "__main__":
    unittest.main()
