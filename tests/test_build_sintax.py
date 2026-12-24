"""Offline tests for SSU FASTA formatting."""

import csv
import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import build_sintax as b


class FormatTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_silva_ranks(self):
        tax = b.silva_tax(
            "Bacteria;Bacillati;Cyanobacteriota;Cyanophyceae;Chloroplast;Incertae Sedis;Incertae Sedis;algal clone",
            {},
        )
        self.assertEqual(
            tax,
            "d:Bacteria,k:Bacillati,p:Cyanobacteriota,c:Cyanophyceae,o:Chloroplast,f:Incertae_Sedis,g:Incertae_Sedis",
        )
        self.assertNotIn("s:", tax)
        self.assertIn(
            "f:Mitochondria", b.silva_tax("Bacteria;A;B;C;D;Mitochondria;Incertae Sedis;label", {})
        )

    def test_variable_eukaryotic_paths(self):
        r = self.root / b.RANKS
        with gzip.open(r, "wt") as out:
            out.write("Eukaryota;A;B;\t12\tphylum\t\nEukaryota;A;B;C;D;\t18\tgenus\t\n")
        ranks = b.load_ranks(r)
        self.assertEqual(b.silva_tax("Eukaryota;A;B;C;D;free text", ranks), "d:Eukaryota,p:B,g:D")
        self.assertEqual(b.silva_tax("Eukaryota;Z;B;C;D;clone", ranks), "d:Eukaryota")

    def test_identical_records_and_short_sequences_retained(self):
        path = self.root / "test.fa"
        path.write_text(">same\naUn\n>same\naUn\n")
        results = ((h, "d:Bacteria,p:Bacillota_I", seq, h) for h, seq in b.fasta(path))
        with patch.dict(b.N, {"tiny": 2}):
            target, stats = b.convert(results, "tiny", self.root, False)
        self.assertEqual(stats["records"], 2)
        self.assertEqual([seq for _, seq in b.fasta(target)], ["ATN", "ATN"])
        self.assertIn("same_row2;", target.read_text())

    def test_gtdb_phylum_suffix(self):
        tax = b.gtdb_tax("d__Bacteria;p__Bacillota_I;c__C;o__O;f__F;g__G;s__G sp123")
        self.assertEqual(tax, "d:Bacteria,p:Bacillota_I,c:C,o:O,f:F,g:G,s:G_sp123")

    def test_archaeal_export(self):
        f = self.root / "input.fa"
        f.write_text(">A.1 Archaea;K;P;C;O;F;G;unknown isolate\nAUGC\n")
        ranks = self.root / "ranks.txt"
        ranks.write_text("Eukaryota;Test;\t10\tphylum\n")
        with patch.dict(b.N, {"tiny": 1}):
            db, stats = b.convert(b.all_silva([f, ranks]), "tiny", self.root, True)
        self.assertEqual(stats["domains"], {"Archaea": 1})
        self.assertEqual(
            list(b.fasta(db)), [("A.1;tax=d:Archaea,k:K,p:P,c:C,o:O,f:F,g:G;", "ATGC")]
        )

    def test_sintax_rank_order(self):
        self.assertTrue(b.HEADER.fullmatch("x;tax=d:Eukaryota,p:A,g:B;"))
        for tax in ("d:A,p:B,p:C", "d:A,g:B,c:C", "d:A,k:", "p:A", "d:A,p:B,C", "d:A,p:B C"):
            self.assertIsNone(b.HEADER.fullmatch("x;tax=" + tax + ";"))

    def test_single_and_multithreaded_checks(self):
        sample = [("U1", "d:Archaea", "AN", "U1"), ("U2", "d:Bacteria", "AN", "U2")]
        digests = []
        with patch.dict(b.N, {"tiny": 2}):
            for threads in (1, 4):
                out = self.root / str(threads)
                out.mkdir()
                target, stats = b.convert(sample, "tiny", out, threads == 4, threads)
                digests.append(stats["uncompressed_sha256"])
                self.assertEqual([seq for _, seq in b.fasta(target)], ["AN", "AN"])
        self.assertEqual(digests[0], digests[1])

    def test_multibatch_output_and_quoted_titles(self):
        records = [(str(i), "d:Bacteria,p:Test", "ACN", f'α\t"{i}"') for i in range(5)]
        with patch.dict(b.N, tiny=5), patch.object(b, "BATCH_SIZE", 2):
            for threads in (1, 2, 3, 4):
                dest = self.root / str(threads)
                dest.mkdir()
                target, stats = b.convert(iter(records), "tiny", dest, threads != 1, threads)
                self.assertEqual(
                    list(b.fasta(target)), [(f"{k};tax={t};", s) for k, t, s, h in records]
                )
                with b.textfile(dest / stats["headers_filename"]) as stream:
                    rows = list(csv.reader(stream, delimiter="\t"))
                self.assertEqual(
                    rows, [["id", "source_header"]] + [[k, h] for k, t, s, h in records]
                )
                self.assertEqual(stats["ranks"], {"d": 5, "p": 5})

    def test_release_guard_and_recovery(self):
        args = b.parse_args(
            [
                "--db",
                "silva144",
                "--silva",
                str(self.root / "custom.fa"),
                "--ranks",
                str(self.root / "ranks.tsv"),
                "-o",
                str(self.root),
            ]
        )
        args.ranks.write_text("Eukaryota;A;\t2\tphylum\n")
        args.silva.write_text(">ID Eukaryota;A;clone\nACG\n")
        dest = self.root / "silva144"
        with self.assertRaisesRegex(ValueError, "verified release"):
            b.build(args, None)
        with (
            patch.dict(b.SHA, {b.SILVA: b.digest(args.silva), b.RANKS: b.digest(args.ranks)}),
            patch.dict(b.N, silva144=1),
            patch.dict(b.DOMAINS, silva144={"Eukaryota": 1}),
        ):
            for error in (KeyboardInterrupt, OSError):
                with patch.object(b, "write_block", side_effect=error), self.assertRaises(error):
                    b.build(args, None)
                self.assertFalse(dest.exists())
                self.assertFalse(list(self.root.glob(".silva144-*")))
            stats = b.build(args, None)
            self.assertEqual(stats["eukaryota"]["deeper"], 1)
            before = (dest / "summary.json").read_bytes()
            with self.assertRaisesRegex(ValueError, "already exists"):
                b.build(args, None)
            self.assertEqual(before, (dest / "summary.json").read_bytes())

    def test_flat_silva_beside_inputs(self):
        root = self.root / "silva144"
        root.mkdir()
        fasta = root / b.SILVA
        with gzip.open(fasta, "wt") as out:
            out.write(">ID Eukaryota;A;clone\nACG\n")
        with gzip.open(root / b.RANKS, "wt") as out:
            out.write("Eukaryota;A;\t2\tphylum\n")
        (root / "summary.json").write_text("unrelated")
        (root / "original.arb.gz").write_bytes(b"preserve")
        before = {p: p.read_bytes() for p in root.iterdir()}
        args = b.parse_args(["--flat", "--fetch-ranks", "-i", str(fasta), "-o", str(root)])
        with (
            patch.dict(b.SHA, {b.SILVA: b.digest(fasta), b.RANKS: b.digest(root / b.RANKS)}),
            patch.dict(b.N, silva144=1),
            patch.dict(b.DOMAINS, silva144={"Eukaryota": 1}),
        ):
            b.build(args, None)
        self.assertEqual(
            {p.name for p in root.iterdir() if p not in before},
            {"SILVA_144_SSURef_NR99.sintax.fa", "silva144.headers.tsv.gz", "silva144.summary.json"},
        )
        self.assertEqual(
            (root / "SILVA_144_SSURef_NR99.sintax.fa").read_text(),
            ">ID;tax=d:Eukaryota,p:A;\nACG\n",
        )
        summary = json.loads((root / "silva144.summary.json").read_text())
        self.assertEqual(summary["filename"], "SILVA_144_SSURef_NR99.sintax.fa")
        with self.assertRaisesRegex(ValueError, "already exists"):
            b.build(args, None)
        self.assertEqual(before, {p: p.read_bytes() for p in before})

    def test_flat_publish_collision(self):
        stage = self.root / "stage"
        stage.mkdir()
        names = ("reference.fa", "lookup.tsv.gz", "summary.json")
        for name in names:
            (stage / name).write_text("new")
        (self.root / names[1]).write_text("existing")
        with self.assertRaises(FileExistsError):
            b.publish_flat(stage, self.root, names)
        self.assertFalse((self.root / names[0]).exists())
        self.assertEqual((self.root / names[1]).read_text(), "existing")
        self.assertFalse((self.root / names[2]).exists())

    def test_readback_detects_corruption_of_each_file(self):
        original = b.write_block
        for tag, message in [(b">", "FASTA"), (b"id", "Header mapping")]:

            def damage(stream, checksum, data, prefix=tag):
                original(stream, checksum, data)
                if data.startswith(prefix):
                    stream.write(b"corruption")

            with (
                patch.dict(b.N, tiny=1),
                patch.object(b, "write_block", side_effect=damage),
                self.assertRaisesRegex(ValueError, message + " readback mismatch"),
            ):
                b.convert([("x", "d:Bacteria", "ACT", "x")], "tiny", self.root, True, 3)

    def test_reject_invalid_rows_and_incomplete_output(self):
        for ref, tax, seq in [
            ("x", "d:A", ""),
            ("x", "d:A", "A-"),
            ("x y", "d:A", "T"),
            ("x", "d:A,p:B,p:C", "T"),
            ("x", "d:A;", "T"),
        ]:
            with (
                self.subTest(ref=ref, tax=tax, seq=seq),
                patch.dict(b.N, tiny=1),
                self.assertRaises(ValueError),
            ):
                b.convert([(ref, tax, seq, "x")], "tiny", self.root, False)
        with patch.dict(b.N, tiny=1), self.assertRaisesRegex(ValueError, "Expected 1"):
            b.convert([], "tiny", self.root, False)

    def test_silva_cache_preserves_rank_context(self):
        path = self.root / "silva.fa"
        path.write_text(
            ">one Eukaryota;A;species one\nAC\n>two Eukaryota;A;species two\nGC\n"
            ">three Bacteria;K;P;C;O;F;G\nAU\n>four Bacteria;K;P;C;O;F;G;species\nAC\n"
        )
        ranks = self.root / "ranks.tsv"
        for rank, code in [("phylum", "p"), ("genus", "g")]:
            ranks.write_text(f"Eukaryota;A;\t2\t{rank}\n")
            results = list(b.all_silva([path, ranks]))
            self.assertEqual([r[1] for r in results[:2]], [f"d:Eukaryota,{code}:A"] * 2)
            self.assertEqual(results[2][1], results[3][1])
            self.assertTrue(results[2][1].endswith("g:G"))

    def test_cli_standard_library_and_log(self):
        cmd = [sys.executable, "-S", str(Path(b.__file__).resolve())]
        for flag in ("--help", "--help_input", "--help_default"):
            result = subprocess.run([*cmd, flag], text=True, capture_output=True, check=True)
            self.assertIn("silva144", result.stdout)
        for opts in (["--threads", "0"], ["--db", "gtdb232", "--fetch-ranks"]):
            result = subprocess.run([*cmd, *opts], text=True, capture_output=True, check=False)
            self.assertEqual(result.returncode, 2)
        for _ in range(2):
            result = subprocess.run(
                [*cmd, "-i", str(self.root / "absent.fa"), "-o", str(self.root)],
                text=True,
                capture_output=True,
                check=False,
            )
            self.assertEqual(result.returncode, 1)
            self.assertEqual(result.stdout, "")
            self.assertIn("TASK_FAIL", result.stderr)
        log = (self.root / "build_sintax.log").read_text()
        self.assertEqual(log.count("TASK_FAIL"), 2)
        self.assertNotIn("TASK_DONE", log)
        self.assertNotIn("\x1b", log)

    def test_exclude_all_copies_without_renumbering(self):
        import hashlib

        a = self.root / "test.fa"
        a.write_text(">x~A\nACU\n>x~B\nAAA\n>x~C\nACT\n")
        t = self.root / "tax.tsv"
        t.write_text("x\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__G x\n")
        with (
            patch.object(b, "EXCLUDED_SSU", {hashlib.sha256(b"ACT").hexdigest()}),
            patch.object(b, "EXCLUDED_COPIES", 2),
        ):
            kept = list(b.all_gtdb([a, t]))
        self.assertEqual([(r[0], r[2]) for r in kept], [("R0000002", "AAA")])


if __name__ == "__main__":
    unittest.main()
