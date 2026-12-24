"""Offline tests for the standalone runner. The test double never produces a real ARB."""

import fcntl
import gzip
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import build_longest as runner

SCRIPT = Path(runner.__file__).resolve()

# Stand in for a SINA alignment only. A deliberately short final batch tests rounding.
STUB = r"""
import gzip
import sys
from pathlib import Path
if sys.argv[1:] == ['--version']:
    print('SINA 1.7.2')
    sys.exit(0)
assert sys.argv[1:3] == ['--threads', '7']
print('verbose tool message')
query = Path(sys.argv[sys.argv.index('-i')+1])
output = sys.argv[sys.argv.index('-o')+1]
with gzip.open(output, 'wt') as f:
    for line in query.read_text().splitlines():
        print(line if line.startswith('>') else line.ljust(12,'-'),file=f)
"""


class RunnerTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.log = self.root / "build_longest.log"

    def cli(self, *args, **kwargs):
        return subprocess.run(
            [sys.executable, str(SCRIPT), *args],
            cwd=self.root,
            text=True,
            stdout=subprocess.PIPE,
            timeout=10,
            check=False,
            **kwargs,
        )

    def test_cli_rejects_invalid_arguments_before_creating_outputs(self):
        for args in [
            ("--threads", "0"),
            ("-t", "-2"),
            ("-t", "2.5"),
            ("--prepare-only", "--probe-only"),
        ]:
            self.assertEqual(self.cli(*args, stderr=subprocess.PIPE).returncode, 2)
        self.assertEqual(list(self.root.iterdir()), [])

    def test_conflicting_build(self):
        with (self.root / ".lock").open("w") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            result = self.cli("--prepare-only", "--out", str(self.root), stderr=subprocess.PIPE)
        self.assertEqual(result.returncode, 1)
        self.assertIn("Another build", result.stderr)

    def test_redirect_to_same_log_and_append(self):
        for _ in range(2):
            with self.log.open("a") as output:
                result = self.cli("--prepare-only", stderr=output)
            self.assertEqual(result.returncode, 1)
        text = self.log.read_text()
        self.assertEqual(text.count("[START]"), 2)
        self.assertEqual(text.count("[ERROR]"), 2)
        self.assertNotIn("[DONE]", text)

    def test_missing_sina_custom_log(self):
        result = self.cli(
            "--log", "logs/run.log", env={**os.environ, "PATH": ""}, stderr=subprocess.PIPE
        )
        self.assertEqual(result.returncode, 1)
        self.assertIn("SINA 1.7.2 missing", result.stderr)
        self.assertEqual(result.stderr, (self.root / "logs/run.log").read_text())

    def test_child_failure_keeps_detailed_log(self):
        path = self.root / "align.log"
        with self.assertRaisesRegex(ValueError, "align.log"):
            runner.Sina("/bin/false", 3).run(path, "-i", "query.fa")
        self.assertIn("exit=1", path.read_text())
        self.assertIn("--threads 3", path.read_text())

    @patch.multiple(runner, WIDTH=12, PROBE_SIZE=2, N=7, BATCH_SIZE=3)
    @patch.object(runner, "probe", return_value=runner.FIELD_MODE)
    def test_threads_progress_and_restart(self, _probe):
        exe = self.root / "sina"
        exe.write_text("#!" + sys.executable + "\n" + STUB)
        exe.chmod(0o700)
        with patch.dict(os.environ, PATH=str(self.root)):
            sina = runner.Sina.detect(7)
        (self.root / "unique.fa").write_text("".join(f">U{i}\n{'A' * i}\n" for i in range(1, 8)))
        args = (sina, self.root, self.root / "template.arb", self.root, False)
        with self.assertLogs(runner.LOG, level="INFO") as first:
            records, mode = runner.align_all(*args)
        self.assertEqual((len(records), mode), (7, runner.FIELD_MODE))
        text = "\n".join(first.output)
        self.assertIn("[ALIGN 02/02] Done | 7/7 (100.0%)", text)
        self.assertIn("alignment ETA", text)
        self.assertNotIn("verbose tool message", text)
        self.assertIn("verbose tool message", (self.root / "part_01/align.log").read_text())
        with patch.object(
            runner.Sina, "run", side_effect=AssertionError("Unexpected re-alignment")
        ):
            with self.assertLogs(runner.LOG, level="INFO") as second:
                self.assertEqual(runner.align_all(*args), (records, mode))
            text = "\n".join(second.output)
            self.assertEqual(text.count("Reused"), 2)
            self.assertNotIn("ETA", text)
            with gzip.open(self.root / "part_01/aligned.fa.gz", "wt") as f:
                f.write(">U3\nCCC---------\n")
            with self.assertRaisesRegex(ValueError, "base mismatch"):
                runner.align_all(*args)

    def test_heartbeat(self):
        with patch.object(subprocess, "Popen") as popen:
            child = popen.return_value.__enter__.return_value
            child.wait.side_effect = [subprocess.TimeoutExpired("sina", 300), 0]
            with self.assertLogs(runner.LOG, level="INFO") as events:
                runner.Sina("sina", 4).run(self.root / "search.log", "--search")
            self.assertIn("[RUNNING]", events.output[0])
            self.assertEqual(popen.call_args.args[0], ["sina", "--threads", "4", "--search"])
            child.wait.assert_called_with(timeout=300)

    def test_reference_export(self):
        import json
        from unittest.mock import patch

        import build_sintax as fmt

        source = self.root / "inputs"
        source.mkdir()
        (source / "unique.fa").write_text(">U1\nATG\n>U2\nCCG\n")
        selected = self.root / "longest_contig"
        selected.mkdir()
        tax = "d__Bacteria;p__P;c__C;o__O;f__F;g__G;s__G x"
        table = selected / "representatives.tsv"
        table.write_text(
            "id\tuid\tgenome\tlocus\tlocation\tssu_bp\ttax_gtdb\tlineages_at_max_length\n"
            + "".join(f"R{i}\tU{i}\tgen\tlocus\tloc\t3\t{tax}\t1\n" for i in [1, 2])
        )
        with (
            patch.object(runner, "N", 2),
            patch.dict(fmt.N, gtdb232_longest=2),
            patch.dict(fmt.DOMAINS, gtdb232_longest={"Bacteria": 2}),
        ):
            runner.export_references(self.root, source, 2)
            runner.export_references(self.root, source, 2)
            dest = self.root / "references"
            self.assertEqual(json.loads((dest / "verified.json").read_text())["records"], 2)
            (dest / "gtdb232_longest.sintax.fa").write_text("damaged")
            with self.assertRaisesRegex(ValueError, "Incorrect cached"):
                runner.export_references(self.root, source, 2)

    def test_cache_excludes_middle_uid(self):
        old = self.root / "old"
        src = self.root / "inputs"
        src.mkdir()
        (old / "inputs").mkdir(parents=True)
        (old / "work").mkdir()
        (old / "work/template.arb").write_bytes(b"mock")
        seqs = [("U1", "TT"), ("U2", "GG"), ("U3", "CC"), ("U4", "AA")]
        (old / "inputs/unique.fa").write_text("".join(f">{k}\n{s}\n" for k, s in seqs))
        (src / "unique.fa").write_text("".join(f">{k}\n{s}\n" for k, s in seqs if k != "U2"))
        for i, chunk in enumerate([seqs[:1], seqs[1:3], seqs[3:]]):
            folder = old / f"work/part_{i:02}"
            folder.mkdir()
            with gzip.open(folder / "aligned.fa.gz", "wt") as f:
                for k, s in chunk:
                    f.write(f">{k}\n{s}--\n")
        with (
            patch.multiple(
                runner, N=3, EXCLUDED={"U2": "mock"}, PROBE_SIZE=1, BATCH_SIZE=2, WIDTH=4
            ),
            patch.object(
                runner,
                "sha",
                return_value="e9f0988b60b8bbbe2e7f8420e9f3b06e8bfa655a8f69f8a7aaf2910f3a143c57",
            ),
        ):
            out = runner.import_cache(old, src, runner.sha(None), False)
            self.assertEqual(set(out), {"U1", "U3", "U4"})
            with gzip.open(old / "work/part_01/aligned.fa.gz", "wt") as f:
                f.write(">U2\nGG--\n")
            with self.assertRaisesRegex(ValueError, "unaligned"):
                runner.import_cache(old, src, runner.sha(None), False)
            self.assertFalse((old / "work/part_01/missing.ids").exists())


if __name__ == "__main__":
    unittest.main()
