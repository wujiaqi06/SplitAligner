"""Exercise provenance against pipes, replaced paths and byte-sensitive inputs."""
import codecs
import errno
import hashlib
import json
import os
import shutil
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import time
import unittest


CLI = sys.argv[1]
TREE = b"(A:1,B:2);"


class InputContract(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.ref = self.root / "reference"
        self.ref.write_bytes(TREE)
        self.out = self.root / "out"

    def args(self, rows, truth=False, out=None):
        return [CLI, "--reference", str(self.ref), "--taxa" if truth else "--genes", str(rows),
                "--scope", "truth" if truth else "full", "--out", str(out or self.out)]

    def check_digest(self, entry, data):
        self.assertEqual((entry["bytes"], entry["sha256"]),
                         (len(data), hashlib.sha256(data).hexdigest()))

    def check_record_failure(self, data, line, gene_id, cause, *, prefix=False, truth=False):
        args = self.args("-", truth=truth)
        if prefix:
            args += ["--gene-format", "prefix-newick"]
        result = subprocess.run(args, input=data, capture_output=True, timeout=10)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(self.out.exists())
        stage, = self.root.glob("." + self.out.name + ".staging.*")
        failure = json.loads((stage / "FAILED.json").read_bytes())
        self.assertEqual(failure["status"], "FAILED")
        identity = json.dumps(gene_id, ensure_ascii=False) if gene_id is not None else "<unavailable>"
        self.assertIn(f'input "-", line {line}, gene {identity}: ', failure["error"])
        self.assertIn(cause, failure["error"])
        # Native Windows text streams use CRLF; compare the same diagnostic text.
        self.assertEqual(result.stderr.decode("utf-8").replace("\r\n", "\n"),
                         "SplitAlignerFast: " + failure["error"] + "\n")
        self.assertFalse((stage / "manifest.json").exists())

    def test_unknown_taxon_on_first_physical_line(self):
        self.check_record_failure(b"first_gene\t(A:1,Q:2);\n", 1, "first_gene", "unknown taxon: Q")

    def test_physical_lines_include_bom_blanks_and_newick_comments(self):
        rows = (codecs.BOM_UTF8 + b"\r\nfirst_gene\t[before](A:1,B:2)[after];\r\n"
                b" \t\r\nsecond_gene\t(A:1,Q:2);")
        self.check_record_failure(rows, 4, "second_gene", "unknown taxon: Q")

    def test_quoted_unicode_gene_id_and_parser_cause_survive_json(self):
        name = 'gene "quoted" \\ `tick` \u57fa\u56e0'
        self.check_record_failure(name.encode() + b"\t(A:1,B:2)\n", 1, name,
                                  "missing Newick semicolon")

    def test_invalid_id_and_missing_separator_have_distinct_context(self):
        cases = [(b"bad\x01id\t" + TREE, "bad\x01id", "control character in gene ID"),
                 (b"\t" + TREE, "", "invalid gene ID"),
                 (b"no-separator", None, "gene line does not match explicit gene format"),
                 # Standalone comments were never accepted as gene records.
                 (b"# comment", None, "gene line does not match explicit gene format")]
        for i, (row, gene, cause) in enumerate(cases):
            with self.subTest(row=row):
                self.out = self.root / f"invalid-{i}"
                self.check_record_failure(b"\n" + row, 2, gene, cause)

    def test_prefix_numeric_failure_keeps_record_context(self):
        self.check_record_failure(b"first(A:1,B:2);\n\noverflow(A:1e999,B:2);\n",
                                  3, "overflow", "numeric range: 1e999", prefix=True)

    def test_duplicate_id_names_the_failing_record(self):
        self.check_record_failure(b"same\t" + TREE + b"\n\nsame\t" + TREE,
                                  3, "same", "duplicate gene ID: same")

    def test_prefix_trims_only_outer_ascii_whitespace(self):
        cases = [(b"g1 ", "g1"), (b" \tg 1\t\v\f ", "g 1"),
                 (" \u3000gene\u3000 ".encode(), "\u3000gene\u3000")]
        for i, (prefix, expected) in enumerate(cases):
            with self.subTest(prefix=prefix):
                self.out = self.root / f"prefix-{i}"
                rows = prefix + TREE + b"\r\n"
                result = subprocess.run(self.args("-") + ["--gene-format", "prefix-newick"],
                                        input=rows, capture_output=True, timeout=10)
                self.assertEqual(result.returncode, 0, result.stderr)
                for filename in ("matrix.tsv", "raw_states.tsv"):
                    self.assertEqual((self.out / filename).read_text(encoding="utf-8")
                                     .splitlines()[1].split("\t")[0], expected)
                self.assertEqual((self.out / "genes.tsv").read_text(encoding="utf-8")
                                 .splitlines()[1].split("\t")[1], expected)
                manifest = json.loads((self.out / "manifest.json").read_bytes())
                self.check_digest(manifest["inputs"][1], rows)

    def test_prefix_trim_rejects_empty_and_duplicate_ids(self):
        cases = [(b" \t" + TREE, 1, "", "invalid gene ID"),
                 (b"same" + TREE + b"\n same \t" + TREE,
                  2, "same", "duplicate gene ID: same"),
                 (b" gene id \t(A:1,Q:2);", 1, "gene id", "unknown taxon: Q"),
                 (b" gene\tid " + TREE, 1, "gene\tid", "control character in gene ID")]
        for i, (rows, line, gene, cause) in enumerate(cases):
            with self.subTest(rows=rows):
                self.out = self.root / f"invalid-prefix-{i}"
                self.check_record_failure(rows, line, gene, cause, prefix=True)

    def test_tsv_preserves_outer_spaces_as_identity(self):
        rows = b"gene\t" + TREE + b"\n gene \t" + TREE + b"\n"
        result = subprocess.run(self.args("-"), input=rows, capture_output=True, timeout=10)
        self.assertEqual(result.returncode, 0, result.stderr)
        ids = [line.split("\t")[0] for line in
               (self.out / "matrix.tsv").read_text(encoding="utf-8").splitlines()[1:]]
        self.assertEqual(ids, ["gene", " gene "])

    def test_empty_and_blank_inputs_fail_before_publication(self):
        for truth in (False, True):
            for i, rows in enumerate((b"", b"\n\n", codecs.BOM_UTF8 + b"\r\n \t\v\f\r\n")):
                with self.subTest(truth=truth, rows=rows):
                    self.out = self.root / f"empty-{truth}-{i}"
                    result = subprocess.run(self.args("-", truth=truth), input=rows,
                                            capture_output=True, timeout=10)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertFalse(self.out.exists())
                    stage, = self.root.glob("." + self.out.name + ".staging.*")
                    failure = json.loads((stage / "FAILED.json").read_bytes())
                    kind = "taxa" if truth else "gene-tree"
                    self.assertEqual(failure["status"], "FAILED")
                    self.assertEqual(failure["error"], f'No non-empty {kind} records found in input "-"')
                    self.assertEqual(result.stderr.decode("utf-8").replace("\r\n", "\n"),
                                     "SplitAlignerFast: " + failure["error"] + "\n")
                    self.assertFalse((stage / "manifest.json").exists())

    def test_truth_gene_with_no_retained_taxa_is_still_a_record(self):
        result = subprocess.run(self.args("-", truth=True), input=b"gene\n",
                                capture_output=True, timeout=10)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads((self.out / "manifest.json").read_bytes())["gene_count"], 1)

    def test_truth_taxon_error_names_its_record(self):
        self.check_record_failure(b"first\tA\tB\n\nsecond\tA\tQ\n",
                                  3, "second", "unknown taxon: Q", truth=True)

    def start_fifo(self, executable=None):
        if os.name == "nt":
            self.skipTest("POSIX FIFO/replacement probe; native publication covered by platform tests")
        fifo = self.root / (self.out.name + "-genes.fifo")
        os.mkfifo(fifo)
        argv = self.args(fifo)
        if executable is not None:
            argv[0] = str(executable)
        proc = subprocess.Popen(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        self.addCleanup(proc.communicate)
        self.addCleanup(proc.kill)
        # Opening the writer proves the CLI has consumed the reference and opened the rows.
        until = time.monotonic() + 10
        while proc.poll() is None and time.monotonic() < until:
            try:
                fd = os.open(fifo, os.O_WRONLY | os.O_NONBLOCK)
                return proc, fifo, os.fdopen(fd, "wb")
            except OSError as exc:
                if exc.errno != errno.ENXIO:
                    raise
                time.sleep(.01)
        self.fail("CLI did not reach the FIFO")

    def test_replacement_records_bytes_from_open_inputs(self):
        proc, fifo, stream = self.start_fifo()
        original = b"\r\nfirst\t" + TREE + b"\r\nsecond\t" + TREE
        with stream:
            self.ref.write_bytes(b"(C,D);")
            replacement = self.root / "replacement"
            replacement.write_bytes(b"never_read\t(C,D);\n")
            replacement.replace(fifo)
            stream.write(original)
        _, err = proc.communicate(timeout=10)
        self.assertEqual(proc.returncode, 0, err)
        manifest = json.loads((self.out / "manifest.json").read_bytes())
        self.assertEqual(manifest["gene_count"], 2)
        self.check_digest(manifest["inputs"][0], TREE)
        self.check_digest(manifest["inputs"][1], original)

    def test_stdin_bom_line_separators_and_final_newline(self):
        self.ref.write_bytes(codecs.BOM_UTF8 + TREE)
        name = "g\u2028x\u2029y"
        rows = codecs.BOM_UTF8 + name.encode() + b"\t" + TREE + b"\r\n\n"
        subprocess.run(self.args("-", out=str(self.out) + "/"),
                       input=rows, check=True, timeout=10)
        manifest = json.loads((self.out / "manifest.json").read_bytes())
        self.check_digest(manifest["inputs"][0], self.ref.read_bytes())
        self.check_digest(manifest["inputs"][1], rows)
        record, = (self.out / "mapping.jsonl").read_text(encoding="utf-8").splitlines()
        self.assertEqual(json.loads(record)["gene_id"], name)

    @unittest.skipIf(os.name == "nt", "Windows paths use UTF-16, not arbitrary POSIX filename bytes")
    def test_truth_raw_path_and_bom(self):
        data = codecs.BOM_UTF8 + b"\nfirst\tA\tB"
        raw = os.fsencode(self.root) + b"/taxa-\xff"
        try:
            with open(raw, "wb") as stream:
                stream.write(data)
        except OSError as exc:
            if sys.platform == "darwin" and exc.errno in (errno.EPERM, errno.EINVAL, errno.EILSEQ):
                self.skipTest("macOS filesystem rejects this non-UTF-8 filename")
            raise
        subprocess.run(self.args(os.fsdecode(raw), truth=True), check=True, timeout=10)
        entry = json.loads((self.out / "manifest.json").read_bytes())["inputs"][1]
        self.assertEqual(entry["path_bytes_hex"], raw.hex())
        self.check_digest(entry, data)
        self.assertIn("\tfirst\t", (self.out / "genes.tsv").read_text(encoding="utf-8"))

    def test_existing_publish_target_is_preserved_and_failure_is_locatable(self):
        proc, fifo, stream = self.start_fifo()
        with stream:
            self.out.mkdir()
            (self.out / "keep").write_bytes(b"another run")
            stream.write(b"gene\t" + TREE)
        _, err = proc.communicate(timeout=10)
        self.assertNotEqual(proc.returncode, 0)
        self.assertEqual([f.name for f in self.out.iterdir()], ["keep"])
        stage, = self.root.glob(".out.staging.*")
        self.assertIn(os.fsencode(stage), err)
        self.assertEqual(json.loads((stage / "FAILED.json").read_bytes())["status"], "FAILED")
        self.assertFalse((stage / "manifest.json").exists())

    def test_missing_output_parent(self):
        dest = self.root / "missing" / "out"
        result = subprocess.run(self.args("-", out=dest), input=b"", capture_output=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(os.fsencode(dest.parent), result.stderr)
        self.assertIn(b"parent directory", result.stderr)

    def test_manifest_hashes_executable_invoked_through_symlink(self):
        launcher = self.root / "linked-saf"
        try:
            launcher.symlink_to(Path(CLI).resolve())
        except OSError as exc:
            if os.name == "nt" and getattr(exc, "winerror", None) == 1314:
                self.skipTest("Windows symlink privilege unavailable")
            raise
        argv = self.args("-")
        argv[0] = str(launcher)
        subprocess.run(argv, input=b"gene\t" + TREE, check=True, timeout=10)
        manifest = json.loads((self.out / "manifest.json").read_bytes())
        self.assertEqual(manifest["binary_sha256"],
                         hashlib.sha256(Path(CLI).read_bytes()).hexdigest())

    def test_replacing_executable_path_does_not_rewrite_binary_identity(self):
        executable = self.root / "private-saf"
        shutil.copy2(CLI, executable)
        original_digest = hashlib.sha256(executable.read_bytes()).hexdigest()
        proc, fifo, stream = self.start_fifo(executable)
        with stream:
            replacement = self.root / "different-binary"
            replacement.write_bytes(b"not the running executable")
            replacement.replace(executable)
            stream.write(b"gene\t" + TREE)
        _, err = proc.communicate(timeout=10)
        self.assertEqual(proc.returncode, 0, err)
        manifest = json.loads((self.out / "manifest.json").read_bytes())
        self.assertEqual(manifest["binary_sha256"], original_digest)

    def test_publish_race_keeps_regular_file_and_dangling_symlink(self):
        for kind in ("file", "dangling_symlink"):
            with self.subTest(kind=kind):
                # Each race gets a new name; start_fifo waits until initial
                # output-path checks have completed, then blocks input reading.
                self.out = self.root / ("out-" + kind)
                proc, fifo, stream = self.start_fifo()
                with stream:
                    if kind == "file":
                        self.out.write_bytes(b"do not replace")
                    else:
                        self.out.symlink_to(self.root / "absent-target")
                    stream.write(b"gene\t" + TREE)
                _, err = proc.communicate(timeout=10)
                self.assertNotEqual(proc.returncode, 0, err)
                if kind == "file":
                    self.assertEqual(self.out.read_bytes(), b"do not replace")
                else:
                    self.assertTrue(self.out.is_symlink())
                    self.assertFalse((self.root / "absent-target").exists())
                self.assertIn(b"atomic no-overwrite publish", err)
                fifo.unlink()


if __name__ == "__main__":
    unittest.main(argv=[sys.argv[0]])
