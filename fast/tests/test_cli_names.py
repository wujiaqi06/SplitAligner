"""The lowercase CLI and legacy saf entry point have the same public behavior.

Usage: python test_cli_names.py /path/to/splitalignerfast /path/to/saf
Pass .exe paths on Windows. The same checks apply to a build or install tree.
"""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


# Do not resolve symlinks: the names supplied by callers are part of the contract.
CLIS = tuple(Path(os.path.abspath(path)) for path in sys.argv[1:3])
REQUIRED_OUTPUTS = {
    "context.json", "matrix.tsv", "raw_states.tsv", "fusion_matrix.tsv",
    "fusion_cells.jsonl", "support.tsv", "support.nwk",
}


class CliNames(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if len(CLIS) != 2:
            raise AssertionError("Provide canonical and legacy executable paths")
        suffix = ".exe" if os.name == "nt" else ""
        expected = ("splitalignerfast" + suffix, "saf" + suffix)
        for cli, name in zip(CLIS, expected):
            if cli.name != name or not cli.is_file():
                raise AssertionError("Expected an existing {} executable: {}".format(name, cli))

    def setUp(self):
        self.tmp = TemporaryDirectory(prefix="fast cli name contract ")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.reference = self.root / "reference tree.nwk"
        self.genes = self.root / "gene trees.tsv"

    def run_cli(self, cli, output):
        return subprocess.run(
            [str(cli), "--reference", str(self.reference), "--genes", str(self.genes),
             "--out", str(output)],
            capture_output=True, timeout=30,
        )

    def run_pair(self, reference, genes):
        self.reference.write_bytes(reference)
        self.genes.write_bytes(genes)
        outputs = []
        for cli in CLIS:
            output = self.root / (cli.stem + " output")
            result = self.run_cli(cli, output)
            self.assertEqual(result.returncode, 0, result.stderr.decode("utf-8"))
            self.assertEqual(json.loads(result.stdout)["status"], "COMPLETED")
            manifest = json.loads((output / "manifest.json").read_bytes())
            self.assertEqual(manifest["status"], "COMPLETED")
            outputs.append(output)
        # All files other than the run manifest are deterministic scientific data.
        # Binary identity, invocation paths and timings intentionally may differ.
        files = [{path.name for path in output.iterdir() if path.name != "manifest.json"}
                 for output in outputs]
        self.assertTrue(REQUIRED_OUTPUTS <= files[0], REQUIRED_OUTPUTS - files[0])
        self.assertEqual(files[0], files[1])
        for name in sorted(files[0]):
            with self.subTest(output=name):
                self.assertEqual((outputs[0] / name).read_bytes(),
                                 (outputs[1] / name).read_bytes())
        return outputs

    def test_version(self):
        versions = []
        for cli in CLIS:
            result = subprocess.run([str(cli), "--version"], capture_output=True, timeout=10)
            self.assertEqual(result.returncode, 0)
            self.assertEqual(result.stderr, b"")
            version = result.stdout.decode("utf-8").strip()
            self.assertRegex(version, r"^SplitAlignerFast [0-9]+\.[0-9]+\.[0-9]+(?:[- .].*)?$")
            versions.append(version)
        self.assertEqual(versions[0], versions[1])

    def test_supplied_example(self):
        examples = Path(__file__).parent.parent / "examples"
        outputs = self.run_pair((examples / "reference.nwk").read_bytes(),
                                (examples / "genes.tsv").read_bytes())
        for output in outputs:
            context = json.loads((output / "context.json").read_bytes())
            internal, = [axis["id"] for axis in context["axes"] if not axis["terminal"]]
            with (output / "matrix.tsv").open(encoding="utf-8", newline="") as stream:
                same, different = csv.DictReader(stream, delimiter="\t")
            self.assertEqual((same["gene_id"], different["gene_id"]), ("same", "different"))
            self.assertEqual(float(same["A{}".format(internal)]), 9.0)
            self.assertEqual(different["A{}".format(internal)], "NA")

    def test_zero_and_unrecovered_fusion(self):
        outputs = self.run_pair(
            b"((a,b),x,(c,d));\n",
            b"shown\t((a:0,b:1):0,c:1,d:1);\n"
            b"alternative\t((a,c),b,d);\n",
        )
        for output in outputs:
            composites = [json.loads(line) for line in
                          (output / "composites.jsonl").read_bytes().splitlines()]
            shown, alternative = composites
            self.assertEqual(shown["gene_id"], "shown")
            self.assertTrue(shown["recovered"])
            self.assertTrue(shown["numeric_available"])
            self.assertEqual(shown["value"], 0)
            self.assertEqual(alternative["group_state"], "NA_fuse_topo")
            self.assertFalse(alternative["numeric_available"])
            with (output / "matrix.tsv").open(encoding="utf-8", newline="") as stream:
                shown_matrix, _ = csv.DictReader(stream, delimiter="\t")
            # The original terminal a has a valid zero; the fusion also has zero.
            values = [value for key, value in shown_matrix.items()
                      if key != "gene_id" and value != "NA"]
            self.assertEqual(sorted(float(value) for value in values), [0.0, 1.0, 1.0, 1.0])
            with (output / "fusion_matrix.tsv").open(encoding="utf-8", newline="") as stream:
                shown_fusion, alternative_fusion = csv.DictReader(stream, delimiter="\t")
            column, = [key for key in shown_fusion if key != "gene_id"]
            self.assertEqual(float(shown_fusion[column]), 0.0)
            self.assertEqual(alternative_fusion[column], "NA")

    def test_error_retains_gene_line_and_cause(self):
        self.reference.write_bytes(b"((A,B),(C,D));\n")
        self.genes.write_bytes(
            b"first_gene\t((A:1,B:2),(C:4,D:5));\n\n"
            b"second_gene\t((A:1,B:2),(C:4,Q:5));\n"
        )
        failures = []
        for cli in CLIS:
            output = self.root / (cli.stem + " failed output")
            result = self.run_cli(cli, output)
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse(output.exists())
            error = result.stderr.decode("utf-8").replace("\r\n", "\n")
            self.assertIn('line 3, gene "second_gene"', error)
            self.assertIn("unknown taxon: Q", error)
            stage, = self.root.glob("." + output.name + ".staging.*")
            failure = json.loads((stage / "FAILED.json").read_bytes())
            self.assertEqual(failure["status"], "FAILED")
            self.assertEqual(error, "SplitAlignerFast: " + failure["error"] + "\n")
            self.assertFalse((stage / "manifest.json").exists())
            failures.append((result.returncode, error, failure))
        self.assertEqual(failures[0], failures[1])


if __name__ == "__main__":
    unittest.main(argv=[sys.argv[0]])
