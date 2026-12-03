#!/usr/bin/env python3
"""Small independent component fixtures and malformed-input negative controls."""

import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import compare_splitaligner_to_oracle as audit


class ComparatorTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.oracle, self.perl, self.out = [self.root / name for name in ("oracle", "perl", "audit")]
        for path in (self.oracle, self.perl, self.out):
            path.mkdir()
        self.mapping = {"B1": "a", "B2": "b", "B3": "c", "B4": "d"}
        self.values = {
            "active": ["NA_fuse", "NA_fuse", "NA_fuse", "4"],
            "single": ["1", "2", "3", "4"],
            "smaller": ["NA_fuse", "NA_fuse", "4", "5"],
            "deleted": ["1", "NA_struct", "3", "4"],
            "crossing": ["NA_fuse", "NA_fuse", "3", "NA_fuse"],
            "missing": ["NA_fuse", "NA_fuse", "4", "5"],
            "zero": ["NA_fuse", "NA_fuse", "0", "4"],
            "unrecovered": ["NA_topo", "2", "3", "4"],
        }
        self.write(self.oracle / "benchmark.table.txt", ["gene_id", "a", "b", "c", "d"],
                   [[gene] + values for gene, values in self.values.items()])
        self.write(self.perl / "benchmark_fix.fix.na_classified.txt", ["gene", *self.mapping],
                   [[gene] + values for gene, values in self.values.items()])
        self.write(self.oracle / "oracle_fusion_groups.tsv",
                   ["gene_id", "step_id", "merge_group_id", "expected_fused_length", "group_size", "benchmark_unrooted_members"],
                   [["active", "0", "MG01", "6", "3", "a|b|c"],
                    ["smaller", "1", "MG01", "3", "2", "a|b"],
                    ["crossing", "2", "MG01", "10", "3", "a|b|d"],
                    ["missing", "3", "MG01", "NA", "2", "a|b"],
                    ["zero", "4", "MG01", "0", "2", "a|b"]])
        self.matrix = self.perl / "benchmark.matrix_with_fuse.txt"
        self.populate("whole")

    @staticmethod
    def write(path, header, rows):
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(header)
            writer.writerows(rows)

    def populate(self, view):
        # Columns are ab, abc, abd. These answers are hand specified, not
        # generated with the comparator's partition/construction routines.
        lengths = {
            "active": ["NA", "6", "NA"],
            "single": ["3", "6", "7"] if view != "direct" else ["NA"] * 3,
            "smaller": ["3", "7", "8"] if view == "whole" else ["3", "NA", "NA"],
            "deleted": ["NA"] * 3,
            "crossing": ["NA", "NA", "10"],
            "missing": ["NA"] * 3,
            "zero": ["0", "0", "4"] if view == "whole" else ["0", "NA", "NA"],
            "unrecovered": ["NA"] * 3,
        }
        rows = [[gene] + [value if audit.parse_finite_numeric(value) is not None else "NA" for value in values]
                + lengths[gene] for gene, values in self.values.items()]
        self.write(self.matrix, ["gene", *self.mapping, "B1|B2", "B1|B2|B3", "B1|B2|B4"], rows)

    def fusion(self, view="whole"):
        return audit.compare_fusion_groups(self.oracle, self.perl, self.mapping, self.out, view)

    def both(self, view="whole"):
        primitive = audit.compare_primitive_cells(self.oracle, self.perl, self.mapping, self.out)
        fusion = self.fusion(view)
        return primitive["pass"] and fusion["pass"]

    def mutate(self, gene, column, value):
        fields, rows = audit.read_tsv_with_fields(self.matrix)
        for row in rows:
            if row["gene"] == gene:
                row[column] = value
        self.write(self.matrix, fields, [[row[field] for field in fields] for row in rows])

    def test_three_output_contracts(self):
        for view in ("whole", "direct", "legacy"):
            with self.subTest(view=view):
                self.populate(view)
                self.assertTrue(self.both(view))
                self.assertEqual(self.fusion(view)["rows_checked"], 24)

    def test_current_manifest_selects_whole_and_rejects_conflicting_override(self):
        (self.perl / "benchmark.run_manifest.json").write_text(json.dumps({"fusion_matrix": {"view": "whole"}}))
        self.assertTrue(self.fusion("auto")["pass"])
        with self.assertRaisesRegex(ValueError, "disagrees with manifest"):
            self.fusion("direct")

    def test_historical_manifest_absence_selects_legacy(self):
        self.populate("legacy")
        self.assertTrue(self.fusion("auto")["pass"])
        self.assertEqual(self.fusion("auto")["fusion_view"], "legacy")

    def test_invalid_manifest_cannot_silently_downgrade(self):
        (self.perl / "benchmark.run_manifest.json").write_text('{"fusion_matrix":{"view":"off"}}')
        with self.assertRaisesRegex(ValueError, "unsupported fusion view"):
            self.fusion("auto")

    def test_wrong_whole_sum_fails(self):
        self.mutate("smaller", "B1|B2|B3", "9999")
        self.assertFalse(self.fusion()["pass"])

    def test_wrong_direct_length_fails(self):
        self.populate("direct")
        self.mutate("active", "B1|B2|B3", "9999")
        self.assertFalse(self.fusion("direct")["pass"])

    def test_direct_rejects_decomposable_sum(self):
        self.populate("direct")
        self.mutate("single", "B1|B2", "3")
        self.assertFalse(self.fusion("direct")["pass"])

    def test_whole_requires_all_available_values(self):
        self.mutate("smaller", "B1|B2|B3", "NA")
        self.assertFalse(self.fusion()["pass"])

    def test_partial_and_unavailable_sums_fail(self):
        for gene, value in (("deleted", "4"), ("crossing", "3"), ("missing", "4"), ("unrecovered", "5")):
            with self.subTest(gene=gene):
                self.populate("whole")
                self.mutate(gene, "B1|B2|B3", value)
                self.assertFalse(self.fusion()["pass"])

    def test_nonfinite_or_invalid_missing_values_fail(self):
        for value in ("NaN", "Inf", "-Inf", "garbage", ""):
            with self.subTest(value=value):
                self.populate("whole")
                self.mutate("deleted", "B1|B2", value)
                self.assertFalse(self.fusion()["pass"])

    def test_observed_primitives_cannot_define_their_own_oracle(self):
        self.mutate("single", "B1", "9997")
        self.mutate("single", "B1|B2", "9999")
        with self.assertRaisesRegex(ValueError, "Raw primitive value disagrees"):
            self.fusion()

    def test_duplicate_gene_ids_rejected_in_all_matrices(self):
        for path in (self.oracle / "benchmark.table.txt", self.perl / "benchmark_fix.fix.na_classified.txt", self.matrix):
            original = path.read_text()
            with self.subTest(path=path.name):
                lines = original.splitlines()
                path.write_text("\n".join(lines[:1] + [lines[1].replace("6", "9999")] + lines[1:]) + "\n")
                with self.assertRaisesRegex(ValueError, "Duplicate gene ID"):
                    self.both()
                path.write_text(original)

    def test_duplicate_headers_rejected_before_dict_conversion(self):
        for path in (self.oracle / "benchmark.table.txt", self.perl / "benchmark_fix.fix.na_classified.txt", self.matrix,
                     self.oracle / "oracle_fusion_groups.tsv"):
            original = path.read_text()
            with self.subTest(path=path.name):
                rows = list(csv.reader(original.splitlines(), delimiter="\t"))
                rows[0][2] = rows[0][1]
                self.write(path, rows[0], rows[1:])
                with self.assertRaisesRegex(ValueError, "Duplicate column label"):
                    self.both()
                path.write_text(original)

    def test_duplicate_oracle_groups_rejected(self):
        path = self.oracle / "oracle_fusion_groups.tsv"
        lines = path.read_text().splitlines()
        path.write_text("\n".join(lines + [lines[1]]) + "\n")
        with self.assertRaisesRegex(ValueError, "Duplicate or empty oracle merge-group ID"):
            self.fusion()

    def test_duplicate_oracle_members_with_new_id_rejected(self):
        path = self.oracle / "oracle_fusion_groups.tsv"
        lines = path.read_text().splitlines()
        path.write_text("\n".join(lines + [lines[1].replace("MG01", "MG99")]) + "\n")
        with self.assertRaisesRegex(ValueError, "Duplicate oracle fusion members"):
            self.fusion()

    def test_bad_oracle_partition_rejected(self):
        path = self.oracle / "oracle_fusion_groups.tsv"
        text = path.read_text()
        path.write_text(text.replace("a|b|c", "a|b|b"))
        with self.assertRaisesRegex(ValueError, "duplicate member"):
            self.fusion()

    def test_overlapping_complete_oracle_groups_rejected(self):
        path = self.oracle / "oracle_fusion_groups.tsv"
        with path.open("a") as handle:
            handle.write("active\t0\tMG02\t3\t2\ta|b\n")
        with self.assertRaisesRegex(ValueError, "Overlapping oracle components"):
            self.fusion()

    def test_unrecovered_fused_component_cannot_supply_partial_sum(self):
        path = self.oracle / "oracle_fusion_groups.tsv"
        path.write_text(path.read_text().replace("missing\t3\tMG01\tNA\t",
                                                "missing\t3\tMG01\tNA_fuse_topo\t"))
        self.assertTrue(self.fusion()["pass"])
        self.mutate("missing", "B1|B2|B3", "4")
        self.assertFalse(self.fusion()["pass"])

    def test_reordered_duplicate_composite_rejected(self):
        fields, rows = audit.read_tsv_with_fields(self.matrix)
        fields.append("B2|B1")
        self.write(self.matrix, fields, [[row.get(field, row["B1|B2"]) for field in fields] for row in rows])
        with self.assertRaisesRegex(ValueError, "Duplicate composite coordinate"):
            self.fusion()

    def test_duplicate_crosswalk_oracle_and_source_ids_rejected(self):
        path = self.root / "crosswalk.tsv"
        for rows in ((["B1", "a"], ["B1", "b"]), (["B1", "a"], ["B2", "a"])):
            with self.subTest(rows=rows):
                self.write(path, ["splitaligner_branch", "benchmark_unrooted_branch"], rows)
                with self.assertRaisesRegex(ValueError, "Duplicate"):
                    audit.load_crosswalk(path)

    def test_short_rows_and_empty_ids_rejected(self):
        for text, message in (("gene\ta\ng1\n", "Wrong field count"), ("gene\ta\n\t1\n", "Empty gene ID")):
            with self.subTest(text=text):
                path = self.root / "bad.tsv"
                path.write_text(text)
                with self.assertRaisesRegex(ValueError, message):
                    audit.read_matrix(path)

    def test_empty_matrices_rejected(self):
        for text, message in (("gene\ta\n", "Matrix has no gene rows"),
                              ("gene\ng1\n", "Matrix has no branch columns")):
            with self.subTest(text=text):
                path = self.root / "empty.tsv"
                path.write_text(text)
                with self.assertRaisesRegex(ValueError, message):
                    audit.read_matrix(path)

    def test_cli_empty_oracle_and_outputs_cannot_pass_zero_cells(self):
        path = self.root / "crosswalk.tsv"
        self.write(path, ["splitaligner_branch", "benchmark_unrooted_branch"],
                   list(self.mapping.items()))
        for table in (self.oracle / "benchmark.table.txt",
                      self.oracle / "oracle_fusion_groups.tsv",
                      self.perl / "benchmark_fix.fix.na_classified.txt", self.matrix):
            table.write_text(table.read_text().splitlines()[0] + "\n")
        summary = self.out / "pass_fail_summary.txt"
        summary.write_text("Status: PASS\nOLD RESULT\n")
        result = subprocess.run(
            [sys.executable, audit.__file__, "--oracle-dir", str(self.oracle),
             "--perl-dir", str(self.perl), "--crosswalk", str(path),
             "--audit-dir", str(self.out)], capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Matrix has no gene rows", result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        self.assertTrue(summary.read_text().startswith("Status: FAIL\n"))
        self.assertNotIn("OLD RESULT", summary.read_text())

    def test_missing_primitive_branch_fails(self):
        fields, rows = audit.read_tsv_with_fields(self.perl / "benchmark_fix.fix.na_classified.txt")
        fields.remove("B4")
        self.write(self.perl / "benchmark_fix.fix.na_classified.txt", fields,
                   [[row[field] for field in fields] for row in rows])
        result = audit.compare_primitive_cells(self.oracle, self.perl, self.mapping, self.out)
        self.assertFalse(result["pass"])
        self.assertEqual(result["missing_splitaligner_branches"], ["B4"])

    def test_cli_rejection_replaces_stale_pass_summary(self):
        path = self.root / "crosswalk.tsv"
        self.write(path, ["splitaligner_branch", "benchmark_unrooted_branch"],
                   list(self.mapping.items()))
        lines = self.matrix.read_text().splitlines()
        self.matrix.write_text("\n".join(lines + [lines[1]]) + "\n")
        summary = self.out / "pass_fail_summary.txt"
        summary.write_text("Status: PASS\n")
        result = subprocess.run(
            [sys.executable, audit.__file__, "--oracle-dir", str(self.oracle),
             "--perl-dir", str(self.perl), "--crosswalk", str(path),
             "--audit-dir", str(self.out), "--fusion-view", "whole"],
            capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Duplicate gene ID", result.stderr)
        self.assertTrue(summary.read_text().startswith("Status: FAIL\n"))

    def test_malformed_manifest_shapes_fail_without_traceback_or_stale_pass(self):
        path = self.root / "crosswalk.tsv"
        self.write(path, ["splitaligner_branch", "benchmark_unrooted_branch"],
                   list(self.mapping.items()))
        summary = self.out / "pass_fail_summary.txt"
        manifest = self.perl / "benchmark.run_manifest.json"
        # Include unhashable lists/dicts as well as scalar JSON values at each
        # structural level; none may escape as AttributeError or TypeError.
        malformed = [None, [], True, 1, "whole", {}]
        malformed += [{"fusion_matrix": value} for value in (None, [], True, 1, "whole")]
        malformed += [{"fusion_matrix": {"view": value}} for value in (None, [], {}, True, 1, "off")]
        for value in malformed:
            with self.subTest(manifest=value):
                manifest.write_text(json.dumps(value))
                summary.write_text("Status: PASS\nOLD RESULT\n")
                result = subprocess.run(
                    [sys.executable, audit.__file__, "--oracle-dir", str(self.oracle),
                     "--perl-dir", str(self.perl), "--crosswalk", str(path),
                     "--audit-dir", str(self.out)], capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("Input validation error:", result.stderr)
                self.assertNotIn("Traceback", result.stderr)
                self.assertTrue(summary.read_text().startswith("Status: FAIL\n"))
                self.assertNotIn("OLD RESULT", summary.read_text())


class BundledInputTests(unittest.TestCase):
    def test_local_perl_input_matches_named_oracle_trees(self):
        scenario = Path(__file__).resolve().parents[1] / "outputs/t8_to_t3_local_deletion"
        perl = scenario / "splitaligner_perl/input/benchmark.gene_trees.nwk"
        oracle = scenario / "benchmark_unrooted/benchmark.gene_trees.nwk"
        self.assertEqual(perl.read_bytes(), oracle.read_bytes())


if __name__ == "__main__":
    unittest.main(verbosity=2)
