#!/usr/bin/env python3
"""Compare SplitAligner packaged outputs against benchmark unrooted oracle."""

from __future__ import annotations

import argparse
import csv
import math
import json
import unittest
from pathlib import Path

TOL = 1e-8


def read_tsv_with_fields(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    # csv.DictReader silently overwrites duplicate column names. Validate the
    # physical table before creating dictionaries so no evidence disappears.
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        fields = next(reader, [])
        require(bool(fields), f"Empty table header: {path}")
        require(len(fields) == len(set(fields)), f"Duplicate column label in {path}")
        require(all(fields[1:]), f"Empty data column label in {path}")
        rows = []
        for line, values in enumerate(reader, 2):
            if not values:
                continue
            require(len(values) == len(fields),
                    f"Wrong field count in {path} at line {line}: "
                    f"expected {len(fields)}, got {len(values)}")
            rows.append(dict(zip(fields, values)))
        return fields, rows


def read_tsv(path: Path) -> list[dict[str, str]]:
    return read_tsv_with_fields(path)[1]


def read_matrix(path: Path) -> tuple[list[str], dict[str, dict[str, str]]]:
    fields, records = read_tsv_with_fields(path)
    require(len(fields) > 1, f"Matrix has no branch columns: {path}")
    require(bool(records), f"Matrix has no gene rows: {path}")
    gene_col = fields[0]  # The historical R oracle has a blank first heading.
    rows = {}
    for row in records:
        gene_id = row[gene_col]
        require(bool(gene_id.strip()), f"Empty gene ID in {path}")
        require(gene_id not in rows, f"Duplicate gene ID {gene_id!r} in {path}")
        rows[gene_id] = row
    return fields[1:], rows


def parse_finite_numeric(value: str) -> float | None:
    if value is None:
        return None
    text = value.strip()
    if not text or text.startswith("NA"):
        return None
    try:
        number = float(text)
    except ValueError:
        return None
    return number if math.isfinite(number) else None


def status(value: str) -> str:
    if value is None:
        return "other"
    text = value.strip()
    if not text:
        return "other"
    if text.startswith("NA"):
        return text
    if parse_finite_numeric(text) is not None:
        return "observed"
    return "other"


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def load_crosswalk(path: Path) -> dict[str, str]:
    rows = read_tsv(path)
    mapping: dict[str, str] = {}
    for row in rows:
        b = row.get("splitaligner_branch") or row.get("SplitAligner") or ""
        unrooted = row.get("benchmark_unrooted_branch") or row.get("Benchmark_unrooted") or ""
        if not b or b == "-":
            continue
        require(b not in mapping, f"Duplicate SplitAligner branch in crosswalk: {b}")
        require(unrooted and unrooted != "-", f"Missing benchmark_unrooted branch for {b} in crosswalk")
        require(unrooted not in mapping.values(),
                f"Duplicate benchmark_unrooted branch in crosswalk: {unrooted}")
        mapping[b] = unrooted
    return mapping


def sorted_keys(rows: dict[str, dict[str, str]]) -> list[str]:
    return sorted(rows.keys())


def summarize_primitive_integrity(
    oracle_cols: list[str],
    oracle_rows: dict[str, dict[str, str]],
    split_cols: list[str],
    split_rows: dict[str, dict[str, str]],
    branch_map: dict[str, str],
) -> dict[str, object]:
    oracle_col_set = set(oracle_cols)
    split_col_set = set(split_cols)
    crosswalk_split_cols = sorted(branch_map.keys())
    crosswalk_oracle_branches = sorted(set(branch_map.values()))

    unmapped_split_cols = sorted([col for col in split_cols if col not in branch_map])
    mapped_split_cols = sorted([col for col in split_cols if col in branch_map])
    missing_splitaligner_branches = sorted(set(crosswalk_split_cols) - split_col_set)
    missing_oracle_branches = sorted(
        {branch_map[col] for col in crosswalk_split_cols if branch_map[col] not in oracle_col_set}
    )
    uncovered_oracle_branches = sorted(oracle_col_set - set(crosswalk_oracle_branches))
    comparable_split_cols = [
        col for col in mapped_split_cols if branch_map[col] in oracle_col_set
    ]

    oracle_genes = set(oracle_rows)
    split_genes = set(split_rows)
    shared_genes = sorted(oracle_genes & split_genes)
    oracle_only_genes = sorted(oracle_genes - split_genes)
    splitaligner_only_genes = sorted(split_genes - oracle_genes)

    expected_compared_cells = len(shared_genes) * len(crosswalk_split_cols)

    return {
        "oracle_col_set": oracle_col_set,
        "split_col_set": split_col_set,
        "crosswalk_split_cols": crosswalk_split_cols,
        "crosswalk_oracle_branches": crosswalk_oracle_branches,
        "unmapped_split_cols": unmapped_split_cols,
        "mapped_split_cols": mapped_split_cols,
        "missing_splitaligner_branches": missing_splitaligner_branches,
        "missing_oracle_branches": missing_oracle_branches,
        "uncovered_oracle_branches": uncovered_oracle_branches,
        "comparable_split_cols": comparable_split_cols,
        "shared_genes": shared_genes,
        "oracle_only_genes": oracle_only_genes,
        "splitaligner_only_genes": splitaligner_only_genes,
        "expected_compared_cells": expected_compared_cells,
    }


def map_composite_column(column: str, branch_map: dict[str, str]) -> tuple[str, ...]:
    parts = column.split("|")
    require(len(parts) == len(set(parts)), f"Duplicate member in composite column {column}")
    members = []
    for part in parts:
        require(part in branch_map, f"Composite column {column} contains unmapped SplitAligner branch {part}")
        members.append(branch_map[part])
    return tuple(sorted(members))


def compare_primitive_cells(
    oracle_dir: Path,
    perl_dir: Path,
    branch_map: dict[str, str],
    audit_dir: Path,
) -> dict[str, object]:
    oracle_cols, oracle = read_matrix(oracle_dir / "benchmark.table.txt")
    split_cols, split = read_matrix(perl_dir / "benchmark_fix.fix.na_classified.txt")
    integrity = summarize_primitive_integrity(oracle_cols, oracle, split_cols, split, branch_map)
    rows: list[dict[str, str]] = []

    for gene_id in integrity["shared_genes"]:
        oracle_row = oracle[gene_id]
        split_row = split[gene_id]
        for b_col in integrity["comparable_split_cols"]:
            branch = branch_map[b_col]
            expected_value = oracle_row[branch]
            observed_value = split_row[b_col]
            expected_status = status(expected_value)
            observed_status = status(observed_value)
            exp_num = parse_finite_numeric(expected_value)
            obs_num = parse_finite_numeric(observed_value)

            if exp_num is not None and obs_num is not None:
                exact = abs(exp_num - obs_num) < TOL
            else:
                exact = expected_value == observed_value

            if exact:
                artifact = "match"
            elif expected_status in {"NA_fuse", "NA_struct"} and observed_status == "observed":
                artifact = f"{expected_status}_numeric_leak"
            elif expected_status == "observed" and observed_status in {"NA_fuse", "NA_struct", "NA"}:
                artifact = "over_mask"
            else:
                artifact = "mismatch"

            rows.append(
                {
                    "gene_id": gene_id,
                    "splitaligner_branch_id": b_col,
                    "benchmark_unrooted_branch_id": branch,
                    "expected_value": expected_value,
                    "expected_status": expected_status,
                    "splitaligner_value": observed_value,
                    "splitaligner_status": observed_status,
                    "artifact_type": artifact,
                }
            )

    actual_compared_cells = len(rows)
    expected_cell_count = integrity["expected_compared_cells"]

    fieldnames = list(rows[0].keys()) if rows else [
        "gene_id",
        "splitaligner_branch_id",
        "benchmark_unrooted_branch_id",
        "expected_value",
        "expected_status",
        "splitaligner_value",
        "splitaligner_status",
        "artifact_type",
    ]
    write_tsv(audit_dir / "expected_vs_splitaligner.full.tsv", rows, fieldnames)

    diff_rows = [row for row in rows if row["artifact_type"] != "match"]
    write_tsv(audit_dir / "expected_vs_splitaligner.diff.tsv", diff_rows, fieldnames)
    write_tsv(audit_dir / "unexpected_mismatches.tsv", diff_rows, fieldnames)

    primitive_pass = (
        len(diff_rows) == 0
        and len(integrity["unmapped_split_cols"]) == 0
        and len(integrity["missing_splitaligner_branches"]) == 0
        and len(integrity["missing_oracle_branches"]) == 0
        and len(integrity["uncovered_oracle_branches"]) == 0
        and len(integrity["oracle_only_genes"]) == 0
        and len(integrity["splitaligner_only_genes"]) == 0
        and actual_compared_cells == expected_cell_count
    )

    return {
        "pass": primitive_pass,
        "expected_compared_cells": expected_cell_count,
        "actual_compared_cells": actual_compared_cells,
        "unexpected_mismatches": len(diff_rows),
        "shared_genes": len(integrity["shared_genes"]),
        "mapped_branches": len(integrity["crosswalk_split_cols"]),
        "unmapped_split_cols": integrity["unmapped_split_cols"],
        "missing_splitaligner_branches": integrity["missing_splitaligner_branches"],
        "missing_oracle_branches": integrity["missing_oracle_branches"],
        "uncovered_oracle_branches": integrity["uncovered_oracle_branches"],
        "oracle_only_genes": integrity["oracle_only_genes"],
        "splitaligner_only_genes": integrity["splitaligner_only_genes"],
        "full_table_path": str(audit_dir / "expected_vs_splitaligner.full.tsv"),
        "diff_table_path": str(audit_dir / "expected_vs_splitaligner.diff.tsv"),
    }


def resolve_fusion_view(perl_dir: Path, requested: str) -> str:
    manifest_path = perl_dir / "benchmark.run_manifest.json"
    declared = None
    if manifest_path.exists():
        with manifest_path.open(encoding="utf-8") as handle:
            manifest = json.load(handle)
        require(isinstance(manifest, dict),
                f"Manifest root must be a JSON object in {manifest_path}")
        fusion_matrix = manifest.get("fusion_matrix")
        require(isinstance(fusion_matrix, dict),
                f"fusion_matrix must be a JSON object in {manifest_path}")
        declared = fusion_matrix.get("view")
        require(isinstance(declared, str) and declared in {"whole", "direct"},
                f"Missing or unsupported fusion view in {manifest_path}: {declared!r}")
    if requested == "auto":
        return declared or "legacy"
    require(requested in {"whole", "direct", "legacy"}, f"Invalid fusion view: {requested}")
    require(declared is None or declared == requested,
            f"Requested fusion view {requested} disagrees with manifest view {declared}")
    return requested


def oracle_components(oracle_dir: Path):
    columns, matrix = read_matrix(oracle_dir / "benchmark.table.txt")
    fields, groups = read_tsv_with_fields(oracle_dir / "oracle_fusion_groups.tsv")
    member_fields = [field for field in fields if field.endswith("_members")]
    require(len(member_fields) == 1, "Expected exactly one *_members column in oracle_fusion_groups.tsv")
    member_field = member_fields[0]
    required = {"gene_id", "step_id", "merge_group_id", "expected_fused_length", "group_size"}
    require(required <= set(fields), "Missing required oracle fusion fields")
    components = {gene: {} for gene in matrix}
    metadata = {}
    catalog = set()
    group_ids = set()
    for gene, row in matrix.items():
        for branch in columns:
            value = row[branch]
            number = parse_finite_numeric(value)
            if number is not None:
                components[gene][(branch,)] = number
            elif value in {"NA", "NA_topo"}:
                # A separate component exists but has no available measurement.
                components[gene][(branch,)] = None
            else:
                require(value in {"NA_struct", "NA_fuse"},
                        f"Invalid oracle primitive value for {gene}/{branch}: {value!r}")
    for row in groups:
        gene = row["gene_id"]
        require(gene in matrix, f"Oracle fusion gene {gene!r} is absent from the primitive oracle")
        raw_members = row[member_field].split("|")
        members = tuple(sorted(raw_members))
        require(len(members) >= 2 and len(members) == len(set(members)),
                f"Empty, singleton or duplicate member in oracle fusion {gene}/{row[member_field]}")
        require(set(members) <= set(columns), f"Unknown oracle fusion member in {gene}/{members}")
        require(row["group_size"] == str(len(members)), f"Oracle group_size disagrees for {gene}/{members}")
        group_id = (gene, row["merge_group_id"])
        require(bool(row["merge_group_id"]) and group_id not in group_ids,
                f"Duplicate or empty oracle merge-group ID {group_id}")
        group_ids.add(group_id)
        require((gene, members) not in metadata, f"Duplicate oracle fusion members for {gene}/{members}")
        require(all(matrix[gene][member] == "NA_fuse" for member in members),
                f"Oracle fusion members must have NA_fuse primitive states: {gene}/{members}")
        existing_members = {member for component in components[gene] for member in component}
        require(not existing_members.intersection(members), f"Overlapping oracle components for {gene}/{members}")
        value = row["expected_fused_length"]
        number = parse_finite_numeric(value)
        require(number is not None or value in {"NA", "NA_fuse_topo"},
                f"Invalid oracle fused length for {gene}/{members}: {value!r}")
        components[gene][members] = number
        metadata[gene, members] = row
        catalog.add(members)
    for gene, row in matrix.items():
        covered = {member for component in components[gene] for member in component}
        expected = {branch for branch in columns if row[branch] != "NA_struct"}
        require(covered == expected, f"Oracle components do not cover all surviving members for {gene}")
    return columns, matrix, components, metadata, catalog, member_field


def expected_composite(target, components, view):
    """Use each complete current oracle component once, never observed values."""
    target_set = set(target)
    selected = [(members, value) for members, value in components.items()
                if set(members) <= target_set]
    covered = {member for members, _ in selected for member in members}
    if covered != target_set:
        return None, "unavailable", selected
    if len(selected) == 1:
        return selected[0][1], "single_edge_lookup", selected
    if view == "direct":
        return None, "direct_only", selected
    if view == "legacy" and any(len(members) != 1 for members, _ in selected):
        return None, "legacy_excludes_fused_components", selected
    if any(value is None for _, value in selected):
        return None, "component_length_unavailable", selected
    # The small graph-oracle lengths are rounded decimal fixtures. Compare the
    # mathematical component sum at the established absolute tolerance.
    try:
        total = math.fsum(value for _, value in selected)
    except OverflowError:
        return None, "nonfinite_sum", selected
    return (total if math.isfinite(total) else None), "selected_component_edge_sum", selected


def compare_fusion_groups(
    oracle_dir: Path,
    perl_dir: Path,
    branch_map: dict[str, str],
    audit_dir: Path,
    fusion_view: str = "auto",
) -> dict[str, object]:
    view = resolve_fusion_view(perl_dir, fusion_view)
    oracle_cols, oracle, components, metadata, catalog, member_col = oracle_components(oracle_dir)
    fused_cols, fused_matrix = read_matrix(perl_dir / "benchmark.matrix_with_fuse.txt")
    require(set(fused_matrix) == set(oracle),
            "Gene IDs in benchmark.matrix_with_fuse.txt differ from the oracle")
    primitive_cols = [column for column in fused_cols if "|" not in column]
    require(set(primitive_cols) == set(branch_map),
            "Primitive columns in benchmark.matrix_with_fuse.txt differ from the crosswalk")
    require(set(branch_map.values()) == set(oracle_cols), "Crosswalk does not cover the primitive oracle")
    by_members = {}
    for column in fused_cols:
        if "|" not in column:
            continue
        members = map_composite_column(column, branch_map)
        require(members not in by_members, f"Duplicate composite coordinate via reordered aliases: {column}")
        by_members[members] = column
    # Validate the primitive block too. Otherwise corrupt raw primitives could
    # manufacture their own apparently consistent synthetic composite sum.
    for gene, row in fused_matrix.items():
        for column in primitive_cols:
            expected = parse_finite_numeric(oracle[gene][branch_map[column]])
            observed = parse_finite_numeric(row[column])
            require((expected is not None and observed is not None and abs(expected - observed) < TOL)
                    or (expected is None and row[column] == "NA"),
                    f"Raw primitive value disagrees with oracle at {gene}/{column}: {row[column]!r}")

    full_rows = []
    diff_rows = []
    for gene in sorted(oracle):
        for members in sorted(catalog | set(by_members)):
            column = by_members.get(members, "")
            value = fused_matrix[gene].get(column, "") if column else ""
            expected, mode, selected = expected_composite(members, components[gene], view)
            observed = parse_finite_numeric(value)
            if members not in catalog:
                artifact = "unexpected_fusion_pattern"
            elif not column:
                artifact = "missing_fused_column"
            elif expected is None:
                artifact = "match" if value == "NA" else "unexpected_fused_value"
            elif observed is None:
                artifact = "fused_column_not_numeric"
            else:
                artifact = "match" if abs(expected - observed) < TOL else "fused_length_mismatch"
            group = metadata.get((gene, members), {})
            row = {
                "gene_id": gene,
                "step_id": group.get("step_id", ""),
                "merge_group_id": group.get("merge_group_id", ""),
                member_col: "|".join(members),
                "group_size": str(len(members)),
                "expected_fused_length": "NA" if expected is None else format(expected, ".17g"),
                "splitaligner_composite_column": column,
                "splitaligner_value": value,
                "artifact_type": artifact,
                "fusion_view": view,
                "construction_mode": mode,
                "component_members": ";".join("|".join(part) for part, _ in sorted(selected)),
            }
            full_rows.append(row)
            if artifact != "match":
                diff_rows.append(row)
    fields = ["gene_id", "step_id", "merge_group_id", member_col, "group_size",
              "expected_fused_length", "splitaligner_composite_column", "splitaligner_value",
              "artifact_type", "fusion_view", "construction_mode", "component_members"]
    write_tsv(audit_dir / "fusion_groups.full.tsv", full_rows, fields)
    write_tsv(audit_dir / "fusion_groups.diff.tsv", diff_rows, fields)
    return {
        "pass": not diff_rows,
        "fusion_view": view,
        "rows_checked": len(full_rows),
        "unexpected_mismatches": len(diff_rows),
        "full_table_path": str(audit_dir / "fusion_groups.full.tsv"),
        "diff_table_path": str(audit_dir / "fusion_groups.diff.tsv"),
    }


def run_self_tests() -> None:
    import test_compare_splitaligner_to_oracle
    suite = unittest.defaultTestLoader.loadTestsFromModule(test_compare_splitaligner_to_oracle)
    require(unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful(), "Comparator regressions failed")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--oracle-dir", help="benchmark_unrooted directory")
    parser.add_argument("--perl-dir", help="splitaligner_perl directory")
    parser.add_argument("--crosswalk", help="branch label map TSV")
    parser.add_argument("--audit-dir", help="output audit directory")
    parser.add_argument("--fusion-view", choices=("auto", "whole", "direct", "legacy"), default="auto",
                        help="auto reads benchmark.run_manifest.json; no manifest means the archived legacy rule")
    parser.add_argument("--self-test", action="store_true", help="run built-in regression checks and exit")
    args = parser.parse_args()

    if args.self_test:
        run_self_tests()
        return

    require(args.oracle_dir is not None, "--oracle-dir is required unless --self-test is used")
    require(args.perl_dir is not None, "--perl-dir is required unless --self-test is used")
    require(args.crosswalk is not None, "--crosswalk is required unless --self-test is used")
    require(args.audit_dir is not None, "--audit-dir is required unless --self-test is used")

    oracle_dir = Path(args.oracle_dir)
    perl_dir = Path(args.perl_dir)
    crosswalk = Path(args.crosswalk)
    audit_dir = Path(args.audit_dir)
    audit_dir.mkdir(parents=True, exist_ok=True)
    # Invalidate an earlier result before any input-dependent code runs. Only a
    # fully completed comparison below may replace this with PASS.
    (audit_dir / "pass_fail_summary.txt").write_text(
        "Status: FAIL\nAudit incomplete: comparison has not completed.\n", encoding="utf-8")

    try:
        branch_map = load_crosswalk(crosswalk)
        primitive = compare_primitive_cells(oracle_dir, perl_dir, branch_map, audit_dir)
        fusion = compare_fusion_groups(oracle_dir, perl_dir, branch_map, audit_dir, args.fusion_view)
    except (ValueError, OSError) as error:
        # A rejected input must not leave a previous PASS summary in this audit
        # directory. Comparison tables, if any, are not a completed audit.
        (audit_dir / "pass_fail_summary.txt").write_text(
            f"Status: FAIL\nInput validation error: {error}\n", encoding="utf-8")
        raise SystemExit(f"Input validation error: {error}") from error

    status_flag = "PASS" if primitive["pass"] and fusion["pass"] else "FAIL"
    summary_lines = [
        f"Status: {status_flag}",
        f"Primitive cell audit: {'PASS' if primitive['pass'] else 'FAIL'}",
        f"Fusion view: {fusion['fusion_view']}",
        f"Fusion group audit: {'PASS' if fusion['pass'] else 'FAIL'}",
        f"Shared genes: {primitive['shared_genes']}",
        f"Mapped branches: {primitive['mapped_branches']}",
        f"Expected compared cells: {primitive['expected_compared_cells']}",
        f"Actual compared cells: {primitive['actual_compared_cells']}",
        f"Unexpected mismatches: {primitive['unexpected_mismatches']}",
        f"Unmapped SplitAligner branches: {','.join(primitive['unmapped_split_cols']) if primitive['unmapped_split_cols'] else '(none)'}",
        f"Missing expected SplitAligner branches: {','.join(primitive['missing_splitaligner_branches']) if primitive['missing_splitaligner_branches'] else '(none)'}",
        f"Missing oracle branches: {','.join(primitive['missing_oracle_branches']) if primitive['missing_oracle_branches'] else '(none)'}",
        f"Uncovered oracle branches: {','.join(primitive['uncovered_oracle_branches']) if primitive['uncovered_oracle_branches'] else '(none)'}",
        f"Oracle-only genes: {','.join(primitive['oracle_only_genes']) if primitive['oracle_only_genes'] else '(none)'}",
        f"SplitAligner-only genes: {','.join(primitive['splitaligner_only_genes']) if primitive['splitaligner_only_genes'] else '(none)'}",
        f"Full table path: {primitive['full_table_path']}",
        f"Diff table path: {primitive['diff_table_path']}",
        f"Fusion-group rows checked: {fusion['rows_checked']}",
        f"Fusion-group mismatches: {fusion['unexpected_mismatches']}",
        f"Fusion full table path: {fusion['full_table_path']}",
        f"Fusion diff table path: {fusion['diff_table_path']}",
        f"Crosswalk mapped branches: {len(branch_map)}",
    ]
    (audit_dir / "pass_fail_summary.txt").write_text("\n".join(summary_lines) + "\n")

    if status_flag != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
