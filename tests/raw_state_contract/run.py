#!/usr/bin/env python3
"""Compare the declared Perl and Fast raw-state contracts on one fused split.

This checks semantic equivalence after reading the reference truth and recovery
ledgers; raw F/U text is deliberately not a common interchange format.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

if not __debug__:
    raise RuntimeError("Run this regression without -O/PYTHONOPTIMIZE; assertions are required.")

REPO = Path(__file__).resolve().parents[2]
REFERENCE = "((a,b),x,(c,d));\n"
FREE = {
    "g": "((a,c),b,d);",  # Exact unrecovered-fusion example; lengths absent.
    "recovered": "((a:1,b:2):3,c:4,d:5);",
    "zero": "((a:1,b:2):0,c:4,d:5);",
    "missing_length": "((a:1,b:2),c:4,d:5);",
    "unresolved": "(a:1,b:2,c:4,d:5);",
    "singleton": "((a:1,c:2):3,x:4,(b:5,d:6):7);",
}
FIXED_FULL = "((a:1,b:2):3,x:4,(c:5,d:6):7);"
FIXED = {
    # Paired finalization requires the same retained taxa for every gene.
    "g": FREE["recovered"],
    "recovered": FREE["recovered"],
    "zero": FREE["zero"],
    "missing_length": FREE["missing_length"],
    "unresolved": FREE["recovered"],
    "singleton": FIXED_FULL,
}
# Recovery is separate from numeric availability. An unresolved tree lacks the
# exact split, without establishing a particular alternative/conflicting split.
GROUP_VALUES = {"g": None, "recovered": 3, "zero": 0,
                "missing_length": None, "unresolved": None}
RECOVERED_GROUPS = {"recovered", "zero", "missing_length"}
# Preserve Kimi's exact lengthless example in matrix mode. For paired numeric
# finalization provide finite singleton lengths without changing its topology.
PAIRED_FREE = {**FREE, "g": "((a:1,c:2):3,b:4,d:5);"}


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def matrix(path):
    return {row.pop("gene", None) or row.pop("gene_id"): row for row in read_tsv(path)}


def split_key(side, total):
    return tuple(sorted((tuple(sorted(side)), tuple(sorted(total - side)))))


def run_checks(work, fast):
    work.mkdir()
    commands = []

    def command(name, argv):
        with (work / (name + ".log")).open("w", encoding="utf-8") as log:
            result = subprocess.run(argv, cwd=work, stdout=log, stderr=subprocess.STDOUT)
        commands.append({"name": name, "argv": list(map(str, argv)),
                         "cwd": str(work), "exit": result.returncode})
        (work / "COMMANDS.json").write_text(json.dumps(commands, indent=2) + "\n")
        assert result.returncode == 0, f"{name} failed; see {work / (name + '.log')}"

    (work / "reference.nwk").write_text(REFERENCE, encoding="utf-8")
    (work / "free.tsv").write_text("".join(f"{g}\t{t}\n" for g, t in FREE.items()), encoding="utf-8")
    for label, genes in (("free", FREE), ("fix", FIXED), ("paired_free", PAIRED_FREE)):
        (work / (label + ".nwk")).write_text("".join(g + t + "\n" for g, t in genes.items()), encoding="utf-8")
        command(label, ["perl", str(REPO / "SplitAligner.pl"), "--mode", "matrix",
                        "--species", "reference.nwk", "--gene", label + ".nwk", "--label", label])
    command("fast", [str(fast), "--reference", "reference.nwk", "--genes", "free.tsv", "--out", "fast"])
    command("finalize", ["perl", str(REPO / "SplitAligner.pl"), "--mode", "finalize",
                          "--free", "paired_free.matrix_with_fuse.txt", "--fix", "fix.matrix_with_fuse.txt",
                          "--final_label", "final", "--species_tree", "species_tree.forSplit.nwk"])

    context = json.loads((work / "fast/context.json").read_text())
    taxa = context["taxa"]
    total = set(taxa)
    fast_axes = {}
    for axis in context["axes"]:
        bits = int(axis["split_hex"], 16)
        side = {taxon for i, taxon in enumerate(taxa) if bits & (1 << i)}
        fast_axes[split_key(side, total)] = "A" + str(axis["id"])
    perl_axes = {}
    for line in (work / "free.primitive_axis.tsv").read_text().splitlines():
        branch, encoded = line.split("\t")
        a, b = encoded.split("||")
        assert set(a.split("..")) | set(b.split("..")) == total
        perl_axes[split_key(set(a.split("..")), total)] = branch
    assert set(perl_axes) == set(fast_axes) and len(perl_axes) == 7
    by_perl = {p: fast_axes[key] for key, p in perl_axes.items()}
    raw = matrix(work / "free.primitive_state.tsv")
    truth = matrix(work / "free_split_branch_label/free.primitive_truth.tsv")
    native = matrix(work / "fast/raw_states.tsv")
    final = matrix(work / "final.free.na_classified.txt")
    fixed_values = matrix(work / "fix.matrix_no_fuse.txt")
    fixed_states = matrix(work / "fix.primitive_state.tsv")
    groups = {row["gene"]: row for row in read_tsv(work / "free_split_branch_label/free.projected_groups.tsv")}
    final_groups = {row["gene"]: row for row in read_tsv(work / "final.free.projected_groups.tsv")}
    composites = {row["gene_id"]: row for row in map(json.loads, (work / "fast/composites.jsonl").read_text().splitlines())}
    support = {row["branch_id"]: row for row in read_tsv(work / "final.support_b.txt")}
    fast_support = {"A" + row["axis_id"]: row for row in read_tsv(work / "fast/support.tsv")}
    assert set(groups) == set(final_groups) == set(composites) == set(GROUP_VALUES)
    members = set(groups["g"]["members"].split("|"))
    assert len(members) == 2 and set(groups["recovered"]["members"].split("|")) == members
    mismatches = []
    for gene in FREE:
        for perl_axis, fast_axis in by_perl.items():
            if raw[gene][perl_axis] != native[gene][fast_axis]:
                mismatches.append([gene, perl_axis, raw[gene][perl_axis], fast_axis, native[gene][fast_axis]])
            normalized = "F" if truth[gene][perl_axis] == "NA_fuse" else raw[gene][perl_axis]
            assert normalized == native[gene][fast_axis], (gene, perl_axis, fast_axis)
        if gene == "singleton":
            for member in members:
                assert raw[gene][member] == native[gene][by_perl[member]] == "U"
                assert truth[gene][member] == "not_displayed"
                assert fixed_states[gene][member] == "D"
                assert float(fixed_values[gene][member]) > 0
                assert final[gene][member] == "NA_topo"
            continue
        assert {"A" + str(a) for a in composites[gene]["members"]} == {by_perl[m] for m in members}
        assert set(groups[gene]["members"].split("|")) == members
        recovered = gene in RECOVERED_GROUPS
        assert groups[gene]["status"] == ("recovered" if recovered else "not_displayed")
        assert composites[gene]["recovered"] is recovered
        assert composites[gene]["group_state"] == ("Mapped" if recovered else "NA_fuse_topo")
        assert final_groups[gene]["status"] == ("recovered" if recovered else "NA_fuse_topo")
        for member in members:
            assert truth[gene][member] == final[gene][member] == "NA_fuse"
            assert raw[gene][member] == ("F" if recovered else "U")
            assert native[gene][by_perl[member]] == "F"
        value = GROUP_VALUES[gene]
        assert groups[gene]["length"] == ("NA" if value is None else str(value))
        assert composites[gene]["value"] == value
        assert composites[gene]["numeric_available"] is (value is not None)
    assert len(mismatches) == 4 and {r[0] for r in mismatches} == {"g", "unresolved"}
    for member in members:
        for gene in ("g", "unresolved"):
            assert fixed_values[gene][member] == "NA"
            assert fixed_states[gene][member] == "F"
        # Do not equate percentages: paired Perl and topology-only Fast have
        # different denominator contracts and different zero-denominator text.
        # Only the singleton case contributes a fixed-tree denominator term;
        # neither unrecovered fused group supplies independent member evidence.
        assert support[member]["n_shared_genes"] == "6"
        assert support[member]["n_fix_non_na"] == "1"
        assert support[member]["n_free_non_na"] == "0"
        assert fast_support[by_perl[member]]["n_fused"] == "5"
        assert fast_support[by_perl[member]]["n_dec"] == "1"
        assert fast_support[by_perl[member]]["n_rec"] == "0"
    result = {"status": "PASS", "genes": len(FREE), "primitive_cells": len(FREE) * len(perl_axes),
              "raw_differences_expected": mismatches, "normalized_primitive_differences": 0,
              "group_recovery_and_member_truth": "PASS", "paired_support_exclusion": "PASS",
              "group_cases": len(GROUP_VALUES), "recovered_zero_length": "PASS",
              "recovered_missing_length": "PASS", "unresolved_nonrecovery": "PASS",
              "singleton_U_fixed_D_NA_topo_cells": len(members),
              "fast_binary": str(fast), "fast_binary_sha256": hashlib.sha256(fast.read_bytes()).hexdigest(),
              "source": str(REPO), "scope": "tiny unrooted Perl/Fast contract regression; no R runtime required"}
    (work / "RESULTS.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fast", required=True, type=Path, help="compiled Fast executable")
    parser.add_argument("--work-dir", type=Path, help="new directory retaining logs and outputs")
    args = parser.parse_args()
    fast = args.fast.resolve(strict=True)
    if args.work_dir:
        result = run_checks(args.work_dir.resolve(), fast)
    else:
        with tempfile.TemporaryDirectory(prefix="splitaligner-state-contract-") as tmp:
            result = run_checks(Path(tmp) / "run", fast)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
