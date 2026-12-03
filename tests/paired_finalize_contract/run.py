#!/usr/bin/env python3
"""Tiny paired-finalize precondition and undefined-Support regressions."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
CASES = json.loads(Path(__file__).with_name("fixtures.json").read_text())
if not __debug__:
    raise RuntimeError("Assertions are required; do not use Python -O.")


def snapshot(path):
    return {str(p.relative_to(path)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in path.rglob("*") if p.is_file() and p.suffix != ".log"}


def run(work):
    work.mkdir(parents=True)
    commands, results = [], []

    def command(d, name, args, error=None, gene=None):
        argv = ["perl", str(ROOT / args[0]), *args[1:]]
        result = subprocess.run(argv, cwd=d, env={**os.environ, "LC_ALL": "C"},
                                capture_output=True, text=True)
        (d / (name + ".log")).write_text(result.stdout + result.stderr)
        commands.append({"argv": argv, "cwd": str(d), "exit": result.returncode})
        (work / "COMMANDS.json").write_text(json.dumps(commands, indent=2) + "\n")
        if error is None:
            assert result.returncode == 0, result.stderr
        else:
            assert result.returncode != 0 and error in result.stderr, result.stderr
            assert "Paired finalize gene '" + gene + "' branch B" in result.stderr, result.stderr
        return result

    for name, fixture in CASES.items():
        d = work / name
        d.mkdir()
        for filename in ("species.nwk", "fix.nwk", "free.nwk"):
            (d / filename).write_text(fixture[filename])
        for role in ("free", "fix"):
            command(d, role, ["SplitAligner.pl", "--mode", "matrix", "--species", "species.nwk",
                              "--gene", role + ".nwk", "--label", role])
        before = snapshot(d)
        args = ["SplitAligner.pl", "--mode", "finalize", "--free", "free.matrix_with_fuse.txt",
                "--fix", "fix.matrix_with_fuse.txt", "--species_tree", "species_tree.forSplit.nwk",
                "--final_label", "final"]
        error, gene = fixture["error"], fixture.get("error_gene")
        command(d, "finalize", args, error, gene)
        if error:
            assert snapshot(d) == before, "Rejected controller changed matrix/input artifacts"
            helper = ["scripts/confirm_na_structure.pl", "--fix", "fix.matrix_with_fuse.txt",
                      "--free", "free.matrix_with_fuse.txt", "--fix_state", "fix.primitive_state.tsv",
                      "--free_state", "free.primitive_state.tsv", "--accounting", "direct.accounting.json",
                      "-o", "direct"]
            for role in ("fix", "free"):
                for kind, option in (("primitive_truth", "truth"), ("projected_groups", "groups")):
                    helper += ["--" + role + "_" + option,
                               f"{role}_split_branch_label/{role}.{kind}.tsv"]
            command(d, "direct", helper, error, gene)
            assert snapshot(d) == before, "Rejected helper wrote classified/accounting artifacts"
        else:
            rows = list(csv.DictReader((d / "final.support_b.txt").open(), delimiter="\t"))
            for row in rows:
                nfix, nfree = int(row["n_fix_non_na"]), int(row["n_free_non_na"])
                assert 0 <= nfree <= nfix
                if nfix == 0:
                    assert row["support_percent"] == row["discordance_percent"] == "NA"
                else:
                    assert abs(float(row["support_percent"]) - 100 * nfree / nfix) < 1e-8
            tree = (d / "species_tree.support_b.nwk").read_text()
            if name == "F2_six_species":
                by_branch = {r["branch_id"]: r for r in rows}
                assert by_branch["B7"]["support_percent"] == by_branch["B9"]["support_percent"] == "NA"
                assert tree.strip() == "((A,B),C,(D,(E,F)66.6666666667));"
            if name == "F2_genuine_zero":
                assert any(int(r["n_fix_non_na"]) > 0 and r["support_percent"] == "0.0000000000" for r in rows)
                assert "(E,F)0.0000000000" in tree
            if name == "F2_duplicate_display_root":
                assert all(r["support_percent"] == "NA" for r in rows)
                assert tree.strip() == "((A,B),(C,D));"
                assert "duplicate_unrooted_split_loser_of=" in (d / "species_tree.branch_map.txt").read_text()
            if name == "F2_duplicate_display_root_positive":
                assert all(r["support_percent"] == "100.0000000000" for r in rows)
                assert tree.count("100.0000000000") == 2
        results.append({"case": name, "status": "PASS", "finalize": "rejected" if error else "accepted"})

    # Hand-built legacy/helper inputs must not use nonfinite or blank D values
    # to evade the finite-evidence requirement. No manifest editing is needed.
    d = work / "F2_genuine_zero"
    for role in ("fix", "free"):
        for i, bad in enumerate(("NaN", "Inf", "", "1e999")):
            rows = (d / (role + ".matrix_with_fuse.txt")).read_text().splitlines()
            fields = rows[1].split("\t")
            fields[1] = bad  # B1 is an independently recovered terminal.
            rows[1] = "\t".join(fields)
            filename = f"{role}-bad-{i}.txt"
            (d / filename).write_text("\n".join(rows) + "\n")
            before = snapshot(d)
            argv = ["scripts/confirm_na_structure.pl", "--fix", filename if role == "fix" else "fix.matrix_with_fuse.txt",
                    "--free", filename if role == "free" else "free.matrix_with_fuse.txt",
                    "--fix_state", "fix.primitive_state.tsv", "--free_state", "free.primitive_state.tsv",
                    "-o", f"bad-{role}-{i}"]
            command(d, f"nonnumeric-{role}-{i}", argv,
                    role.upper() + " recovered singleton has no finite branch length", "g")
            assert snapshot(d) == before

    # A failed replacement cannot disturb a completed run or its ownership.
    d = work / "F2_six_species"
    (d / "invalid.nwk").write_text("g1((A,B),D,(E,F));\ng2((A,B),E,(D,F));\ng3((A,D),B,(E,F));\n")
    command(d, "invalid-matrix", ["SplitAligner.pl", "--mode", "matrix", "--species", "species.nwk",
                                  "--gene", "invalid.nwk", "--label", "free", "--force"])
    before = snapshot(d)
    command(d, "force-invalid", ["SplitAligner.pl", "--mode", "finalize", "--free", "free.matrix_with_fuse.txt",
                                 "--fix", "fix.matrix_with_fuse.txt", "--final_label", "final",
                                 "--species_tree", "species_tree.forSplit.nwk", "--force"],
            "FREE recovered singleton has no finite branch length", "g1")
    assert snapshot(d) == before, "Failed force replacement changed prior artifacts"
    result = {"status": "PASS", "matrix_pairs": len(CASES), "cases": results,
              "controller_rejections": sum(c["error"] is not None for c in CASES.values()),
              "direct_helper_rejections": sum(c["error"] is not None for c in CASES.values()),
              "direct_helper_nonfinite_blank_rejections": 8,
              "failed_force_preserves_prior_outputs": True,
              "source": str(ROOT)}
    (work / "RESULTS.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-dir", type=Path, help="new directory retaining evidence")
    args = parser.parse_args()
    if args.work_dir:
        run(args.work_dir.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix="splitaligner-paired-contract-") as temp:
            run(Path(temp) / "run")
