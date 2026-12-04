#!/usr/bin/env python3
"""Exercise the make front door without compiling or running scientific panels.

The fake CMake executable records commands and can fail either phase. Its tiny
fake CLI checks dispatch and output-directory handling only; it is not a
scientific oracle. Native compilation and scientific regressions remain in the
separate platform workflow.
"""

import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import textwrap
import unittest


SOURCE = Path(__file__).resolve().parents[2]
MAKE = shutil.which("make")

FAKE_CMAKE = r'''
import json
import os
from pathlib import Path
import sys

args = sys.argv[1:]
log = Path(os.environ["BUILD_ENTRY_LOG"])
with log.open("a", encoding="utf-8") as handle:
    handle.write(json.dumps({"kind": "cmake", "args": args}) + "\n")

if args == ["--version"]:
    print("cmake version 3.31.0")
    sys.exit(0)

if "-S" in args and "-B" in args:
    if os.environ.get("BUILD_ENTRY_FAIL") == "configure":
        print("intentional configure failure", file=sys.stderr)
        sys.exit(13)
    source = Path(args[args.index("-S") + 1]).resolve()
    build = Path(args[args.index("-B") + 1]).resolve()
    build.mkdir(parents=True, exist_ok=True)
    multi_config = os.environ.get("BUILD_ENTRY_MULTI_CONFIG") == "1"
    configuration = ("CMAKE_GENERATOR:INTERNAL=Ninja Multi-Config\n"
                     "CMAKE_CONFIGURATION_TYPES:STRING=Debug;Release\n"
                     if multi_config else
                     "CMAKE_GENERATOR:INTERNAL=Unix Makefiles\n"
                     "CMAKE_BUILD_TYPE:STRING=Release\n")
    (build / "CMakeCache.txt").write_text(
        "CMAKE_HOME_DIRECTORY:INTERNAL=" + str(source) + "\n"
        + configuration, encoding="utf-8")
    sys.exit(0)

if "--build" in args:
    build = Path(args[args.index("--build") + 1]).resolve()
    if "--target" in args and args[args.index("--target") + 1] == "clean":
        # Deliberately do not remove anything: the wrapper must not delete
        # source/build data itself when delegating to CMake's clean target.
        sys.exit(0)
    if os.environ.get("BUILD_ENTRY_FAIL") == "build":
        print("intentional build failure", file=sys.stderr)
        sys.exit(19)
    runtime = build / "Release" if os.environ.get("BUILD_ENTRY_MULTI_CONFIG") == "1" else build
    runtime.mkdir(parents=True, exist_ok=True)
    for name in ("splitalignerfast", "saf"):
        program = runtime / name
        program.write_text("#!" + sys.executable + "\n" + os.environ["BUILD_ENTRY_FAKE_CLI"],
                           encoding="utf-8")
        program.chmod(0o755)
    print("FAKE_BUILD_FINISHED")
    sys.exit(0)

print("Unexpected fake CMake invocation: " + repr(args), file=sys.stderr)
sys.exit(2)
'''

FAKE_CLI = r'''
import json
import os
from pathlib import Path
import sys

args = sys.argv[1:]
with Path(os.environ["BUILD_ENTRY_LOG"]).open("a", encoding="utf-8") as handle:
    handle.write(json.dumps({"kind": "saf", "program": sys.argv[0], "args": args}) + "\n")
if args == ["--version"]:
    print("SplitAlignerFast stub for build-entry tests")
    sys.exit(0)
if "--out" in args:
    output = Path(args[args.index("--out") + 1])
    output.mkdir(parents=True, exist_ok=False)
    (output / "matrix.tsv").write_text("fixture\tvalue\n", encoding="utf-8")
    (output / "manifest.json").write_text('{"status":"COMPLETED"}\n', encoding="utf-8")
    sys.exit(0)
sys.exit(2)
'''

FAKE_CTEST = r'''
import json
import os
from pathlib import Path
import sys

with Path(os.environ["BUILD_ENTRY_LOG"]).open("a", encoding="utf-8") as handle:
    handle.write(json.dumps({"kind": "ctest", "args": sys.argv[1:]}) + "\n")
if os.environ.get("BUILD_ENTRY_FAIL") == "test":
    print("intentional test failure", file=sys.stderr)
    sys.exit(23)
print("FAKE_TESTS_FINISHED")
'''


@unittest.skipUnless(MAKE, "GNU make is needed to exercise the make entry point")
class BuildEntryTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="saf-build-entry-")
        self.addCleanup(self.temporary.cleanup)
        self.parent = Path(self.temporary.name).resolve()
        # Every positive test also exercises a source path containing spaces.
        self.root = self.parent / "source tree with spaces"
        (self.root / "fast").mkdir(parents=True)
        for relative in ("Makefile", "fast/build.sh", "fast/CMakeLists.txt",
                         "SplitAligner.pl"):
            shutil.copy2(SOURCE / relative, self.root / relative)
        (self.root / "examples/302mammal/input").mkdir(parents=True)
        for name in ("speciesTree302.nwk", "free_tree.examples.nwk",
                     "fix_tree.examples.nwk"):
            shutil.copy2(SOURCE / "examples/302mammal/input" / name,
                         self.root / "examples/302mammal/input" / name)
        runner = self.root / "examples/run.sh"
        runner.write_text(
            '#!/bin/sh\nprintf "%s\\n" "$*" > "$(dirname "$0")/called.txt"\n',
            encoding="utf-8")
        runner.chmod(0o755)
        self.log = self.parent / "calls.jsonl"
        self.cmake = self.parent / "fake tools" / "cmake with spaces"
        self.cmake.parent.mkdir()
        self.cmake.write_text("#!" + sys.executable + "\n" + textwrap.dedent(FAKE_CMAKE),
                              encoding="utf-8")
        self.cmake.chmod(0o755)
        ctest = self.cmake.parent / "ctest"
        ctest.write_text("#!" + sys.executable + "\n" + textwrap.dedent(FAKE_CTEST),
                         encoding="utf-8")
        ctest.chmod(0o755)
        self.env = os.environ.copy()
        for key in ("MAKEFLAGS", "MFLAGS", "MAKELEVEL", "JOBS", "CMAKE", "CTEST",
                    "GIT_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE", "BUILD_ENTRY_MULTI_CONFIG"):
            self.env.pop(key, None)
        self.env.update({"CMAKE": str(self.cmake),
                         "BUILD_ENTRY_LOG": str(self.log),
                         "BUILD_ENTRY_FAKE_CLI": textwrap.dedent(FAKE_CLI)})

    def run_make(self, target=None, extra_env=None):
        env = self.env.copy()
        env.update(extra_env or {})
        command = [MAKE]
        if target:
            command.append(target)
        return subprocess.run(command, cwd=self.root, env=env,
                              text=True, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, timeout=40)

    def calls(self, kind="cmake"):
        if not self.log.exists():
            return []
        rows = [json.loads(line) for line in self.log.read_text().splitlines()]
        return [row["args"] for row in rows if row["kind"] == kind]

    def configure_calls(self):
        return [args for args in self.calls() if "-S" in args]

    def build_calls(self):
        return [args for args in self.calls() if "--build" in args]

    def assert_ok(self, result):
        self.assertEqual(result.returncode, 0, result.stdout)

    def test_default_build_is_release_cli_only_and_handles_spaces(self):
        result = self.run_make()
        self.assert_ok(result)
        config, = self.configure_calls()
        self.assertEqual(Path(config[config.index("-S") + 1]).resolve(),
                         self.root / "fast")
        self.assertEqual(Path(config[config.index("-B") + 1]).resolve(),
                         self.root / "build-fast")
        self.assertIn("-DCMAKE_BUILD_TYPE=Release", config)
        self.assertNotIn("-DSAF_REQUIRE_PYTHON_TESTS=ON", config)
        build, = self.build_calls()
        self.assertEqual(build[build.index("--target") + 1], "splitalignerfast")
        self.assertEqual(build[build.index("--parallel") + 1], "2")
        self.assertTrue((self.root / "build-fast/splitalignerfast").is_file())
        for name in ("splitalignerfast", "saf"):
            self.assertEqual((self.root / "bin" / name).read_bytes(),
                             (self.root / "build-fast" / name).read_bytes())
        self.assertFalse((self.root / ".splitaligner-build.lock").exists())

    def test_jobs_can_be_overridden(self):
        self.assert_ok(self.run_make(extra_env={"JOBS": "3"}))
        build, = self.build_calls()
        self.assertEqual(build[build.index("--parallel") + 1], "3")

    def seed_stale_build_cli(self):
        build = self.root / "build-fast"
        build.mkdir()
        stale = build / "splitalignerfast"
        stale.write_text("#!/bin/sh\necho STALE_ROOT_CLI_EXECUTED >&2\nexit 41\n",
                         encoding="utf-8")
        stale.chmod(0o755)
        return stale

    def test_multi_config_build_reports_release_not_stale_root_cli(self):
        stale = self.seed_stale_build_cli()
        original = stale.read_bytes()
        result = self.run_make(extra_env={"BUILD_ENTRY_MULTI_CONFIG": "1"})
        self.assert_ok(result)
        release = self.root / "build-fast/Release/splitalignerfast"
        self.assertTrue(release.is_file())
        self.assertIn('"{}" --version'.format(self.root / "bin/splitalignerfast"), result.stdout)
        self.assertEqual((self.root / "bin/splitalignerfast").read_bytes(), release.read_bytes())
        self.assertNotIn('"{}" --version'.format(stale), result.stdout)
        self.assertNotIn("STALE_ROOT_CLI_EXECUTED", result.stdout)
        self.assertEqual(stale.read_bytes(), original)
        self.assertEqual(self.calls("saf"), [])
        build, = self.build_calls()
        self.assertEqual(build[build.index("--config") + 1], "Release")

    def test_multi_config_example_executes_release_not_stale_root_cli(self):
        stale = self.seed_stale_build_cli()
        original = stale.read_bytes()
        result = self.run_make("example", {"BUILD_ENTRY_MULTI_CONFIG": "1"})
        self.assert_ok(result)
        release = self.root / "build-fast/Release/splitalignerfast"
        self.assertNotIn("STALE_ROOT_CLI_EXECUTED", result.stdout)
        self.assertEqual(stale.read_bytes(), original)
        rows = [json.loads(line) for line in self.log.read_text().splitlines()]
        execution, = [row for row in rows if row["kind"] == "saf"]
        self.assertEqual(Path(execution["program"]), self.root / "bin/splitalignerfast")
        self.assertEqual((self.root / "bin/splitalignerfast").read_bytes(), release.read_bytes())
        args = execution["args"]
        output = Path(args[args.index("--out") + 1])
        self.assertEqual((output / "matrix.tsv").read_text(), "fixture\tvalue\n")
        build, = self.build_calls()
        self.assertEqual(build[build.index("--config") + 1], "Release")

    def test_test_target_requires_python_and_builds_all_targets(self):
        result = self.run_make("test")
        self.assert_ok(result)
        config, = self.configure_calls()
        self.assertIn("-DSAF_REQUIRE_PYTHON_TESTS=ON", config)
        build, = self.build_calls()
        self.assertNotIn("--target", build)
        self.assertEqual(build[build.index("--parallel") + 1], "2")
        ctest, = self.calls("ctest")
        self.assertIn("--output-on-failure", ctest)

    def test_test_target_propagates_a_failed_test(self):
        result = self.run_make("test", {"BUILD_ENTRY_FAIL": "test"})
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("intentional test failure", result.stdout)
        self.assertEqual(len(self.calls("ctest")), 1)
        self.assertNotIn("FAKE_TESTS_FINISHED", result.stdout)

    def test_invalid_jobs_are_rejected_before_configuration(self):
        for value in ("0", "-1", "two", "2; false", "1.5"):
            with self.subTest(jobs=value):
                if self.log.exists():
                    self.log.unlink()
                result = self.run_make(extra_env={"JOBS": value})
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertIn("JOBS", result.stdout)
                self.assertEqual(self.configure_calls(), [])
                self.assertEqual(self.build_calls(), [])

    def test_missing_cmake_is_a_clear_failure(self):
        result = self.run_make(extra_env={"CMAKE": str(self.parent / "missing-cmake")})
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("cmake", result.stdout.lower())
        self.assertFalse((self.root / "build-fast/splitalignerfast").exists())

    def test_configuration_failure_stops_before_build(self):
        result = self.run_make(extra_env={"BUILD_ENTRY_FAIL": "configure"})
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("intentional configure failure", result.stdout)
        self.assertEqual(len(self.configure_calls()), 1)
        self.assertEqual(self.build_calls(), [])
        self.assertEqual(self.calls("saf"), [])
        self.assertNotIn("FAKE_BUILD_FINISHED", result.stdout)

    def test_build_failure_is_not_reported_as_success(self):
        result = self.run_make(extra_env={"BUILD_ENTRY_FAIL": "build"})
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("intentional build failure", result.stdout)
        self.assertEqual(len(self.build_calls()), 1)
        self.assertEqual(self.calls("saf"), [])
        self.assertFalse((self.root / "build-fast/splitalignerfast").exists())
        self.assertFalse((self.root / "bin").exists())
        self.assertFalse((self.root / ".splitaligner-build.lock").exists())
        self.assertNotIn("FAKE_BUILD_FINISHED", result.stdout)

    def test_build_directory_cannot_be_a_regular_file(self):
        occupied = self.root / "build-fast"
        occupied.write_bytes(b"keep this user's file\n")
        result = self.run_make()
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertEqual(occupied.read_bytes(), b"keep this user's file\n")
        self.assertEqual(self.configure_calls(), [])

    def test_build_directory_cannot_redirect_through_a_symlink(self):
        target = self.parent / "external build"
        target.mkdir()
        sentinel = target / "user.txt"
        sentinel.write_bytes(b"do not modify\n")
        try:
            (self.root / "build-fast").symlink_to(target, target_is_directory=True)
        except (OSError, NotImplementedError) as error:
            self.skipTest("Cannot create directory symlink: " + str(error))
        result = self.run_make()
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertEqual(sentinel.read_bytes(), b"do not modify\n")
        self.assertEqual(list(target.iterdir()), [sentinel])
        self.assertEqual(self.configure_calls(), [])

    def test_dangling_build_directory_symlink_is_rejected(self):
        target = self.parent / "not created"
        try:
            (self.root / "build-fast").symlink_to(target, target_is_directory=True)
        except (OSError, NotImplementedError) as error:
            self.skipTest("Cannot create directory symlink: " + str(error))
        result = self.run_make()
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertFalse(target.exists())
        self.assertEqual(self.configure_calls(), [])

    @unittest.skipUnless(shutil.which("git"), "Git is needed for the ancestor test")
    def test_source_archive_does_not_borrow_parent_git_revision(self):
        subprocess.run(["git", "init", "-q"], cwd=self.parent, check=True,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=self.env)
        subprocess.run(["git", "-c", "user.name=Build entry test", "-c",
                        "user.email=build-entry@example.invalid", "commit",
                        "--allow-empty", "-qm", "unrelated parent"],
                       cwd=self.parent, check=True, stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE, env=self.env)
        parent_sha = subprocess.check_output(["git", "rev-parse", "HEAD"],
                                             cwd=self.parent, text=True,
                                             env=self.env).strip()
        self.assert_ok(self.run_make())
        config, = self.configure_calls()
        self.assertNotIn(parent_sha, " ".join(config))
        declarations = [arg.split("=", 1)[1] for arg in config
                        if arg.startswith("-DSAF_BUILD_COMMIT=")]
        self.assertIn(declarations, ([], ["unknown"]))

    def test_help_does_not_require_cmake(self):
        result = self.run_make("help", {"CMAKE": str(self.parent / "missing-cmake")})
        self.assert_ok(result)
        self.assertIn("make", result.stdout.lower())
        self.assertEqual(self.calls(), [])
        self.assertFalse((self.root / "build-fast").exists())

    def test_perl_example_does_not_require_cmake(self):
        result = self.run_make("perl-example", {"CMAKE": str(self.parent / "missing-cmake")})
        self.assert_ok(result)
        self.assertEqual((self.root / "examples/called.txt").read_text().strip(), "toy")
        self.assertEqual(self.calls(), [])

    def test_clean_delegates_and_preserves_results_and_unrelated_files(self):
        self.assert_ok(self.run_make())
        keep_build = self.root / "build-fast/user.txt"
        keep_build.write_bytes(b"unrelated build note\n")
        keep_bin = self.root / "bin/user.txt"
        keep_bin.write_bytes(b"unrelated bin note\n")
        keep_result = self.root / "examples/old-results.txt"
        keep_result.write_bytes(b"existing results\n")
        self.log.unlink()
        result = self.run_make("clean")
        self.assert_ok(result)
        self.assertTrue((self.root / "build-fast/CMakeCache.txt").is_file())
        self.assertEqual(keep_build.read_bytes(), b"unrelated build note\n")
        self.assertEqual(keep_result.read_bytes(), b"existing results\n")
        self.assertEqual(keep_bin.read_bytes(), b"unrelated bin note\n")
        for name in ("splitalignerfast", "saf"):
            self.assertFalse((self.root / "bin" / name).exists())
        self.assertTrue((self.root / "bin/.splitaligner-generated-bin").is_file())
        self.assertEqual(self.configure_calls(), [])
        build, = self.build_calls()
        self.assertEqual(build[build.index("--target") + 1], "clean")

    def test_clean_rejects_a_foreign_cmake_cache(self):
        build = self.root / "build-fast"
        build.mkdir()
        cache = build / "CMakeCache.txt"
        cache.write_text("CMAKE_HOME_DIRECTORY:INTERNAL=/some/other/project\n")
        sentinel = build / "user.txt"
        sentinel.write_bytes(b"keep this file\n")
        result = self.run_make("clean")
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertEqual(sentinel.read_bytes(), b"keep this file\n")
        self.assertTrue(cache.exists())
        self.assertEqual(self.build_calls(), [])

    def test_unmarked_bin_directory_is_preserved(self):
        target = self.root / "bin"
        target.mkdir()
        sentinel = target / "splitalignerfast"
        sentinel.write_bytes(b"user installation\n")
        result = self.run_make()
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("not a generated", result.stdout)
        self.assertEqual(sentinel.read_bytes(), b"user installation\n")
        self.assertEqual(self.calls(), [])
        self.assertFalse((self.root / ".splitaligner-build.lock").exists())

    def test_bin_directory_symlink_is_preserved(self):
        target = self.parent / "outside-bin"
        target.mkdir()
        sentinel = target / "splitalignerfast"
        sentinel.write_bytes(b"user installation\n")
        try:
            (self.root / "bin").symlink_to(target, target_is_directory=True)
        except (OSError, NotImplementedError) as error:
            self.skipTest("Cannot create directory symlink: " + str(error))
        result = self.run_make()
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("symbolic-link program directory", result.stdout)
        self.assertEqual(sentinel.read_bytes(), b"user installation\n")
        self.assertEqual(self.calls(), [])

    def test_generated_bin_program_symlink_is_preserved_even_on_clean(self):
        self.assert_ok(self.run_make())
        target = self.parent / "external-program"
        target.write_bytes(b"user program\n")
        program = self.root / "bin/splitalignerfast"
        program.unlink()
        try:
            program.symlink_to(target)
        except (OSError, NotImplementedError) as error:
            self.skipTest("Cannot create file symlink: " + str(error))
        for action in (None, "clean"):
            with self.subTest(action=action):
                result = self.run_make(action)
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertIn("symbolic-link program", result.stdout)
                self.assertTrue(program.is_symlink())
                self.assertEqual(target.read_bytes(), b"user program\n")

    def test_build_lock_prevents_a_competing_invocation(self):
        lock = self.root / ".splitaligner-build.lock"
        lock.mkdir()
        owner = lock / "owner"
        owner.write_bytes(b"another process\n")
        result = self.run_make()
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("Another build may be running", result.stdout)
        self.assertEqual(owner.read_bytes(), b"another process\n")
        self.assertEqual(self.calls(), [])

    def test_failed_build_retains_previous_bin_and_releases_lock(self):
        self.assert_ok(self.run_make())
        prior = {name: (self.root / "bin" / name).read_bytes()
                 for name in ("splitalignerfast", "saf")}
        result = self.run_make(extra_env={"BUILD_ENTRY_FAIL": "build"})
        self.assertNotEqual(result.returncode, 0, result.stdout)
        for name, content in prior.items():
            self.assertEqual((self.root / "bin" / name).read_bytes(), content)
        self.assertFalse((self.root / ".splitaligner-build.lock").exists())
        self.assertEqual(list((self.root / "bin").glob(".stage.*")), [])

    def test_rebuild_restores_missing_bin_entry(self):
        self.assert_ok(self.run_make())
        (self.root / "bin/splitalignerfast").unlink()
        result = self.run_make()
        self.assert_ok(result)
        self.assertEqual((self.root / "bin/splitalignerfast").read_bytes(),
                         (self.root / "build-fast/splitalignerfast").read_bytes())

    def test_repeated_example_runs_keep_previous_results(self):
        self.assert_ok(self.run_make("example"))
        first_calls = [args for args in self.calls("saf") if "--out" in args]
        first, = first_calls
        first_dir = Path(first[first.index("--out") + 1])
        original = (first_dir / "matrix.tsv").read_bytes()
        self.assert_ok(self.run_make("example"))
        example_calls = [args for args in self.calls("saf") if "--out" in args]
        self.assertEqual(len(example_calls), 2)
        second_dir = Path(example_calls[1][example_calls[1].index("--out") + 1])
        self.assertNotEqual(first_dir, second_dir)
        self.assertEqual((first_dir / "matrix.tsv").read_bytes(), original)
        self.assertTrue((second_dir / "matrix.tsv").is_file())
        for args in example_calls:
            self.assertEqual(args[args.index("--gene-format") + 1], "prefix-newick")
            self.assertEqual(Path(args[args.index("--reference") + 1]).name,
                             "speciesTree302.nwk")
            self.assertEqual(Path(args[args.index("--genes") + 1]).name,
                             "free_tree.examples.nwk")


if __name__ == "__main__":
    unittest.main(verbosity=2)
