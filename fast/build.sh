#!/bin/sh
# Common local build commands for macOS, Linux and MSYS2 UCRT64.
set -eu

fail() { printf 'SplitAligner build: %s\n' "$*" >&2; exit 1; }
absolute_command() {
    command_path=$(command -v "$1") || return 1
    command_dir=$(CDPATH= cd -- "$(dirname -- "$command_path")" && pwd -P) || return 1
    printf '%s/%s\n' "$command_dir" "$(basename -- "$command_path")"
}
root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd -P)
source_dir="$root/fast"
build_dir="$root/build-fast"
bin_dir="$root/bin"
marker="$bin_dir/.splitaligner-generated-bin"
action=${1:-build}
[ "$#" -le 1 ] || fail 'Use make, make test, make example, make perl-example, or make clean.'
case "$action" in
    help)
        cat <<'EOF'
make               Build the Fast command-line program (Release, two build jobs).
make example       Build Fast and run the supplied seven-gene mammal example.
make perl-example  Run the same bundled paired Perl example; no compilation.
make test          Build and run the Fast regression suite (Python 3.8+ required).
make clean         Remove compiled targets, keeping configuration and example results.

Run Fast from ./bin/splitalignerfast (./bin/splitalignerfast.exe on Windows).
The old saf command remains available for existing scripts.
Source builds need CMake 3.16+, a C++17 compiler, and OpenSSL development files.
Windows source builds use the MSYS2 UCRT64 terminal with GNU make and Ninja.
Optional overrides: CMAKE=/path/to/cmake and JOBS=4. No options are needed normally.
EOF
        exit 0 ;;
    perl-example)
        command -v perl >/dev/null 2>&1 || fail 'Perl is missing. Install Perl (Strawberry Perl on Windows), then retry.'
        command -v bash >/dev/null 2>&1 || fail 'Bash is needed for this example runner.'
        cd "$root"
        bash examples/run.sh toy
        printf '\nOpen this result:\n  %s\n' "$root/examples/302mammal/run/final.free.na_classified.txt"
        exit 0 ;;
    build|test|example|clean) ;;
    *) fail "Unknown action: $action. Run make help." ;;
esac

# Only one front-door invocation may change this build tree at a time. A stale
# lock is deliberately not removed automatically: a different process may own it.
lock_dir="$root/.splitaligner-build.lock"
if ! mkdir "$lock_dir" 2>/dev/null; then
    fail "Another build may be running. If no build is running, remove $lock_dir and retry."
fi
printf '%s\n' "PID $$" > "$lock_dir/owner"
bin_stage=
cleanup() {
    if [ -n "$bin_stage" ]; then
        rm -f "$bin_stage/splitalignerfast" "$bin_stage/saf" \
            "$bin_stage/splitalignerfast.exe" "$bin_stage/saf.exe"
        rmdir "$bin_stage" 2>/dev/null || :
    fi
    rm -f "$lock_dir/owner"
    rmdir "$lock_dir" 2>/dev/null || :
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM HUP

# bin/ belongs to this driver only when it carries our marker. Do not overwrite
# an unrelated installation, or follow links when refreshing generated programs.
check_bin() {
    [ ! -L "$bin_dir" ] || fail "Refusing a symbolic-link program directory: $bin_dir"
    if [ -e "$bin_dir" ]; then
        [ -d "$bin_dir" ] || fail "The program path is not a directory: $bin_dir"
        [ ! -L "$marker" ] && [ -f "$marker" ] &&
            [ "$(cat "$marker")" = splitaligner-build-bin-v1 ] ||
            fail "bin is not a generated SplitAligner build directory; keep it and use a fresh source folder."
        for name in splitalignerfast saf splitalignerfast.exe saf.exe; do
            path="$bin_dir/$name"
            [ ! -L "$path" ] || fail "Refusing a symbolic-link program: $path"
            [ ! -e "$path" ] || [ -f "$path" ] || fail "The program path is not a regular file: $path"
        done
    fi
}
check_bin

[ ! -L "$build_dir" ] || fail "Refusing a symbolic-link build directory: $build_dir"
[ ! -e "$build_dir" ] || [ -d "$build_dir" ] || fail "The build path is not a directory: $build_dir"

platform=$(uname -s)
windows=no
case "$platform" in
    MINGW*|MSYS*)
        [ "${MSYSTEM:-}" = UCRT64 ] || fail 'Open the MSYS2 UCRT64 terminal, then run make again.'
        windows=yes ;;
esac
dependency_hint() {
    case "$platform" in
        Darwin) printf '%s\n' 'Install Xcode Command Line Tools, then: brew install cmake openssl@3' >&2 ;;
        MINGW*|MSYS*) printf '%s\n' 'In MSYS2 UCRT64: pacman -S --needed make mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-ninja mingw-w64-ucrt-x86_64-openssl' >&2 ;;
        *) printf '%s\n' 'On Ubuntu/Debian: sudo apt-get install build-essential cmake libssl-dev' 'On other systems, install CMake, a C++17 compiler and OpenSSL development files.' >&2 ;;
    esac
}
cmake_requested=${CMAKE:-cmake}
if ! cmake=$(absolute_command "$cmake_requested"); then
    dependency_hint
    fail "CMake is missing: $cmake_requested"
fi

# CMake also rejects a foreign cache. Check here so clean cannot act on one.
if [ -f "$build_dir/CMakeCache.txt" ]; then
    cached_source=$(sed -n 's/^CMAKE_HOME_DIRECTORY:INTERNAL=//p' "$build_dir/CMakeCache.txt")
    expected_source=$source_dir
    if [ "$windows" = yes ]; then expected_source=$(cygpath -m "$source_dir"); fi
    [ "$cached_source" = "$expected_source" ] || fail "build-fast belongs to another source tree; keep it and use a fresh source folder."
fi
if [ "$action" = clean ]; then
    if [ -f "$build_dir/CMakeCache.txt" ]; then
        "$cmake" --build "$build_dir" --config Release --target clean
    fi
    if [ -d "$bin_dir" ]; then
        rm -f "$bin_dir/splitalignerfast" "$bin_dir/saf" \
            "$bin_dir/splitalignerfast.exe" "$bin_dir/saf.exe"
    fi
    printf '%s\n' 'Compiled targets cleaned. Configuration and example results are retained.'
    exit 0
fi

jobs=${JOBS:-2}
case "$jobs" in ''|*[!0-9]*) fail 'JOBS must be a positive integer.' ;; esac
[ "$jobs" -gt 0 ] 2>/dev/null || fail 'JOBS must be a positive integer.'

# A source archive can live inside an unrelated Git repository. Do not attribute
# its binary to that ancestor, or a modified working tree to a clean commit.
revision=unknown
if command -v git >/dev/null 2>&1; then
    git_root=$(git -C "$root" rev-parse --show-toplevel 2>/dev/null || :)
    if [ -n "$git_root" ] && [ -d "$git_root" ]; then
        git_root=$(CDPATH= cd -- "$git_root" && pwd -P)
    fi
    if [ "$git_root" = "$root" ] &&
       [ -z "$(git -C "$root" status --porcelain --untracked-files=normal)" ]; then
        revision=$(git -C "$root" rev-parse HEAD)
    fi
fi

require_python=OFF
if [ "$action" = test ]; then require_python=ON; fi
set -- -S "$source_dir" -B "$build_dir" -DCMAKE_BUILD_TYPE=Release \
    "-DSAF_BUILD_COMMIT=$revision" "-DSAF_REQUIRE_PYTHON_TESTS=$require_python"
openssl_root=${OPENSSL_ROOT_DIR:-}
if [ "$windows" = yes ]; then
    command -v ninja >/dev/null 2>&1 || { dependency_hint; fail 'Ninja is missing.'; }
    set -- "$@" -G Ninja
    openssl_root=${openssl_root:-$(cygpath -m /ucrt64)}
    if [ "$action" = test ]; then
        [ -x /ucrt64/bin/python.exe ] || fail 'Install native Python with: pacman -S --needed mingw-w64-ucrt-x86_64-python'
        set -- "$@" "-DPython3_EXECUTABLE=$(cygpath -m /ucrt64/bin/python.exe)"
    fi
elif [ "$platform" = Darwin ] && [ -z "$openssl_root" ] && command -v brew >/dev/null 2>&1; then
    brew_openssl=$(brew --prefix openssl@3 2>/dev/null || :)
    if [ -n "$brew_openssl" ] && [ -d "$brew_openssl" ]; then openssl_root=$brew_openssl; fi
fi
if [ -n "$openssl_root" ]; then set -- "$@" "-DOPENSSL_ROOT_DIR=$openssl_root"; fi
if ! "$cmake" "$@"; then
    dependency_hint
    fail 'Configuration failed; see the error above. Nothing was installed automatically.'
fi

if [ "$action" = test ]; then
    "$cmake" --build "$build_dir" --config Release --parallel "$jobs"
    ctest=${CTEST:-${cmake%/*}/ctest}
    if [ "$windows" = yes ] && ! command -v "$ctest" >/dev/null 2>&1; then ctest="$ctest.exe"; fi
    ctest=$(absolute_command "$ctest") || fail 'CTest is missing; install the complete CMake package.'
    (cd "$build_dir" && "$ctest" -C Release --output-on-failure)
else
    "$cmake" --build "$build_dir" --config Release --parallel "$jobs" --target splitalignerfast
fi
runtime_dir=$build_dir
configurations=$(sed -n 's/^CMAKE_CONFIGURATION_TYPES:STRING=//p' "$build_dir/CMakeCache.txt")
if [ -n "$configurations" ]; then runtime_dir="$build_dir/Release"; fi
suffix=
if [ "$windows" = yes ]; then suffix=.exe; fi
for name in splitalignerfast saf; do
    [ -x "$runtime_dir/$name$suffix" ] || fail "Build completed but the program was not found: $runtime_dir/$name$suffix"
done
check_bin
if [ ! -d "$bin_dir" ]; then
    mkdir "$bin_dir" || fail "Cannot create program directory: $bin_dir"
    printf '%s\n' splitaligner-build-bin-v1 > "$marker"
fi
# Stage complete copies before replacing either entry. Old usable executables
# survive compiler/copy failures; no symlink or shared-library path is required.
bin_stage=$(mktemp -d "$bin_dir/.stage.XXXXXX")
for name in splitalignerfast saf; do
    cp -p "$runtime_dir/$name$suffix" "$bin_stage/$name$suffix"
done
check_bin
for name in splitalignerfast saf; do
    mv -f "$bin_stage/$name$suffix" "$bin_dir/$name$suffix"
done
rmdir "$bin_stage"
bin_stage=
saf="$bin_dir/splitalignerfast$suffix"
printf '\nFast is ready:\n  "%s" --version\nRun the supplied data with: make example\n' "$saf"

if [ "$action" = example ]; then
    output_parent="$root/examples/fast-runs"
    [ ! -L "$output_parent" ] || fail 'Refusing a symbolic-link example output directory.'
    mkdir -p "$output_parent"
    run_dir=$(mktemp -d "$output_parent/run.XXXXXX")
    "$saf" --reference "$root/examples/302mammal/input/speciesTree302.nwk" \
        --genes "$root/examples/302mammal/input/free_tree.examples.nwk" \
        --gene-format prefix-newick --scope matrix --role free --out "$run_dir/results"
    printf '\nOpen this result:\n  %s\n' "$run_dir/results/matrix.tsv"
fi
