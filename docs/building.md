# Build and try SplitAligner locally

This is the source-build entry point. A precompiled Fast download does not need
these build tools. Perl itself does not need compilation.

From the extracted source folder:

```sh
make
make example
```

`make` builds the Fast command-line program in Release mode. `make example`
runs the supplied seven-gene, 302-species sample and prints the location of
`matrix.tsv`. Each Fast example run gets a new results folder, so repeating
the command keeps earlier results. The executable is `./bin/splitalignerfast`
(`./bin/splitalignerfast.exe` in MSYS2 UCRT64). The old `saf` command is
built and installed alongside it for existing scripts.

To try the paired Perl workflow instead:

```sh
make perl-example
```

This runs the existing bundled example; it does not build Fast or require
CMake. Open `examples/302mammal/run/final.free.na_classified.txt` afterwards.
It contains five shared genes by 601 original branches. Repeating this command
uses the existing example runner's ownership checks for its generated files.

## Source-build requirements

Fast needs GNU make, CMake 3.16 or later, a C++17 compiler, and OpenSSL development
files (1.1 or later). The build discovers the usual Homebrew OpenSSL location
on macOS and the UCRT64 location on Windows. It does not install anything
automatically or request administrator access.

- **macOS:** install Xcode Command Line Tools and, using Homebrew,
  `brew install cmake openssl@3`.
- **Ubuntu/Debian:** `sudo apt-get install build-essential cmake libssl-dev`.
- **Windows source builds:** use the **MSYS2 UCRT64** terminal and install
  `make`, `mingw-w64-ucrt-x86_64-gcc`, `mingw-w64-ucrt-x86_64-cmake`,
  `mingw-w64-ucrt-x86_64-ninja`, and `mingw-w64-ucrt-x86_64-openssl`.

The Perl example needs Perl and Bash. No compiler is needed for it.

## Optional checks and developer settings

`make test` builds the libraries and test programs, requires Python 3.8 or
later, and runs CTest. On Windows this uses the native UCRT64 Python package
`mingw-w64-ucrt-x86_64-python`.

`make clean` uses CMake's clean target to remove compiled products. It retains
the build configuration, inputs, and example results, and removes the generated executables in `bin/`. It never recursively
deletes the build directory. `make help` lists the available targets.

The default is two compilation jobs. An experienced user can set `JOBS=4`,
`CMAKE=/path/to/cmake`, or `OPENSSL_ROOT_DIR=/path/to/openssl`. Ordinary runs do
not need these settings. The existing CMake interface remains available,
including explicitly requested Debug builds.

Clean Git checkouts record their commit in Fast's build metadata. Source
archives and modified checkouts record `unknown` rather than claiming the
identity of a different source tree; the run manifest also records the binary
SHA-256. Source-build outputs are local builds, not redistributable binary
release packages.
