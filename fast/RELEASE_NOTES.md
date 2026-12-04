# SplitAlignerFast 0.2.0-rc.5

The command is now `splitalignerfast` (`splitalignerfast.exe` on Windows); `saf` remains available for existing scripts. From the source folder, `make` builds the Release executable and places both commands in `bin/`. The Mac download uses the same `bin/` layout and includes the real seven-gene mammal sample.

The short project homepage links to separate Fast and Perl copy-and-run guides. No branch mapping, numeric construction, output schema or C ABI behavior has changed.

# SplitAlignerFast 0.2.0-rc.4

`--gene-format prefix-newick` now removes surrounding ASCII whitespace from gene IDs, matching the usual Perl prefix input convention. This intentionally changes the earlier Fast prefix contract that retained those spaces. Interior spaces and UTF-8 characters are retained; TSV IDs still retain their exact bytes. IDs that become empty or duplicate after prefix trimming are rejected. Empty or all-blank gene and truth-taxa inputs now fail before an output directory is published. A truth record containing a valid gene ID and no retained taxa remains valid.

Gene-record errors now include the gene ID and physical input line number while preserving the original cause. This release also includes the copy-and-run installation guide and the supplied seven-gene mammal example. The numerical core and C ABI 2 are unchanged.

# SplitAlignerFast 0.2.0-rc.3

The command-line interface now builds natively on macOS as well as Linux. The macOS adapter resolves and hashes its executable before reading inputs, publishes output directories with atomic no-replace rename, and uses the native locale and shared-library interfaces. The bitset core and numerical construction algorithms are unchanged. The source supports Linux, macOS and a bounded native Windows GCC/MinGW target. Binary distributions and their dependency requirements are documented separately.

Native Windows support preserves Unicode paths, uses a private C numeric locale, closes temporary spools before publication, and refuses to overwrite existing destinations. The Windows qualification used GCC/MinGW; MSVC is not claimed as validated. CI also builds the native UCRT64 GCC target. See [Windows scope and commands](docs/WINDOWS.md).

Direct views now classify recovered decomposable cells as `direct_only` before multi-component numeric checks. They do not perform an excluded sum or label its hypothetical overflow. Source lengths, primitive states, recovery and Support remain available and unchanged. A single normalized observation still follows the existing finite-range validation. The Perl matrix assembler follows the same priority.

Numeric `full` and `matrix` runs add `fusion_matrix.tsv` and `fusion_cells.jsonl` under output contract `R2-whole-components-v1`. The default `--fusion-view whole` records single recovered edges and exact sums of recovered complete components. Select `direct` to export only direct observations, or `off` to skip shared-matrix assembly. The output guide describes per-cell provenance and its relation to the original-branch matrix.

# SplitAlignerFast 0.2.0-rc.2

This Linux source candidate packages the C++17 exact-bitset core, C ABI 2, streaming Newick CLI and Python binding. The CLI now reports an unrecovered shared projection as `NA_fuse_topo` once per group in free full/support runs. Fused members keep raw state F. CLI implementation revision: `91860d941c6b591b078fc99b02bdf7933fdba6c6`; the native core and ABI are unchanged. The value in the CLI manifest identifies that implementation source. Source archive checksums identify this distribution.

- Perform exact matching with all taxon-bitset words and retain complete projection membership and original source nodes.
- Reuse immutable plans across branch-length draws with the same topology and node numbering.
- Choose matrix, full mapping, topology-only support or coverage truth output. Dedicated unmatched exports are optional in full and support modes.
- Run the included C ABI, forced-collision and native regressions with CTest. Enabling Python 3.8 or later at configure time adds binding and CLI example tests.
- Install the executable, both library forms, headers, Python module and notice with CMake.

The supported target of this candidate is Linux. The CLI uses procfs to hash its executing binary. Each run handles one collection of gene trees and emits raw primitive states and optional detail tables. The paired fixed/free finalization is provided by the separate SplitAligner tools. See the [output guide](docs/OUTPUT.md) for state and support definitions.
