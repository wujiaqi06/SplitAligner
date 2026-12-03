# SplitAligner 2.0.0-rc.2 · Fast 0.2.0-rc.4

This prerelease includes the audited input and validation repairs, and a README
organized around installation, running supplied data, replacing file paths, and
opening the resulting tables. Existing release tags and archives are unchanged.

## Perl paired workflow

- Validate paired gene identities, retained taxa, fixed-topology recovery and
  primitive numeric availability before producing Support. Invalid pairings no
  longer silently produce percentages above 100% or ratios assembled from
  different genes. Missing lengths are still accepted by matrix-only workflows.
- Report zero-denominator Support as missing and omit the corresponding tree
  annotation; real zero support with a positive denominator remains zero.
- Avoid repetitive recursion warnings for valid deeply nested Newick trees.
- Document the separate Perl and Fast raw-state contracts; the final member and
  group classifications retain their existing layered meanings.

## Fast and benchmark tools

- Name the gene ID and physical line in gene-record errors.
- Reject empty/all-blank inputs. Prefix-Newick IDs now trim surrounding ASCII
  whitespace; TSV IDs preserve their exact bytes. See `docs/input-boundary-changes.md`.
- Compare whole-component and direct fusion outputs under their declared views,
  reject duplicate matrix/oracle identities, and repair the local benchmark's
  gene-ID mismatch. Frozen oracle values are unchanged.
- Retain the same numerical core and C ABI 2. The Mac arm64 binary statically
  links OpenSSL and requires macOS 14.4 or later.

The release includes bounded regression tests and the supplied small examples.
No new large-panel timing measurement is claimed for this update.
