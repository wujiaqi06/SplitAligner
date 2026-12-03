# Input-boundary changes in the next candidate

These changes preserve mapping and length construction for valid input. They
change rejection or output conventions at the boundaries listed below. They
do not rewrite existing result directories or previously published artifacts.

## Paired Perl finalization

For each shared gene, FIX and FREE must retain the same taxa. FIX must display
the restricted reference topology. Every recovered singleton (raw D) on
either side must supply a finite value. Invalid pairs now stop before finalized
results are published, with the gene and offending coordinate identified.

The standalone matrix command continues to accept topology-only trees and to
distinguish a recovered split with unavailable length from an unrecovered split.
Paired finalization keeps its numeric-evidence Support definition; these checks
prevent missing lengths or invalid pairs from silently changing its counts.
It is not a new topology-only Support estimator.

A zero denominator now produces `NA` in both percentage columns and no Support
label on the internal node. A true zero numerator with a positive denominator
still produces zero. Counts and positive-denominator arithmetic are unchanged.

## Fast gene records

In `--gene-format prefix-newick`, leading and trailing ASCII separator whitespace
around the gene ID is removed. Interior spaces remain part of the ID. This is an
intentional change from the earlier prefix-mode convention that retained all
characters before `(`, and aligns ASCII separator handling with Perl. IDs that
become identical after this normalization are rejected as duplicates.

TSV gene IDs keep their existing exact-byte convention; this change does not
trim identifiers in TSV input. Prefer TSV when boundary spaces are deliberately
part of an identifier.

Empty or entirely blank gene-tree input is rejected instead of publishing a
successful zero-gene run. The same rule applies to empty truth-mode taxon input;
a syntactically valid taxon record is distinct from an empty file.

## Numerical text and raw-state formats

Fast/R's 17-digit numeric rendering can differ from Perl's preserved input
tokens and shortest round-tripping pooled values. For example, `0.1` and
`0.10000000000000001` can encode the same binary64 value. This candidate does
not change those formatters. Compare parsed numerical values, and compare
coordinate identity, state and provenance separately; a bytewise table diff is
not a cross-implementation numeric-equivalence test. The treatment of the sign
of zero remains an implementation-specific serialization detail.

Perl and Fast also retain their existing raw S/D/F/U dialects, documented in
[raw-state contracts](raw-state-contracts.md). Unrecovered fusion members are
not additional primitive NA_topo events. This candidate does not relabel them.
