# Preconditions for paired numeric finalization

Perl `matrix` mode accepts trees without branch lengths and records recovery
separately from numeric availability. `finalize` pairs numerical FIX and FREE
measurements on their shared gene IDs. To keep its established finite-evidence
Support denominator meaningful, it requires the following for each shared gene:

- FIX and FREE retain the same taxa. Their complete primitive axes must already
  match. On that axis, an unequal structural-absence mask rejects the pair.
- FIX displays every surviving reference component, including fused groups.
  Any FIX raw U is rejected. An unresolved FIX tree lacking a required reference
  split also fails this condition.
- Every independently recovered primitive branch (raw D) in either input has
  a finite numeric length. Zero and finite negative lengths are accepted under
  the existing numeric-input rules. An omitted length is not an absent split.

These checks run before classified matrices, group accounting, or Support
outputs are opened, both through the controller and through the direct
`confirm_na_structure.pl` helper. Errors name the shared gene, branch, and cause.
An invalid forced replacement leaves the previous successful run intact.
Unshared genes are outside the paired analysis and do not create new paired
eligibility requirements.

A recovered fused group can still have an unavailable length: its original
members supply no independent primitive measurement and contribute to neither
primitive Support count. Its recovered status and unavailable value remain
explicit in the group ledger. There is no partial sum or imputed length.
Unrecovered FREE fused groups also remain valid inputs; their members retain
`NA_fuse` and their complete group receives `NA_fuse_topo`.

These restrictions do not relabel raw U/F, change the mapping algorithm, or turn
Perl's finite-evidence Support into Fast/R's topology-only Support. They enforce
the input conditions for the existing paired calculation. For topology-only
input, use `matrix` mode and inspect its reference truth and recovery ledgers.

## Undefined Support

When `n_fix_non_na` is zero, `support_percent` and `discordance_percent` are `NA`;
the corresponding internal branch has no Support label in the annotated tree.
Duplicate display-root branches inherit the same omission. Genuine zero support
with a positive denominator remains numeric zero and is labelled zero in the
tree. Counts and column names are unchanged. Historical outputs are not rewritten.

## Bounded regression

From the repository root:

```sh
python3 tests/paired_finalize_contract/run.py --work-dir /path/to/new-check
```

The fixtures cover missing singleton lengths on both sides, an invalid FIX
singleton, an unrecovered FIX fused group, mismatched taxa, valid zeros, missing
fused lengths, zero denominators, real zero support, and duplicate display-root
branches. Invalid pairs are checked through both the public controller and the
helper. Matrix-only generation succeeds before each negative pairing check.
The suite also verifies that a rejected `--force` leaves prior artifacts intact.
