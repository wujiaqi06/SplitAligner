# Perl and Fast raw-state contracts

The letters in Perl's `SplitAligner-primitive-state-v1` sidecar and Fast's
`raw_states.tsv` are **not an interchangeable four-letter schema**. Perl retains
its historical recovery-oriented raw sidecar. Fast records membership in a
shared projection before reporting its recovery separately. SplitAlignerR's
default backend uses the Fast convention internally and exposes `NA_fuse` on
the original members in both group-recovery outcomes.

| Reference projection and recovery | Perl raw state | Fast raw state | Perl primitive truth / group evidence |
|---|---|---|---|
| Structurally absent | S | S | `NA_struct` |
| Singleton, recovered | D | D | `Mapped` |
| Singleton, not recovered | U | U | `not_displayed` |
| Multiple members, recovered | F | F | `NA_fuse`; group `recovered` |
| Multiple members, not recovered | U | F | `NA_fuse`; group `not_displayed` |

The table describes current compact unrooted matrix output. A recovered edge
can have no available length; that does not change these recovery states.
Zero is an available numeric length. An absent length is not zero and does not
make a recovered group unrecovered. An unresolved gene tree can also lack the
exact projected split: `not_displayed` records that absence without identifying
a particular conflicting alternative split.
Older Perl artifacts may also use U for a singleton the legacy output did not
report independently. U alone must not be translated to `NA_topo` or F.

For an unrecovered fusion, the final member cells remain `NA_fuse` in both
implementations. The complete group's free-tree outcome is `NA_fuse_topo`.
Perl's matrix-stage group uses `not_displayed`; paired finalization writes
`NA_fuse_topo`. Fast writes `recovered: false` and `group_state: NA_fuse_topo`
in its composite ledger. Neither assigns the group's value to individual
members.

## Cross-implementation comparison

First align reference coordinates by decoded, unordered taxon bipartitions;
the implementations have different axis labels and internal bitset encodings.
Then compare reference membership/truth and group recovery independently.
For a current Perl member whose primitive truth is `NA_fuse`, the equivalent
Fast raw state is F regardless of whether Perl's raw letter is F or U. Keep
the group's recovered/not-displayed flag as a separate field. Read the full
group, rather than guessing it from a row's U entries.

For example, use reference `((a,b),x,(c,d));` and gene `((a,c),b,d);`.
Removing x merges the two internal reference branches, but the gene tree
does not contain their shared split `ab|cd`. Perl therefore writes raw U on
both members and `NA_fuse` in their truth table. Fast writes F on both members.
Both record the group as unrecovered. With gene `((a:1,b:2):3,c:4,d:5);`,
the same group is recovered with value 3; both raw formats then use F.

## Support and compatibility

Do not replace Perl's raw U with F in place. Paired finalization validates
the sidecar against the projected-group ledger. In particular,
`NA_fuse` truth plus raw U identifies the unrecovered group whose members
contribute to neither paired Support count. Paired finalization also checks
that each gene has the same retained taxa on both sides and that the FIX
input displays the reference restriction; an invalid pair is rejected before
any Support result is published.

The singleton case is separate: under the existing paired-finalization rule,
a free singleton U with independent finite fixed-tree evidence (raw D) becomes
`NA_topo`. Its U must not be relabelled F merely because other U cells belong to
unrecovered fused groups.

Perl's paired finite-evidence Support and Fast/R's topology-only Support have
different contracts. This conversion table does not make their input
eligibility requirements interchangeable. A future common raw-state
schema would require an explicit version change and coordinated changes to
all readers; the current release preserves both existing contracts.

## Run the bounded cross-implementation regression

After building Fast, from the repository root:

```sh
python3 tests/raw_state_contract/run.py \
  --fast ./build-fast/splitalignerfast \
  --work-dir /path/to/new-state-contract-check
```

The test runs six genes through Perl and Fast: the two examples above, recovered
groups with zero and missing lengths, an unresolved star tree, and a full-taxon
singleton nonrecovery. It asserts the expected four raw-letter differences,
compares all 42 original cells after reading the truth table, and checks the
five fusion-group outcomes. Separate valid paired inputs verify both the
unrecovered group exclusions from Support and the singleton `U`/fixed `D`
to `NA_topo` rule; invalid pairs and recovered singletons lacking lengths
are rejected by the paired-input regression.
It retains the actual commands and outputs in the requested new directory. R
is not a dependency of this test.

The execution-spool roundtrip can be checked independently with the existing
bounded suite:

```sh
LC_ALL=C prove -v tests/materialized_spool/run.pl
```

That suite compares `state`, `truth`, and `groups` (and the values and owners)
from the in-memory CompactKernel materialization against the spool readback,
including recovered and unrecovered fused groups.
