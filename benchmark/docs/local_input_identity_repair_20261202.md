# Local benchmark reproduction input identity

The archived local scenario used `mid_step0` through `mid_step7` in
`outputs/t8_to_t3_local_deletion/splitaligner_perl/input/benchmark.gene_trees.nwk`,
while its oracle and committed Perl matrices used `main_step0` through
`main_step7`. A fresh run therefore had different gene IDs from its expected
tables even though the trees agreed.

The reproduction input now uses the explicit mapping `mid_stepN -> main_stepN`
for N = 0, 1, ..., 7. Before changing it, every mapped Newick tree body was checked
for exact equality with the same named tree in
`benchmark_unrooted/benchmark.gene_trees.nwk`. No tree body, branch length, input
order, oracle table, committed result matrix, or historical audit was changed.
The comparator continues to compare gene identities, never implicit row order.

SHA-256 of the Perl reproduction input:

- Before: `ff5b1273cbec856b10e48c0b38ec1377e2bbaf01f8d84f2af4896c4ee7f4f391`
- After: `9e115855afeb026b073c8669520d3600699486512cf0866addc956b603506202`

The corrected file is byte-identical to the oracle's gene-tree input with the
second hash above. The other files in this historical input directory are
archival records; current reproduction uses the two Newick inputs identified in
the benchmark README.
