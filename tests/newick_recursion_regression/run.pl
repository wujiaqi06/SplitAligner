#!/usr/bin/env perl
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/../../lib";
use Test::More;
use SplitAligner::Newick qw(parse_newick assign_branch_ids serialize_plain serialize_for_split serialize_branch_subtree tip_labels);

# A small but deliberately deep valid input crosses Perl's warning threshold.
my @taxa = map { sprintf('t%03d', $_) } 0 .. 149;
my $text = '(' . $taxa[0] . ':1,' . $taxa[1] . ':1)';
$text = '(' . $text . ':1,' . $_ . ':1)' for @taxa[2 .. $#taxa];
$text .= ';';
my (@warnings, $tree, $roundtrip, $tagged, $subtree);
{
    local $SIG{__WARN__} = sub { push @warnings, @_ };
    $tree = parse_newick($text);
    assign_branch_ids($tree);
    $roundtrip = serialize_plain($tree);
    $tagged = serialize_for_split($tree);
    $subtree = serialize_branch_subtree($tree);
}
is_deeply(\@warnings, [], 'valid 150-tip ladder emits no recursion warnings');
is($roundtrip, $text, 'plain serialization preserves every topology and length token');
is_deeply([tip_labels($tree)], \@taxa, 'all terminal taxa retained');
like($tagged, qr/^species_tree\(/, 'branch-tag serializer works on a deep tree');
like($subtree, qr/:B\d+/, 'subtree serializer retains branch aliases');

for my $invalid ('((a:1,b:1):1,c:1;', '(a:1,a:2);', '(a:1e999,b:2);') {
    my $ok = eval { parse_newick($invalid); 1 };
    ok(!$ok, 'malformed, duplicate-label, or nonfinite input still fails');
}

# The lexical setting must not hide unrelated warnings inside the same function.
@warnings = ();
{
    local $SIG{__WARN__} = sub { push @warnings, @_ };
    serialize_branch_subtree({children => [{children => [], label => undef, branch_id => 'B1'}]});
}
ok(scalar(grep(/uninitialized/, @warnings)), 'uninitialized warnings remain active inside serializer');

sub unrelated_recursion { my ($n) = @_; return $n ? unrelated_recursion($n - 1) : 0; }
@warnings = ();
{
    local $SIG{__WARN__} = sub { push @warnings, @_ };
    unrelated_recursion(110);
}
ok(scalar(grep(/Deep recursion/, @warnings)), 'caller recursion warnings remain active');
done_testing();
