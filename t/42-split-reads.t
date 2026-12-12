# MitoSAlt::SplitReads: alignments per read, event size and breakpoints of two pieces
use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib", "$FindBin::Bin/../lib";
use MitoTest qw(workdir write_gz tab_row);
use MitoSAlt::SplitReads qw(check_paired build_hash remove_duplicates get_frag_distance get_split_distance paired_support);

my $msize = 16569;

# [piece 1 start, end], [piece 2 start, end], read_check => (size, start, end)
my @frag = (
  ['no: piece 2 before piece 1',          [8000, 8050], [5000, 5050], 'no',  [2950, 5050, 8000]],
  ['no: piece 1 before piece 2',          [5000, 5050], [8000, 8050], 'no',  [2950, 5050, 8000]],
  ['no: piece 2 inside piece 1',          [100, 500],   [200, 300],   'no',  [16369, 100, 300]],
  ['no: piece 1 inside piece 2',          [200, 300],   [100, 500],   'no',  [16369, 100, 300]],
  ['no: overlap, piece 1 first',          [100, 300],   [200, 500],   'no',  [16669, 300, 200]],
  ['no: overlap, piece 2 first',          [200, 500],   [100, 300],   'no',  [16169, 100, 500]],
  ['yes: piece 2 after position 1',       [16000, 16050], [0, 50],    'yes', [519, 0, 16050]],
  ['yes: piece 1 after position 1',       [0, 50], [16000, 16050],    'yes', [519, 0, 16050]],
  ['yes: overlap, piece 1 first',         [100, 300],   [200, 500],   'yes', [16669, 300, 200]],
  ['yes: overlap, piece 2 first',         [200, 500],   [100, 300],   'yes', [16169, 100, 500]],
  ['yes: piece 2 inside piece 1',         [100, 500],   [200, 300],   'yes', [16369, 100, 300]],
  ['yes: piece 1 inside piece 2',         [200, 300],   [100, 500],   'yes', [16369, 100, 300]],
);
for my $case (@frag) {
  my ($name, $p1, $p2, $check, $want) = @$case;
  is_deeply [get_frag_distance([$p1->[0], $p2->[0]], [$p1->[1], $p2->[1]], $check, $msize)], $want, "get_frag_distance $name";
}

is_deeply [get_split_distance([0, 50], [50, 50])], [0], 'get_split_distance: pieces next to each other';
is_deeply [get_split_distance([60, 0], [40, 50])], [10], 'get_split_distance: 10 unaligned bases, second piece first in the read';
is_deeply [get_split_distance([0, 0], [50, 50])], [], 'get_split_distance: same start in the read';

my $pairs = {
  r1 => {1 => {starts => [5000, 8000], ends => [5050, 8050]}, 2 => {starts => [5200], ends => [5300]}},
  r2 => {1 => {starts => [5000, 8000], ends => [5050, 8050]}},
};
is paired_support($pairs, 'r1', 1, 2), 150, 'paired_support: mate 150 bp after piece 1';
is paired_support($pairs, 'r2', 1, 2), 1000, 'paired_support: no mate';

# tab file: a header, the same alignment twice, low score, high mismap, two mates
my $dir = workdir();
write_gz("$dir/a.tab.gz",
  "# LAST version\n",
  tab_row(5000, 50, 'p1/1', 0), tab_row(5000, 50, 'p1/1', 0), tab_row(8000, 50, 'p1/1', 50),
  tab_row(5200, 100, 'p1/2', 0),
  (map { s/^300\t/50\t/r } tab_row(100, 100, 'low/1', 0)),
  (map { s/mismap=1e-10/mismap=0.5/r } tab_row(100, 100, 'mm/1', 0)),
);
is check_paired("$dir/a.tab.gz"), 1, 'check_paired: /1 /2 names';
my $hash = build_hash("$dir/a.tab.gz", 1, 80, 0.00001);
is_deeply [sort keys %$hash], ['p1'], 'build_hash: low score and high mismap dropped';
is_deeply $hash->{p1}{1}{starts}, [5000, 8000], 'build_hash: same alignment of a mate kept once';
is_deeply $hash->{p1}{1}{ends}, [5050, 8050], 'build_hash: ends';
is_deeply $hash->{p1}{2}{starts}, [5200], 'build_hash: mate 2';

# pairs repeating another pair are removed; reads without a mate are kept
my $dups = {
  a => {1 => {starts => [1], ends => [2], lengths => [1]}, 2 => {starts => [3], ends => [4], lengths => [1]}},
  b => {1 => {starts => [3], ends => [4], lengths => [1]}, 2 => {starts => [1], ends => [2], lengths => [1]}},
  c => {1 => {starts => [5], ends => [6], lengths => [1]}},
  d => {1 => {starts => [5], ends => [6], lengths => [1]}},
};
remove_duplicates($dups);
is scalar(grep { exists $dups->{$_} } qw(a b)), 1, 'remove_duplicates: one of two repeated pairs kept';
ok exists $dups->{c} && exists $dups->{d}, 'remove_duplicates: reads without a mate kept';

done_testing;
