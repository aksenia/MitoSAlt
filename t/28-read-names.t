# Read names without /1 and /2: a _1 or _2 suffix names the mate, otherwise each name is one read
use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw(have have_r tab_row run_idel read_rows);

my @r = qw(Biostrings plotrix RColorBrewer);
plan skip_all => "needs bedtools and the R packages @r" unless have('bedtools') && have_r(@r);

my @rows;
for my $i (1 .. 5) {
  my $first = 40 + $i;
  # mate 1 split at deletion 5050-8000, mate 2 in one piece 150 bp from it
  push @rows, tab_row(5050 - $first, $first, "u${i}_1", 0), tab_row(8000, 50, "u${i}_1", $first),
              tab_row(5200, 100, "u${i}_2", 0);
  # no suffix: split at deletion 6050-9000, no mate
  push @rows, tab_row(6050 - $first, $first, "n$i", 0), tab_row(9000, 50, "n$i", $first);
}

my ($rc, $out, $dir) = run_idel('names', \@rows);
is $rc, 0, 'exit 0' or diag $out;
unlike $out, qr/uninitialized/, 'no uninitialized values';

# name => "start-end paired_support distance"
my %bp = map { $_->[1] => "$_->[3]-$_->[4] $_->[7] $_->[8]" } @{read_rows("$dir/indel/names.breakpoint")};
is_deeply \%bp, {
  (map { ("u${_}_1" => '5050-8000 yes 150') } 1 .. 5),
  (map { ("n${_}_1" => '6050-9000 yes 1000') } 1 .. 5),
}, 'suffix: mate 1 split, supported by mate 2 at 150 bp; no suffix: read 1 without a mate';

done_testing;
