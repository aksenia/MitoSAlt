# Reference reads of a cluster whose breakpoints differ on both sides: a read crossing several
# breakpoints of one side counts once, a read ending within breakspan of a breakpoint does not count
use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw(have have_r tab_row run_idel read_rows read_tsv);

my @r = qw(Biostrings plotrix RColorBrewer);
plan skip_all => "needs bedtools and the R packages @r" unless have('bedtools') && have_r(@r);

my @rows;
# split reads: starts at 8000 (three) and 8002 (two), ends at 13000 (three) and 13002 (two)
for my $i (1 .. 5) {
  my $bs = $i <= 3 ? 8000 : 8002;
  my $be = $i % 2 ? 13000 : 13002;
  my $first = 40 + $i;
  push @rows, tab_row($bs - $first, $first, "s$i/1", 0), tab_row($be, 50, "s$i/1", $first);
}
# reference reads: ten across both start breakpoints, ten across both end breakpoints,
# three ending 10 bp after the start breakpoints (within breakspan 15)
push @rows, map { tab_row(7900, 200, "a$_/1", 0) } 1 .. 10;
push @rows, map { tab_row(12900, 200, "b$_/1", 0) } 1 .. 10;
push @rows, map { tab_row(7985, 25, "c$_/1", 0) } 1 .. 3;

my ($rc, $out, $dir) = run_idel('ref', \@rows, breakthreshold => 5);
is $rc, 0, 'exit 0' or diag $out;

my $clusters = read_rows("$dir/indel/ref.cluster");
is scalar @$clusters, 1, 'one cluster';
is "$clusters->[0][6] $clusters->[0][7]", '5 10', 'alt reads 5, ref reads 10 (start and end side 10 each)';

my $tsv = read_tsv("$dir/indel/ref.tsv");
is scalar @$tsv, 1, 'one event';
is join(' | ', map { $tsv->[0]{$_} } qw(alt.reads ref.reads heteroplasmy del.start.range del.end.range final.event final.start final.end)),
   '5 | 10 | 33.3333 | 8000 - 8002 | 13000 - 13002 | del | 8001 | 13000', 'event row';

done_testing;
