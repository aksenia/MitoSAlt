# Split reads at position 1 and at the deletion size limit: breakpoints and BED lines as written today
use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw(have have_r tab_row run_idel read_rows);

my @r = qw(Biostrings plotrix RColorBrewer);
plan skip_all => "needs bedtools and the R packages @r" unless have('bedtools') && have_r(@r);

# Pieces in read order: MT start, length, start in the read, strand
my %layouts = (
  # two pieces: the second starts at position 1
  wrap_plus     => [[16000, 50, 0], [0, 50, 50]],
  # two pieces overlapping on the MT, the first starting at position 1
  overlap_plus  => [[0, 100, 0], [50, 50, 100]],
  # as overlap_plus on the minus strand, the second starting at position 1
  overlap_minus => [[20, 100, 0, '-'], [0, 100, 100, '-']],
  # two pieces, deletion 5050-8000
  large         => [[5000, 50, 0], [8000, 50, 50]],
  # three pieces, the kept piece across position 1 comes second in the read
  start0        => [[3000, 50, 0], [0, 50, 50], [16519, 50, 100]],
  # three pieces, deletion 15050-16519 before position 1
  large3        => [[15000, 50, 0], [16519, 50, 50], [0, 50, 100]],
  # three pieces, a kept piece shorter than split_length
  short         => [[16300, 10, 0], [16519, 50, 10], [0, 50, 60]],
);

my @rows;
for my $layout (sort keys %layouts) {
  for my $i (1 .. 5) {
    push @rows, map { tab_row($_->[0], $_->[1], "${layout}_$i/1", $_->[2], $_->[3]) } @{$layouts{$layout}};
  }
}

# layout => distinct values of a file's columns, with read counts
sub collect {
  my ($file, $name_col, @cols) = @_;
  my %found;
  for my $row (@{read_rows($file)}) {
    (my $layout = $row->[$name_col]) =~ s/_\d+_\d+$//;
    $found{$layout}{join(' ', @$row[@cols])}++;
  }
  return {map { my $l = $_; $l => join(', ', map { "$_ ($found{$l}{$_})" } sort keys %{$found{$l}}) } keys %found};
}

# .breakpoint: size, start, end, read_check; .bed: start, end, block sizes, block starts
my ($rc, $out, $dir) = run_idel('edges', \@rows);
is $rc, 0, 'default limits: exit 0' or diag $out;
unlike $out, qr/uninitialized/, 'default limits: no uninitialized values';
is_deeply collect("$dir/indel/edges.breakpoint", 1, 2, 3, 4, 9), {
  wrap_plus     => '520 1 16050 yes (5)',
  overlap_plus  => '16519 50 100 yes (5)',
  overlap_minus => '16489 20 100 yes (5)',
  large         => '2950 5050 8000 no (5)',
  start0        => '13519 1 3050 yes (5)',
  large3        => '1469 15050 16519 no (5)',
}, 'default limits: breakpoints; short piece dropped';
is_deeply collect("$dir/indel/edges.bed", 3, 1, 2, 10, 11), {
  wrap_plus     => '1 16050 50,50 0,16000 (5)',
  overlap_plus  => '1 100 100,50 0,100 (5)',
  overlap_minus => '1 120 100,100 0,100 (5)',
  large         => '5000 8050 50,50 0,3000 (5)',
  start0        => '0 3050 50,50 0,3000 (5)',
  large3        => '15000 16569 50,50 0,1519 (5)',
}, 'default limits: BED lines';

($rc, $out, $dir) = run_idel('edges', \@rows, deletion_threshold_max => 1000);
is $rc, 0, 'deletion_threshold_max 1000: exit 0' or diag $out;
is_deeply collect("$dir/indel/edges.breakpoint", 1, 2, 3, 4, 9), {
  wrap_plus => '520 1 16050 yes (5)',
}, 'deletion_threshold_max 1000: larger events dropped';

done_testing;
