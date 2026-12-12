# MitoSAlt::Cluster: breakpoint clusters, reference reads at each breakpoint, the cluster file
use strict;
use warnings;
use Test::More;
use FindBin;
use Cwd qw(getcwd);
use lib "$FindBin::Bin/lib", "$FindBin::Bin/../lib";
use MitoTest qw(workdir);
use MitoSAlt::Cluster qw(get_cluster build_results print_result);
use MitoSAlt::Run qw(tmp_files);

my $cwd = getcwd();
my $dir = workdir();
chdir $dir or die $!;

sub write_file {
  my ($name, @rows) = @_;
  open my $fh, '>', $name or die $!;
  print $fh map { join("\t", @$_) . "\n" } @rows;
  close $fh or die $!;
}

sub lines {
  open my $fh, '<', shift or die $!;
  return sort <$fh>;
}

# one row per cluster, mean reference reads rounded half to even
my $counts = {
  cl1 => {names => ['a', 'b'], starts => [1000, 1005], ends => [5000, 5000], lenstarts => [50, 55], lenends => [60, 60], mt => 2, wt1 => 2, wt2 => 2},
  cl2 => {names => ['c'], starts => [3000], ends => [9000], lenstarts => [undef], lenends => [undef], mt => 3, wt1 => 4},
  cl3 => {names => ['e'], starts => [10], ends => [20], lenstarts => [5], lenends => [7], mt => 1, wt2 => 1},
};
print_result($counts, 'out.cluster');
is_deeply [lines('out.cluster')], [
  "cl1\ta,b\t1000,1005\t5000,5000\t50,55\t60,60\t2\t2\t50\n",
  "cl2\tc\t3000\t9000\tNA\tNA\t3\t2\t60\n",
  "cl3\te\t10\t20\t5\t7\t1\t0\t100\n",
], 'print_result: lengths NA when missing, missing reference counts 0, mean 0.5 rounds to 0';

SKIP: {
  skip 'bedtools not in PATH', 9 unless MitoTest::have('bedtools');
  my %opt = (sortBed => 'bedtools sort', clusterBed => 'bedtools cluster', intersectBed => 'bedtools intersect', breakspan => 15);

  # a and b within 10 bp at both ends; c on the other strand; d far away; f 15 bp from b; e has no breakpoints
  write_file('tmp_T_bps.bed', map { ['chrM', $_->[1], $_->[1], $_->[0], 0, $_->[2]] }
    ['a', 1000, '+'], ['b', 1005, '+'], ['c', 1003, '-'], ['d', 3000, '+'], ['f', 1020, '+']);
  write_file('tmp_T_bpe.bed', map { ['chrM', $_->[1], $_->[1], $_->[0], 0, $_->[2]] }
    ['a', 5000, '+'], ['b', 5008, '+'], ['c', 5002, '-'], ['d', 9000, '+'], ['f', 5010, '+']);
  my $delhash = {map { $_ => {id => $_} } qw(a b c d e f)};
  my $clusters = get_cluster($delhash, tmp_files('T'), 10, \%opt);
  my %by_read = map { my $cl = $_; map { $_ => $cl } keys %{$clusters->{$cl}} } keys %$clusters;
  is_deeply [sort keys %by_read], [qw(a b c d f)], 'get_cluster: reads without breakpoints dropped';
  is $by_read{a}, $by_read{b}, 'get_cluster: breakpoints within the threshold share a cluster';
  is scalar(keys %$clusters), 4, 'get_cluster: other strand, distant and over-threshold reads in clusters of their own';
  ok !(grep { !/^cluster\d+_\d+$/ } keys %$clusters), 'get_cluster: IDs cluster<start>_<end>';
  is $clusters->{$by_read{a}}{a}, $delhash->{a}, 'get_cluster: read values kept';

  # reference reads: counted when they extend more than breakspan (15) past the breakpoint on both sides
  write_file('tmp_T_nosplit.bed', map { ['chrM', @$_] }
    [900, 1100, 'w1'], [960, 1018, 'w3'], [990, 1100, 'w2'], [4900, 5100, 'w4'], [4950, 5015, 'w7'], [4980, 5016, 'w6'], [4990, 5100, 'w5']);
  my $clusterhash = {
    cl1 => {a => {breakstart => 1000, breakend => 5000, lenstart => 50, lenend => 60},
            b => {breakstart => 1005, breakend => 5000, lenstart => 55, lenend => 60}},
    cl2 => {d => {breakstart => 3000, breakend => 9000}},
  };
  my $count = build_results($clusterhash, tmp_files('T'), 'chrM', 2, \%opt);
  is_deeply [keys %$count], ['cl1'], 'build_results: clusters under the read threshold dropped';
  my $c = $count->{cl1};
  is_deeply [@$c{qw(mt wt1 wt2)}], [2, 2, 2], 'build_results: w1 w3 at the start, w4 w6 at the end; 15 bp on one side not enough';
  is_deeply [map { [sort @{$c->{$_}}] } qw(names starts ends lenstarts lenends)],
    [[qw(a b)], [1000, 1005], [5000, 5000], [50, 55], [60, 60]], 'build_results: per-read values';
  ok !(grep { -e } map { "tmp_T.$_" } qw(split.start.bed split.end.bed intersect.start.bed intersect.end.bed)), 'build_results: temporary files removed';
}

chdir $cwd;
done_testing();
