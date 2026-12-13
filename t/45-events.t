# MitoSAlt::Events: R number format, origin rule, repeat search, events from cluster and breakpoint files, events file, MT FASTA
use strict;
use warnings;
use Test::More;
use FindBin;
use Cwd qw(getcwd);
use lib "$FindBin::Bin/lib", "$FindBin::Bin/../lib";
use MitoTest qw(workdir);
use MitoSAlt::Events qw(read_mt_fasta call_events write_events touches_ori repeat_seq r_num);

my $cwd = getcwd();
my $dir = workdir();
chdir $dir or die $!;

sub write_file {
  my ($name, @rows) = @_;
  open my $fh, '>', $name or die $!;
  print $fh map { join("\t", @$_) . "\n" } @rows;
  close $fh or die $!;
}

sub error_of { my ($code) = @_; eval { $code->() }; return $@ }

sub slurp { my ($name) = @_; open my $fh, '<', $name or die $!; local $/; return <$fh> }

# values checked against R 4.3.3 paste() and write.table()
my %r = ('1.5' => 1.5, '16568.5' => 16568.5, '1e+05' => 100000, '1e-04' => 0.0001, '123456' => 123456,
         '1200000' => 1200000, '123456789012346' => 123456789012345.6, '0.333333333333333' => 1/3,
         '0.3' => 0.1 + 0.2, '0' => 0, '-895' => -895, '-0.5' => -0.5, '2e+05' => 200000);
is r_num($r{$_}), $_, "r_num: $_" for sort keys %r;

is MitoSAlt::Events::median(3), 3, 'median: one value';
is MitoSAlt::Events::median(1, 2, 9), 2, 'median: odd count';
is MitoSAlt::Events::median(120, 121, 122, 123), 121.5, 'median: even count, mean of the middle two';

# [region start, region end, event start, event end, touches]
my @ori = (
  [400, 420, 410, 600, 1], [400, 420, 300, 415, 1], [400, 420, 420, 600, 1], [400, 420, 300, 400, 1],
  [400, 420, 300, 700, 1], [400, 420, 421, 600, 0], [400, 420, 500, 500, 0],
  [400, 420, 380, 100, 1], [400, 420, 995, 500, 1], [400, 420, 700, 300, 0],
  [950, 40, 30, 300, 1], [950, 40, 500, 960, 1], [950, 40, 40, 380, 1], [950, 40, 430, 380, 1],
  [950, 40, 500, 600, 0], [950, 40, 45, 945, 0],
);
for my $t (@ori) {
  my ($rs, $re, $ds, $de, $want) = @$t;
  is !!touches_ori($rs, $re, $ds, $de), !!$want, "touches_ori: region $rs-$re, event $ds-$de";
}

# windows of 7 around 10 and 30 (flank 3)
my $seq = ('T' x 6) . 'CCATGCC' . ('T' x 13) . 'GGATGGG' . ('T' x 11);
is_deeply [repeat_seq($seq, 10, 30, 3)], ['CCAT*GCC', 'GGAT*GGG', 'ATG'], 'repeat_seq: longest piece over both centres';
is_deeply [repeat_seq($seq, 10.5, 30.5, 3)], ['CCAT*GCC', 'GGAT*GGG', 'ATG'], 'repeat_seq: fractional positions truncated';
(my $n = $seq) =~ s/CCATGCC/CCNTGCC/;
is_deeply [repeat_seq($n, 10, 30, 3)], ['CCNT*GCC', 'GGAT*GGG', 'ATG'], 'repeat_seq: N counts as A in the search only';
(my $two = $seq) =~ s/CCATGCC/CCATCCC/;
$two =~ s/GGATGGG/ATGATGG/;
is_deeply [repeat_seq($two, 10, 30, 3)], ['CCAT*CCC', 'ATGA*TGG', 'AT'], 'repeat_seq: first match outside the centre, second inside';
(my $outside = $two) =~ s/ATGATGG/ATGGGGG/;
is +(repeat_seq($outside, 10, 30, 3))[2], 'NA', 'repeat_seq: a match outside the centre does not count';
(my $none = $seq) =~ s/GGATGGG/GGGGGGG/;
is +(repeat_seq($none, 10, 30, 3))[2], 'NA', 'repeat_seq: no common piece';
is_deeply [repeat_seq($seq, 2, 30, 3)], ['TT*TTT', 'GGAT*GGG', 'NA'], 'repeat_seq: window clipped at the start';
is_deeply [repeat_seq($seq, 10, 43, 3)], ['CCAT*GCC', 'TTTT*T', 'NA'], 'repeat_seq: window clipped at the end';

# genome of 100; origins 90-95 and 80-85
my $genome = 'A' x 100;
my %opt = (orihs => 90, orihe => 95, orils => 80, orile => 85, hplimit => 0.01, flank => 15);
write_file('a.cluster',
  ['cY_1', 'r2,R3', '20,20', '100,100', '30,30', '40,40', 2, '2.5', 5],
  ['cX_1', 'r1', '10,11,12,13', '60,60,61,61', '30', '40', 4, 100000, 5],
  ['cZ_1', 'r4', '30', '50', '30', '40', 1, 3, '0.009']);
write_file('a.breakpoint',
  ['MT', 'r1', 49, 11, 60, 1, 1, 'yes', 1, 'no'], ['MT', 'r2', 80, 20, 100, 1, 1, 'yes', 1, 'no'],
  ['MT', 'R3', 20, 20, 100, 1, 1, 'yes', 1, 'yes'], ['MT', 'r4', 20, 30, 50, 1, 1, 'yes', 1, 'no']);
my @cols = qw(cluster alt ref heteroplasmy start_range end_range size type final_start final_end final_size seq);
my @got = map { [@{$_}{@cols}] } @{ call_events('a.cluster', 'a.breakpoint', $genome, \%opt) };
is_deeply \@got, [
  ['cX_1', 4, '1e+05', '5.0000', '10 - 13', '60 - 61', 49, 'del', 12.5, 60.5, 49, 'NA'],
  ['cY_1', 2, '2.5', '5.0000', '20 - 20', '100 - 100', 80, 'dup', 1, 20, 20, 'NA'],
  ['cY_1', 2, '2.5', '5.0000', '100 - 100', '20 - 20', 20, 'dup', 21, 100, 80, 'NA'],
], 'call_events: byte order of cluster ID, D-loop no before yes (R3 sorts before r2), flip, wrap to 1, hplimit, double ref column';

# medians before the D-loop swap, heteroplasmy as in the cluster file
write_events(call_events('a.cluster', 'a.breakpoint', $genome, \%opt), 'a.events.tsv');
write_file('d.cluster', ['cX_1', 'r1', '40', '60', '30', '40', 4, 9, '1.50']);
write_events(call_events('d.cluster', 'a.breakpoint', $genome, \%opt), 'd.events.tsv');
write_events([], 'none.events.tsv');
my $header = "cluster.id\tdel.start.median\tdel.end.median\theteroplasmy\tdloop\tdel.size\tfinal.event\n";
is slurp('a.events.tsv'), $header . "cX_1\t11.5\t60.5\t5\tno\t49\tdel\ncY_1\t20\t100\t5\tno\t80\tdup\ncY_1\t20\t100\t5\tyes\t20\tdup\n",
  'write_events: columns, rows in TSV order, medians before the D-loop swap';
is slurp('d.events.tsv'), $header . "cX_1\t40\t60\t1.50\tno\t20\tdel\n", 'write_events: heteroplasmy text kept';
is slurp('none.events.tsv'), $header, 'write_events: header only without events';

write_file('b.cluster', ['cX_1', 'r1', '40', '60', '30', '40', 4, 100000, 5]);
my ($ev) = @{ call_events('b.cluster', 'a.breakpoint', $genome, \%opt) };
is $ev->{ref}, 100000, 'call_events: an all-integer column is written as is';
is $ev->{seq}, 'A' x 14, 'call_events: repeat of at most 14';

write_file('c.cluster', ['cX_1', 'r1', '40', '60', '30', '40', 4, 9, 5], ['cW_1', 'r9', '40', '60', '30', '40', 4, 9, 5]);
my $e = error_of(sub { call_events('c.cluster', 'a.breakpoint', $genome, \%opt) });
is $e->code, 2, 'call_events: a cluster without breakpoint reads is exit code 2';
is $e->message, '1 of 2 clusters in c.cluster have no reads in a.breakpoint', 'call_events: lost cluster message as in delplot.R';

write_file('empty.cluster');
is_deeply call_events('empty.cluster', 'missing.breakpoint', $genome, \%opt), [], 'call_events: empty cluster file, breakpoint file not read';

open my $fa, '>', 'mt.fa' or die $!;
print $fa ">mt\r\nacgt\r\nNNac\r\n";
close $fa or die $!;
is read_mt_fasta('mt.fa'), 'ACGTNNAC', 'read_mt_fasta: lines joined, upper case, CRLF';
write_file('two.fa', ['>a'], ['ACGT'], ['>b'], ['ACGT']);
is error_of(sub { read_mt_fasta('two.fa') })->message, 'two.fa holds 2 sequences, MT_fasta must hold one', 'read_mt_fasta: two records';
write_file('none.fa', ['>a']);
is error_of(sub { read_mt_fasta('none.fa') })->code, 2, 'read_mt_fasta: no sequence';

chdir $cwd or die $!;
done_testing;
