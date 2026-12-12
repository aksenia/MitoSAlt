# MitoSAlt::Events against the tables delplot.R wrote for t/data/events (make_event_fixtures.sh)
use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib", "$FindBin::Bin/../lib";
use MitoTest qw(workdir);
use MitoSAlt::Events qw(read_mt_fasta call_events write_tsv);

my $dir = "$FindBin::Bin/data/events";
my $out = workdir();

sub slurp {
  open my $fh, '<', shift or die $!;
  local $/;
  return <$fh>;
}

open my $cases, '<', "$dir/cases.tsv" or die $!;
<$cases>;
while (my $line = <$cases>) {
  chomp $line;
  my ($case, $input, $fasta, undef, @values) = split /\t/, $line;
  my %opt;
  @opt{qw(orihs orihe orils orile hplimit flank)} = @values;
  my $events = eval { call_events("$dir/in/$input.cluster", "$dir/in/$input.breakpoint", read_mt_fasta("$dir/$fasta"), \%opt) };

  if (-e "$dir/expected/$case.err") {
    (my $want = slurp("$dir/expected/$case.err")) =~ s/^Error: //;
    chomp $want;
    my $err = $@;
    is ref $err && $err->code, 2, "$case: exit code 2";
    (my $got = ref $err ? $err->message : "$err") =~ s{\Q$dir/in/\E}{}g;
    is $got, $want, "$case: same message as delplot.R";
    next;
  }
  write_tsv($events, "$out/$case.tsv", $case);
  is slurp("$out/$case.tsv"), slurp("$dir/expected/$case.tsv"), "$case: TSV identical to delplot.R";
}

done_testing;
