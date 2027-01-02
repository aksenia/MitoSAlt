package MitoSAlt::Run;
use strict;
use warnings;
use Exporter 'import';
use MitoSAlt::Error qw(fail);

our @EXPORT_OK = qw(summary_start summary_set summary_get summary_inc write_summary abort
                    find_executable run run_parallel capture cmd_status count_lines fai_contig_length tmp_files);

#RUN SUMMARY log/<study name>.summary.tsv, WRITTEN ON SUCCESS AND ON FAILURE
my ($summary_file,%summary);
my @summary_keys = qw(version sample mt_reads mt_alignments mt_mean_depth split_reads three_piece_reads_skipped clusters events_reported warnings);

sub summary_start{
  my ($file,%init) = @_;
  $summary_file = $file;
  %summary = %init;
  return;
}

sub summary_set{
  my (%values) = @_;
  @summary{keys %values} = values %values;
  return;
}

sub summary_get{
  my ($key) = @_;
  return $summary{$key};
}

sub summary_inc{
  my ($key) = @_;
  $summary{$key}++;
  return;
}

#WRITTEN TO A TEMPORARY FILE AND RENAMED, SO A FAILED WRITE NEVER LEAVES A TRUNCATED SUMMARY; RETURNS FALSE ON FAILURE
sub write_summary{
  my ($status,$code,$msg) = @_;
  return 1 unless $summary_file;
  my $tmp = "$summary_file.tmp";
  open(my $fh,'>',$tmp) or return 0;
  print $fh "status\t$status\n";
  print $fh "exit_code\t$code\n" if defined $code;
  if(defined $msg){$msg =~ s/:\s*\n\s*/: /; $msg =~ s/\s*\n\s*/; /g; print $fh "message\t$msg\n";}
  print $fh "$_\t$summary{$_}\n" for grep {defined $summary{$_}} @summary_keys;
  close($fh) or return 0;
  return rename($tmp,$summary_file);
}

#EXIT CODES: 1 = INVALID INPUT OR CONFIGURATION, 2 = A PIPELINE STEP FAILED,
#3 = NO MT READS OR ALIGNMENTS LEFT AFTER A STEP (BAD INPUT OR REFERENCE, NOT A NEGATIVE RESULT)
sub abort{
  my ($code,$msg) = @_;
  #SUMMARY FIRST: IF THE LOG PIPE IS GONE (E.G. TEE KILLED WITH THE JOB) THE PRINT CAN FAIL
  write_summary('failed',$code,$msg);
  local $SIG{PIPE} = 'IGNORE';
  print STDERR scalar(localtime).": ERROR: $msg\n";
  exit $code;
}

#CONFIG TOOL ENTRIES CAN BE COMMANDS WITH ARGUMENTS, E.G. "bedtools sort"
sub find_executable{
  my ($cmd) = split(' ',shift);
  return -f $cmd && -x $cmd if $cmd =~ m{/};
  return grep {-f "$_/$cmd" && -x "$_/$cmd"} split(/:/,$ENV{PATH});
}

#PIPEFAIL SO THAT A FAILING COMMAND INSIDE A PIPE IS NOT MASKED BY THE LAST ONE
sub run{
  my ($cmd) = @_;
  #HOST SHELL STARTUP FILES (E.G. LMOD VIA BASH_ENV UNDER SINGULARITY) MUST NOT RUN FOR EACH COMMAND
  delete local @ENV{qw(BASH_ENV ENV)};
  my $rc = system('bash','-o','pipefail','-c',$cmd);
  fail(2,"Command failed (".cmd_status($rc)."): $cmd") if $rc;
  return;
}

#LIKE run() BUT RETURNS A HANDLE ON THE COMMAND OUTPUT WITHOUT WAITING; close() WAITS AND SETS $?
sub start{
  my ($cmd) = @_;
  delete local @ENV{qw(BASH_ENV ENV)};
  open(my $fh,'-|','bash','-o','pipefail','-c',$cmd) or fail(2,"Command failed (could not start: $!): $cmd");
  return $fh;
}

#THE COMMANDS MUST WRITE TO FILES: THEIR STANDARD OUTPUT IS NOT READ
sub run_parallel{
  my @cmds = @_;
  my @running = map {start($_)} @cmds;
  my @errors = map {close($running[$_]) ? () : "Command failed (".cmd_status($?)."): $cmds[$_]"} 0..$#cmds;
  fail(2,join("\n",@errors)) if @errors;
  return;
}

#LIKE run() BUT RETURNS THE COMMAND OUTPUT
sub capture{
  my ($cmd) = @_;
  my $fh = start($cmd);
  my $out = do {local $/; <$fh>};
  close($fh) or fail(2,"Command failed (".cmd_status($?)."): $cmd");
  return defined $out ? $out : '';
}

sub cmd_status{
  my ($rc) = @_;
  return $rc == -1 ? "could not start: $!" : ($rc & 127) ? "killed by signal ".($rc & 127) : "exit code ".($rc >> 8);
}

sub count_lines{
  my ($file) = @_;
  open(my $fh,'<',$file) or fail(2,"Cannot open $file: $!");
  my $n = 0;
  $n++ while <$fh>;
  close($fh) or fail(2,"Cannot read $file: $!");
  return $n;
}

sub fai_contig_length{
  my ($fai,$contig) = @_;
  open(my $fh,'<',$fai) or return 0;
  while(<$fh>){my @f = split /\t/; return $f[1] if $f[0] eq $contig;}
  return 0;
}

#TEMPORARY FILES IN THE WORKING DIRECTORY BY ROLE; nu_* ARE WRITTEN ONLY BY nu_mt, cn_* ONLY BY cn_mt
#EXACT NAMES: A GLOB SUCH AS tmp_S1* WOULD ALSO MATCH THE FILES OF SAMPLE S10 IN THE SAME DIRECTORY
sub tmp_files{
  my ($tag) = @_;
  return {
    sam => "tmp_$tag.sam", bam => "tmp_$tag.bam", bai => "tmp_$tag.bam.bai", fq => "tmp_$tag.fq", maf => "tmp_$tag.maf", bg => "tmp_$tag.bg",
    nu_unmapped => "tmp1_$tag.bam", nu_mt => "tmp2_$tag.bam", nu_merged => "tmp_final_$tag.bam",
    cn_regions => "tmp_random_$tag.bed", cn_depth => "tmp_random_$tag.cov",
    nosplit => "tmp_${tag}_nosplit.bed", bps => "tmp_${tag}_bps.bed", bpe => "tmp_${tag}_bpe.bed",
    bps_cls => "tmp_${tag}_bps.cls", bpe_cls => "tmp_${tag}_bpe.cls",
  };
}

1;

__END__

=head1 NAME

MitoSAlt::Run - shell commands, exit codes and the run summary

=head1 FUNCTIONS

=over

=item summary_start($file, %values), summary_set(%values), summary_get($key), summary_inc($key)

Set up and update the run summary written to C<log/E<lt>study nameE<gt>.summary.tsv>.

=item write_summary($status, [$code, $message])

Write the summary; returns false if it cannot be written.

=item abort($code, $message)

Write the summary as failed, print the error and exit with C<$code> (1 input, 2 step failed, 3 no reads left).

=item run($command), run_parallel(@commands), capture($command)

Run a command in bash with pipefail; raise a C<MitoSAlt::Error> with code 2 if it fails. C<capture> returns its output.

=item find_executable($command), cmd_status($status), count_lines($file), fai_contig_length($fai, $contig)

Small helpers: tool lookup in PATH, readable command status, line count, contig length from a FASTA index (0 if absent).

=item tmp_files($tag)

Names of the temporary files of a run by role (hash reference); C<nu_*> come from nu_mt, C<cn_*> from cn_mt.

=back

=cut
