# MitoSAlt::Run: shell commands, exit codes and the run summary
use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib", "$FindBin::Bin/../lib";
use MitoTest qw(workdir);
use MitoSAlt::Run qw(run run_parallel summary_start summary_set summary_get summary_inc write_summary
                     find_executable capture cmd_status count_lines fai_contig_length tmp_files);

my $dir = workdir();

ok find_executable('bash'), 'find_executable: command in PATH';
ok find_executable('bash -o pipefail'), 'find_executable: command with arguments';
ok !find_executable('no-such-tool-xyz'), 'find_executable: missing command';
ok !find_executable("$dir/none"), 'find_executable: missing path';

is capture('printf "a\nb\n"'), "a\nb\n", 'capture: output';
is cmd_status(3 << 8), 'exit code 3', 'cmd_status: exit code';
is cmd_status(9), 'killed by signal 9', 'cmd_status: signal';

open my $fh, '>', "$dir/f.txt" or die $!;
print {$fh} "x\ny\nz\n";
close $fh or die $!;
is count_lines("$dir/f.txt"), 3, 'count_lines';

open $fh, '>', "$dir/mt.fa.fai" or die $!;
print {$fh} "chr1\t1000\t6\t60\t61\nMT\t16569\t1030\t60\t61\n";
close $fh or die $!;
is fai_contig_length("$dir/mt.fa.fai", 'MT'), 16569, 'fai_contig_length: contig';
is fai_contig_length("$dir/mt.fa.fai", 'chrM'), 0, 'fai_contig_length: missing contig';
is fai_contig_length("$dir/none.fai", 'MT'), 0, 'fai_contig_length: missing file';

ok write_summary('running'), 'write_summary before summary_start: nothing to write';
summary_start("$dir/s.summary.tsv", version => '1.0', sample => 's', warnings => 0);
summary_set(mt_reads => 10, clusters => 2);
summary_inc('warnings');
is summary_get('mt_reads'), 10, 'summary_get';
ok write_summary('failed', 2, "Configuration check failed:\n  a\n  b"), 'write_summary';
open $fh, '<', "$dir/s.summary.tsv" or die $!;
is do { local $/; <$fh> },
   "status\tfailed\nexit_code\t2\nmessage\tConfiguration check failed: a; b\nversion\t1.0\nsample\ts\nmt_reads\t10\nclusters\t2\nwarnings\t1\n",
   'write_summary: keys in fixed order, message on one line';
ok !-e "$dir/s.summary.tsv.tmp", 'write_summary: no temporary file left';

# failing commands raise an error with exit code 2 (the script turns it into its exit code)
sub error_of { my ($code) = @_; eval { $code->() }; return $@ }
my $e = error_of(sub { run('exit 4') });
is ref($e), 'MitoSAlt::Error', 'run: failing command raises MitoSAlt::Error';
is $e->code, 2, 'run: exit code 2';
is $e->message, 'Command failed (exit code 4): exit 4', 'run: message';
is error_of(sub { run('false | true') })->code, 2, 'run: failure inside a pipe is not masked';

# run_parallel: each command waits for the file of the other one, so one after the other would time out
my $wait_for = 'for i in $(seq 50); do [ -e %s ] && exit 0; sleep 0.1; done; exit 1';
is error_of(sub { run_parallel(map { "touch $dir/p$_->[0]; " . sprintf($wait_for, "$dir/p$_->[1]") } [1, 2], [2, 1]) }), '',
   'run_parallel: commands run at the same time';
for my $bad (0 .. 2) {
  my @cmds = ('true') x 3;
  $cmds[$bad] = 'exit 4';
  my $err = error_of(sub { run_parallel(@cmds) });
  is ref $err && $err->code, 2, "run_parallel: failing command $bad gives exit code 2";
  is ref $err && $err->message, 'Command failed (exit code 4): exit 4', "run_parallel: failing command $bad, message";
}
is ref error_of(sub { run_parallel('true', 'false | true') }), 'MitoSAlt::Error', 'run_parallel: failure inside a pipe is not masked';
error_of(sub { run_parallel('exit 1', "sleep 0.5; touch $dir/late") });
ok -e "$dir/late", 'run_parallel: waits for the other commands after a failure';

is error_of(sub { capture('exit 3') })->message, 'Command failed (exit code 3): exit 3', 'capture: failing command';
like error_of(sub { count_lines("$dir/none") })->message, qr/^Cannot open .*none: /, 'count_lines: missing file';

# uncaught outside the script, the error still prints its message
my $lib = "$FindBin::Bin/../lib";
my $out = `cd '$dir' && '$^X' -I'$lib' -e 'use MitoSAlt::Error qw(fail); fail(3, "no reads")' 2>&1`;
isnt $? >> 8, 0, 'uncaught: non-zero exit';
like $out, qr/^no reads/, 'uncaught: message as text';

# temporary file names: one per role, all distinct, none shared between samples S1 and S10
my $tmp = tmp_files('S1');
my %names = map { $_ => 1 } values %$tmp;
is scalar(keys %names), scalar(keys %$tmp), 'tmp_files: distinct names';
ok !(grep { $names{$_} } values %{tmp_files('S10')}), 'tmp_files: no name shared with sample S10';
is_deeply [sort grep { /^(nu|cn)_/ } keys %$tmp], [qw(cn_depth cn_regions nu_merged nu_mt nu_unmapped)], 'tmp_files: step-specific files';

done_testing;
