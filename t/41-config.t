# MitoSAlt::Config: reading the configuration and checking it against the enabled steps
use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib", "$FindBin::Bin/../lib";
use MitoTest qw(workdir write_config);
use MitoSAlt::Config qw(read_config check_steps check_setup);

sub error_of { my ($code) = @_; eval { $code->() }; return $@ }

my $dir = workdir();
my $file = write_config($dir);
my @warnings;
local $SIG{__WARN__} = sub { push @warnings, @_ };

# the configuration lines are printed to the log
my $printed = '';
my $config = do { local *STDOUT; open STDOUT, '>', \$printed or die $!; read_config($file, 0) };
is $config->{flank}, 15, 'value read';
is $config->{refchr}, 'MT', 'value with a comment after it';
is $config->{gcov}, 'bedtools genomecov', 'value with spaces';
like $printed, qr/^flank = 15$/m, 'configuration lines printed without comments';
is_deeply \@warnings, [], 'no warnings';

open my $fh, '>>', $file or die $!;
print {$fh} "sizelimit = 10000\n";
close $fh or die $!;
$config = do { local *STDOUT; open STDOUT, '>', \my $o or die $!; read_config($file, 0) };
ok !exists $config->{sizelimit}, 'retired key dropped';
like "@warnings", qr/'sizelimit' is not used/, 'retired key: warning';

my $e = error_of(sub { read_config("$dir/none.txt", 0) });
is ref($e), 'MitoSAlt::Error', 'missing file raises MitoSAlt::Error';
is_deeply [$e->code, $e->message], [1, "Configuration file not found: $dir/none.txt"], 'missing file: code 1 and message';

my $se = write_config(workdir(), javamem => 'lots');
$e = error_of(sub { local *STDOUT; open STDOUT, '>', \my $o or die $!; read_config($se, 0) });
like $e->message, qr/'javamem' .* whole number of GB, got 'lots'/, 'javamem checked for paired-end';
is error_of(sub { local *STDOUT; open STDOUT, '>', \my $o or die $!; read_config($se, 1) }), '', 'javamem not checked for single-end';
my $nojava = write_config(workdir(), javamem => '');
is do { local *STDOUT; open STDOUT, '>', \my $o or die $!; read_config($nojava, 0)->{javamem} }, 100, 'javamem empty: default 100';

$e = error_of(sub { check_steps({%$config, nu_mt => 'no', o_mt => 'no', i_del => 'no', cn_mt => 'no'}, 'c.txt') });
like $e->message, qr/^Invalid STEPS combination in c\.txt: no step is on/, 'check_steps: no step on';
is error_of(sub { check_steps($config, 'c.txt') }), '', 'check_steps: shipped steps are valid';

# all problems are reported at once
$e = error_of(sub { check_setup({%$config, nu_mt => 'no', enriched => 'yes', o_mt => 'no', i_del => 'yes', cn_mt => 'no', sortBed => '', MT_fasta => "$dir/none.fa"},
                                single_end => 0, p1 => 'a.fq', p2 => 'b.fq', tag => 's1', script_dir => $dir) });
is $e->code, 1, 'check_setup: code 1';
like $e->message, qr/^Configuration check failed:\n/, 'check_setup: message start';
like $e->message, qr/^  sortBed: missing from configuration$/m, 'check_setup: tool missing from configuration';
like $e->message, qr/^  MT_fasta: file not found or empty: \Q$dir\E\/none\.fa$/m, 'check_setup: reference file missing';
like $e->message, qr/^  delplot\.R not found in \Q$dir\E$/m, 'check_setup: delplot.R looked up in script_dir';
like $e->message, qr{^  tab/s1\.tab\.gz not found, run with o_mt = yes first$}m, 'check_setup: tab file';

done_testing;
