# Full run from FASTQ (nu_mt, o_mt, i_del) on reads generated from the fixtures
use strict;
use warnings;
use Test::More;
use File::Copy qw(copy);
use File::Path qw(make_path);
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw($DATA have have_r workdir write_config run_mitosalt read_gz write_gz read_tsv read_scenarios);

my @tools = qw(hisat2 hisat2-build lastal lastdb last-split maf-convert samtools bedtools bedGraphToBigWig reformat.sh);
my @r = qw(plotrix);
plan skip_all => "needs @tools and the R packages @r" unless have(@tools) && have_r(@r);

my $dir = workdir();
my $events = read_scenarios();

# MT-only reference stands in for nuclear + MT, so no genome index is needed
make_path("$dir/ref");
copy("$DATA/rCRS.fa", "$dir/ref/mt.fa") or die $!;
for my $cmd (['samtools', 'faidx', "$dir/ref/mt.fa"],
             ['hisat2-build', '-q', "$dir/ref/mt.fa", "$dir/ref/mt"],
             ['lastdb', '-uNEAR', "$dir/ref/mt", "$dir/ref/mt.fa"]) {
  system(@$cmd) == 0 or BAIL_OUT("@$cmd failed");
}

for my $scenario (qw(neg single)) {
  system($^X, "$DATA/make_fixtures.pl", 'inject', '--base', "$DATA/hg002_base", '--mt', "$DATA/hg002_mt.fa",
         '--scenarios', "$DATA/scenarios.tsv", '--outdir', "$dir/reads", '--only', $scenario) == 0
    or BAIL_OUT("make_fixtures.pl failed for $scenario");
}

my $config = write_config($dir,
  hsindex => "$dir/ref/mt", faindex => "$dir/ref/mt.fa.fai",
  lastindex => "$dir/ref/mt", mtfaindex => "$dir/ref/mt.fa.fai");

# MT-enriched sequencing: reads go to the MT alignment directly, paired reads merged by reformat first
my $enriched = write_config(workdir(), enriched => 'yes', nu_mt => 'no', javamem => 2,
  lastindex => "$dir/ref/mt", mtfaindex => "$dir/ref/mt.fa.fai");

my @runs = (
  ['MitoSAlt.pl',    'neg',    ["$dir/reads/neg_R1.fq.gz", "$dir/reads/neg_R2.fq.gz"], $config],
  ['MitoSAlt.pl',    'single', ["$dir/reads/single_R1.fq.gz", "$dir/reads/single_R2.fq.gz"], $config],
  ['MitoSAlt_SE.pl', 'single', ["$dir/reads/single_R1.fq.gz"], $config],
  ['MitoSAlt.pl',    'single', ["$dir/reads/single_R1.fq.gz", "$dir/reads/single_R2.fq.gz"], $enriched, 'enriched'],
  ['MitoSAlt_SE.pl', 'single', ["$dir/reads/single_R1.fq.gz"], $enriched, 'enriched'],
);

for my $run (@runs) {
  my ($script, $scenario, $fastq, $run_config, $mode) = @$run;
  subtest join(' ', $script, $scenario, $mode // ()) => sub {
    my $work = workdir();
    my ($rc, $out) = run_mitosalt($work, $script, $run_config, @$fastq, $scenario);
    is $rc, 0, 'exit 0' or diag $out;
    ok -s "$work/tab/$scenario.tab.gz", 'tab file written';
    is_deeply [glob("$work/tmp*")], [], 'rmtmp = yes: temporary files removed';

    my $rows = read_tsv("$work/indel/$scenario.tsv");
    is scalar @$rows, scalar @{$events->{$scenario}}, 'number of events';
    for my $e (@{$events->{$scenario}}) {
      ok scalar(grep {
        $_->{'final.event'} eq $e->{call}
          && abs($_->{'final.start'} - $e->{call_start}) <= 5
          && abs($_->{'final.end'} - $e->{call_end}) <= 5
      } @$rows), "$e->{call} $e->{call_start}-$e->{call_end} called";
    }
  };
}

# score_threshold is also the minimum score of lastal, recorded in the tab file header
my $score_config = write_config(workdir(),
  hsindex => "$dir/ref/mt", faindex => "$dir/ref/mt.fa.fai",
  lastindex => "$dir/ref/mt", mtfaindex => "$dir/ref/mt.fa.fai", score_threshold => 100);
my $score_work = workdir();
my ($score_rc, $score_out) = run_mitosalt($score_work, 'MitoSAlt.pl', $score_config,
                                          "$dir/reads/neg_R1.fq.gz", "$dir/reads/neg_R2.fq.gz", 'neg');
is $score_rc, 0, 'score_threshold 100: exit 0' or diag $score_out;
my ($header) = grep { /^# a=/ } read_gz("$score_work/tab/neg.tab.gz");
like $header // '', qr/ e=100 /, 'score_threshold 100: lastal -e100';

# A rerun after a failed run overwrites the temporary files the failed run left, says so in the log and removes them at the end
my $fail_config = write_config(workdir(),
  hsindex => "$dir/ref/mt", faindex => "$dir/ref/mt.fa.fai",
  lastindex => "$dir/ref/mt", mtfaindex => "$dir/ref/mt.fa.fai", lastal => 'false');
my $rerun = workdir();
my @neg = ("$dir/reads/neg_R1.fq.gz", "$dir/reads/neg_R2.fq.gz");
my ($fail_rc) = run_mitosalt($rerun, 'MitoSAlt.pl', $fail_config, @neg, 'neg');
is $fail_rc, 2, 'failed run: exit 2';
ok -e "$rerun/tmp_final_neg.bam", 'failed run: temporary files left';
my ($rerun_rc, $rerun_out) = run_mitosalt($rerun, 'MitoSAlt.pl', $config, @neg, 'neg');
is $rerun_rc, 0, 'rerun: exit 0' or diag $rerun_out;
like $rerun_out, qr/WARNING: Temporary files from an earlier run of neg found, this run overwrites them: .*tmp_final_neg\.bam/, 'rerun: warning';
opendir my $dh, $rerun or die $!;
is_deeply [grep { /^tmp/ } readdir $dh], [], 'rerun: temporary files removed';

# Reads that match nothing: no MT reads after the first alignment, exit 3
srand(1);
my @random = map { join '', map { (qw(A C G T))[rand 4] } 1 .. 151 } 1 .. 400;
for my $mate (1, 2) {
  write_gz("$dir/reads/random_R$mate.fq.gz",
           map { sprintf "\@r%06d/%d\n%s\n+\n%s\n", $_ + 1, $mate, $random[2 * $_ + $mate - 1], 'J' x 151 } 0 .. 199);
}
my ($rc, $out) = run_mitosalt(workdir(), 'MitoSAlt.pl', $config,
                              "$dir/reads/random_R1.fq.gz", "$dir/reads/random_R2.fq.gz", 'random');
is $rc, 3, 'random reads: exit 3';
like $out, qr/No reads mapped to MT/, 'random reads: message';

# MT reads only with cn_mt = yes: a random nuclear contig without reads, exit 3
my $cn = workdir();
make_path("$cn/ref");
copy("$DATA/rCRS.fa", "$cn/ref/nu.fa") or die $!;
open my $fh, '>>', "$cn/ref/nu.fa" or die $!;
print {$fh} ">chr1\n", (map { join('', map { (qw(A C G T))[rand 4] } 1 .. 80) . "\n" } 1 .. 250);
close $fh or die $!;
open $fh, '>', "$cn/nuclear.size" or die $!;
print {$fh} "chr1\t20000\n";
close $fh or die $!;
for my $cmd (['samtools', 'faidx', "$cn/ref/nu.fa"], ['hisat2-build', '-q', "$cn/ref/nu.fa", "$cn/ref/nu"]) {
  system(@$cmd) == 0 or BAIL_OUT("@$cmd failed");
}
my $cn_config = write_config($cn, cn_mt => 'yes', gsize => "$cn/nuclear.size",
  hsindex => "$cn/ref/nu", faindex => "$cn/ref/nu.fa.fai",
  lastindex => "$dir/ref/mt", mtfaindex => "$dir/ref/mt.fa.fai");
($rc, $out) = run_mitosalt($cn, 'MitoSAlt.pl', $cn_config,
                           "$dir/reads/neg_R1.fq.gz", "$dir/reads/neg_R2.fq.gz", 'neg');
is $rc, 3, 'MT reads only with cn_mt = yes: exit 3';
like $out, qr/if the input holds only MT reads, set cn_mt = no/, 'MT reads only with cn_mt = yes: message';

# MT reads plus 400 pairs from the nuclear contig with cn_mt = yes: MT and nuclear depth written
# (random regions, so only the rows are checked, not the values; the nuclear row is grouped by region size)
my ($chr1) = do { local $/; open my $in, '<', "$cn/ref/nu.fa" or die $!; <$in> } =~ />chr1\n([ACGT\n]+)/;
$chr1 =~ s/\n//g;
my @starts = map { int rand(length($chr1) - 400) } 1 .. 400;
for my $mate (1, 2) {
  my @nu = map {
    my $seq = $mate == 1 ? substr($chr1, $starts[$_], 151) : reverse(substr($chr1, $starts[$_] + 249, 151));
    $seq =~ tr/ACGT/TGCA/ if $mate == 2;
    sprintf "\@n%06d/%d\n%s\n+\n%s\n", $_ + 1, $mate, $seq, 'J' x 151;
  } 0 .. $#starts;
  write_gz("$dir/reads/cn_R$mate.fq.gz", read_gz("$dir/reads/neg_R$mate.fq.gz"), @nu);
}
my $cn_ok = workdir();
($rc, $out) = run_mitosalt($cn_ok, 'MitoSAlt.pl', $cn_config, "$dir/reads/cn_R1.fq.gz", "$dir/reads/cn_R2.fq.gz", 'cn');
is $rc, 0, 'MT and nuclear reads with cn_mt = yes: exit 0' or diag $out;
open $fh, '<', "$cn_ok/indel/cn.cnmt.txt" or die $!;
my @cnmt = map { (split /\t/)[0] } <$fh>;
close $fh or die $!;
is_deeply \@cnmt, ['# chrom', 'MT', '1000'], 'MT and nuclear reads with cn_mt = yes: header, MT row, nuclear row keyed by region size';

# gsize contig names that the reference does not have stop the run before mapping
open $fh, '>', "$cn/nuclear.size" or die $!;
print {$fh} "1\t20000\n";
close $fh or die $!;
($rc, $out) = run_mitosalt($cn, 'MitoSAlt.pl', $cn_config,
                           "$dir/reads/neg_R1.fq.gz", "$dir/reads/neg_R2.fq.gz", 'neg');
is $rc, 1, 'gsize contig not in the reference: exit 1';
like $out, qr/gsize: 1 contigs not in .*nu\.fa\.fai, first: 1\n/, 'gsize contig not in the reference: message';

# gsize must not list the MT contig
open $fh, '>', "$cn/nuclear.size" or die $!;
print {$fh} "chr1\t20000\nMT\t16569\n";
close $fh or die $!;
($rc, $out) = run_mitosalt($cn, 'MitoSAlt.pl', $cn_config,
                           "$dir/reads/neg_R1.fq.gz", "$dir/reads/neg_R2.fq.gz", 'neg');
is $rc, 1, 'gsize lists MT: exit 1';
like $out, qr/gsize: lists refchr 'MT', it must list nuclear contigs only/, 'gsize lists MT: message';

# one failing maf-convert among the parallel ones stops the script
{
  my $bad = workdir();
  open my $fh, '>', "$bad/mfcv" or die $!;
  print $fh qq{case "\$*" in *maf.2) exit 7;; esac; exec maf-convert "\$@"\n};
  close $fh or die $!;
  my $cfg = write_config($bad, enriched => 'yes', nu_mt => 'no', threads => 4, mfcv => "bash $bad/mfcv",
    lastindex => "$dir/ref/mt", mtfaindex => "$dir/ref/mt.fa.fai");
  my ($code, $out) = run_mitosalt($bad, 'MitoSAlt_SE.pl', $cfg, "$dir/reads/single_R1.fq.gz", 'bad');
  is $code, 2, 'failing MAF chunk: exit code 2';
  like $out, qr/ERROR: Command failed \(exit code 7\): .*maf\.2 /, 'failing MAF chunk: message names the command';
}

done_testing;
