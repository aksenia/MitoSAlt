# MitoSAlt::Map: MAF conversion, aligned-read check and mean MT depth (the mapping steps run in the harness scenarios)
use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib", "$FindBin::Bin/../lib";
use MitoTest qw(workdir have read_gz);
use MitoSAlt::Run qw(summary_set summary_get);
use MitoSAlt::Map qw(n_chunks split_maf convert_maf check_mt_bam mt_mean_depth);

my $dir = workdir();

sub write_file {
  my ($name, @lines) = @_;
  open my $fh, '>', $name or die $!;
  print $fh map { join("\t", @$_) . "\n" } @lines;
  close $fh or die $!;
}

# depth summed over MT only: 10 bp x 5 + 50 bp x 2 + 40 bp x 0 = 150 over 100 bp
write_file("$dir/mt.fa.fai", ['MT', 100, 4, 60, 61]);
write_file("$dir/a.bg", ['MT', 0, 10, 5], ['MT', 10, 60, 2], ['chr1', 0, 100, 99], ['MT', 60, 100, 0]);
mt_mean_depth("$dir/a.bg", "$dir/mt.fa.fai", 'MT');
is summary_get('mt_mean_depth'), '1.5', 'mt_mean_depth: other contigs ignored';

summary_set(mt_mean_depth => undef);
mt_mean_depth("$dir/a.bg", "$dir/mt.fa.fai", 'chrM');
is summary_get('mt_mean_depth'), undef, 'mt_mean_depth: contig not in the FAI, no value';

SKIP: {
  skip 'samtools not in PATH', 4 unless have('samtools');
  my @head = (['@SQ', 'SN:MT', 'LN:100']);
  my @mapped = (['r1', 0, 'MT', 1, 60, '10M', '*', 0, 0, 'ACGTACGTAC', 'IIIIIIIIII']);
  my @unmapped = (['r2', 4, '*', 0, 0, '*', '*', 0, 0, 'ACGT', 'IIII']);
  write_file("$dir/a.sam", @head, @mapped, @unmapped);
  write_file("$dir/b.sam", @head, @unmapped);
  system("samtools view -b -o $dir/$_.bam $dir/$_.sam") == 0 or die for qw(a b);

  check_mt_bam('samtools', "$dir/a.bam");
  is summary_get('mt_alignments'), 1, 'check_mt_bam: unmapped read not counted';

  eval { check_mt_bam('samtools', "$dir/b.bam") };
  my $err = $@;
  ok ref $err && $err->isa('MitoSAlt::Error'), 'check_mt_bam: no aligned reads raises an error';
  is ref $err && $err->code, 3, 'check_mt_bam: exit code 3';
  like ref $err && $err->message, qr{No reads aligned to the MT genome in \Q$dir/b.bam\E}, 'check_mt_bam: message names the BAM';
}

# one chunk per thread except the one for the tab conversion
is_deeply [map { n_chunks($_) } 1, 2, 3, 5, 6, 64], [1, 1, 2, 4, 4, 4], 'n_chunks: threads - 1, from 1 to 4';

# MAF with several reads per position: their order in the BAM is the order in the MAF
sub read_file { my ($name) = @_; open my $fh, '<', $name or die "$name: $!"; local $/; return scalar(<$fh>) // '' }
my @records = map {
  my $start = $_ * 7 % 3;
  "a score=10 mismap=1e-05\ns MT $start 10 + 100 ACGTACGTAC\ns q$_ 0 10 + 10 ACGTACGTAC\nq q$_ IIIIIIIIII\n\n"
} 1 .. 20;
my $maf = "$dir/t.maf";
sub write_maf { open my $fh, '>', $maf or die $!; print $fh @_; close $fh or die $! }

write_maf("# LAST version 1\n#\n", @records);
my @chunks = split_maf($maf, 3);
is scalar(@chunks), 3, 'split_maf: number of chunks';
is join('', map { read_file($_) } @chunks), read_file($maf), 'split_maf: chunks joined give the MAF';
is scalar(grep { read_file($_) =~ /\Aa / } @chunks[1, 2]), 2, 'split_maf: cut at record starts';
my @n = map { my $n = () = read_file($_) =~ /^a /mg; $n } @chunks;
ok !(grep { $_ < 5 || $_ > 8 } @n), "split_maf: similar sizes (@n)";

write_maf(@records[0, 1]);
@chunks = split_maf($maf, 4);
is join('', map { read_file($_) } @chunks), read_file($maf), 'split_maf: fewer records than chunks';
ok !(grep { -z } @chunks), 'split_maf: no empty chunk';
write_maf("# LAST version 1\n");
is scalar(@chunks = split_maf($maf, 4)), 1, 'split_maf: MAF without alignments, one chunk';

# convert_maf works in the current directory, as the script does
chdir $dir or die $!;
mkdir $_ or die $! for qw(bam tab);
write_maf("# LAST version 1\n", @records);
rename $maf, 'tmp_S.maf' or die $!;
my %cfg = (mfcv => 'maf-convert', samtools => 'samtools', threads => 4, mtfaindex => "$dir/mt.fa.fai");

for my $case (['*maf.1', 'first chunk'], ['*maf.2', 'middle chunk'], ['*maf.3', 'last chunk'], ['tab*', 'tab']) {
  my ($pattern, $name) = @$case;
  open my $fh, '>', 'mfcv' or die $!;
  print $fh qq{case "\$*" in $pattern) exit 7;; esac\n};
  close $fh or die $!;
  eval { convert_maf({%cfg, mfcv => 'bash mfcv', samtools => 'true'}, 'S') };
  my $err = $@;
  is ref $err && $err->code, 2, "convert_maf: $name fails, exit code 2";
  like ref $err && $err->message, qr/exit code 7/, "convert_maf: $name fails, message";
}

SKIP: {
  skip 'maf-convert or samtools not in PATH', 5 unless have(qw(maf-convert samtools));
  system('bash', '-o', 'pipefail', '-c', 'maf-convert sam -d tmp_S.maf | samtools view -bt mt.fa.fai - | samtools sort -o whole.bam - 2>/dev/null') == 0 or die;
  my $whole = `samtools view whole.bam`;
  is scalar(() = $whole =~ /\n/g), 20, 'convert_maf: test MAF has 20 records';
  for my $threads (1, 4) {
    convert_maf({%cfg, threads => $threads}, 'S');
    is `samtools view bam/S.bam`, $whole, "convert_maf: $threads threads, same BAM records in the same order";
  }
  is join('', read_gz('tab/S.tab.gz')), `maf-convert tab tmp_S.maf`, 'convert_maf: same tab';
  is_deeply [glob 'tmp_S.maf?*'], [], 'convert_maf: chunk files removed';
}

done_testing();
