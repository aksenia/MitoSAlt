# MitoSAlt::Map: aligned-read check and mean MT depth (the mapping steps run in the harness scenarios)
use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib", "$FindBin::Bin/../lib";
use MitoTest qw(workdir have);
use MitoSAlt::Run qw(summary_set summary_get);
use MitoSAlt::Map qw(check_mt_bam mt_mean_depth);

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

done_testing();
