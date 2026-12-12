package MitoSAlt::Map;
use strict;
use warnings;
use Exporter 'import';
use MitoSAlt::Error qw(fail);
use MitoSAlt::Run qw(run capture count_lines fai_contig_length summary_set summary_get);

our @EXPORT_OK = qw(map_nu_mt enriched_fastq map_mt copy_number check_mt_bam mt_mean_depth);

sub map_nu_mt{
  my ($cfg,$tag,$fastq) = @_;
  my ($hisat2,$samtools,$threads,$hsindex,$faindex,$refchr,$dna) = @{$cfg}{qw(hisat2 samtools threads hsindex faindex refchr dna)};
  my ($p1,$p2,$single_end) = @{$fastq}{qw(p1 p2 single_end)};

  print scalar(localtime).": Map to NU+MT genome\n";
  my $reads = $single_end ? "-U $p1" : "-1 $p1 -2 $p2";
  if($dna eq 'yes'){run("$hisat2 -p $threads -x $hsindex --no-temp-splicesite --no-spliced-alignment --max-intronlen 5000 $reads -S tmp_$tag.sam");}
  if($dna eq 'no'){run("$hisat2 -p $threads -x $hsindex $reads -S tmp_$tag.sam");}

  #EXTRACT READS
  print scalar(localtime).": Extract reads\n";
  run("$samtools view -@ $threads -bt $faindex tmp_$tag.sam|$samtools sort -@ $threads -o tmp_$tag.bam -");
  run("$samtools index tmp_$tag.bam");
  run("$samtools idxstats tmp_$tag.bam > indel/$tag.count.txt");
  open(my $idx,'<',"indel/$tag.count.txt") or fail(2,"Cannot open indel/$tag.count.txt: $!");
  while(<$idx>){my @f = split /\t/; summary_set(mt_reads => $f[2]) if $f[0] eq $refchr;}
  close($idx) or fail(2,"Cannot read indel/$tag.count.txt: $!");
  fail(3,"No reads mapped to $refchr in the nuclear+MT alignment, check the input FASTQ ".($single_end ? 'file' : 'files')) unless summary_get('mt_reads');
  #UNMAPPED READS; PAIRED: ONLY IF THE MATE IS ALSO UNMAPPED
  my $unmapped = $single_end ? 4 : 12;
  run("$samtools view -u -@ $threads -f $unmapped tmp_$tag.bam > tmp1_$tag.bam");
  run("$samtools view -u -@ $threads tmp_$tag.bam $refchr> tmp2_$tag.bam");
  run("$samtools merge -f -@ $threads tmp_final_$tag.bam tmp1_$tag.bam tmp2_$tag.bam");

  #EXTRACT FASTQ
  print scalar(localtime).": Create FASTQ\n";
  my $fq = "tmp_$tag.fq";
  run("$samtools fastq tmp_final_$tag.bam > $fq"); #ADDS PAIR /1, /2 TO THE READ NAMES HENCE BBMAP REFORMAT NOT REQUIRED
  fail(3,"No reads extracted for MT remapping, $fq is empty") unless -s $fq;
  return $fq;
}

sub enriched_fastq{
  my ($cfg,$tag,$fastq) = @_;
  my ($p1,$p2,$single_end) = @{$fastq}{qw(p1 p2 single_end)};
  return $p1 if $single_end;
  #PAIRED: MERGE MATES INTO ONE FASTQ WITH /1 AND /2 READ NAMES
  my ($reformat,$javamem) = @{$cfg}{qw(reformat javamem)};
  my $fq = "tmp_$tag.fq";
  run("$reformat in=$p1 in2=$p2 out=$fq overwrite=true addslash=t trimreaddescription=t spaceslash=f -Xmx${javamem}g eoom");
  fail(3,"No reads after reformatting the input FASTQ files, $fq is empty") unless -s $fq;
  return $fq;
}

sub map_mt{
  my ($cfg,$tag,$fq) = @_;
  my ($lastal,$lastsp,$mfcv,$samtools,$gcov,$bg2bw,$threads,$score_threshold,$lastindex,$mtfaindex,$refchr) =
    @{$cfg}{qw(lastal lastsp mfcv samtools gcov bg2bw threads score_threshold lastindex mtfaindex refchr)};

  print scalar(localtime).": Map to MT genome\n";
  run("$lastal -Q1 -e$score_threshold -P$threads $lastindex $fq|$lastsp > tmp_$tag.maf");
  run("$mfcv sam -d tmp_$tag.maf|$samtools view -@ $threads -bt $mtfaindex -|$samtools sort -@ $threads -o bam/$tag.bam -");
  run("$samtools index bam/$tag.bam");
  check_mt_bam($samtools,"bam/$tag.bam");
  run("$mfcv tab tmp_$tag.maf > tab/$tag.tab");
  run("gzip -f tab/$tag.tab");

  print scalar(localtime).": Generate Bigwig\n";
  run("$gcov -split -ibam bam/$tag.bam -bg|sort -k1,1 -k2,2n > tmp_$tag.bg");
  run("$bg2bw tmp_$tag.bg $mtfaindex bw/$tag.bw");
  mt_mean_depth("tmp_$tag.bg",$mtfaindex,$refchr);
  return;
}

sub copy_number{
  my ($cfg,$tag) = @_;
  my ($sambamba,$randomBed,$groupBy,$threads,$msize,$gsize) = @{$cfg}{qw(sambamba randomBed groupBy threads msize gsize)};
  run("$sambamba depth window -w $msize bam/$tag.bam|cut -f 1,5 > indel/$tag.cnmt.txt");
  fail(2,"$sambamba depth window wrote no coverage rows to indel/$tag.cnmt.txt") unless count_lines("indel/$tag.cnmt.txt") > 1;
  run("$randomBed -l 1000 -n 3000 -g $gsize > tmp_random_$tag.bed");
  fail(2,"$randomBed produced no regions from $gsize, check that it lists nuclear contigs and their lengths") unless -s "tmp_random_$tag.bed";
  run("$sambamba depth region -L tmp_random_$tag.bed -t $threads -o tmp_random_$tag.cov tmp_$tag.bam");
  #BEDTOOLS GROUPBY EXITS 0 ON AN EMPTY INPUT, SO CHECK FOR COVERAGE ROWS BELOW THE HEADER
  fail(3,"No nuclear reads found in the random regions used for copy number estimation: if the input holds only MT reads, set cn_mt = no (for MT-enriched sequencing also enriched = yes and nu_mt = no)") unless count_lines("tmp_random_$tag.cov") > 1;
  run("$groupBy -g 5 -c 8 -o mean -i tmp_random_$tag.cov >> indel/$tag.cnmt.txt");
  return;
}

sub check_mt_bam{
  my ($samtools,$bam) = @_;
  my $n = capture("$samtools view -c -F 4 $bam");
  chomp($n);
  summary_set(mt_alignments => $n);
  fail(3,"No reads aligned to the MT genome in $bam") unless $n;
  return;
}

#MEAN DEPTH OVER THE MT CONTIG FROM THE BEDGRAPH, TO JUDGE WHETHER A RUN WITHOUT EVENTS HAD ENOUGH COVERAGE
sub mt_mean_depth{
  my ($bg,$fai,$refchr) = @_;
  my $len = fai_contig_length($fai,$refchr) or return;
  open(my $fh,'<',$bg) or fail(2,"Cannot open $bg: $!");
  my $sum = 0;
  while(<$fh>){my @f = split /\t/; $sum += ($f[2]-$f[1])*$f[3] if $f[0] eq $refchr;}
  close($fh) or fail(2,"Cannot read $bg: $!");
  summary_set(mt_mean_depth => sprintf("%.1f",$sum/$len));
  return;
}

1;

__END__

=head1 NAME

MitoSAlt::Map - mapping steps: nuclear+MT alignment, MT remapping with LAST, copy number

=head1 FUNCTIONS

Step subs take the configuration hash C<$cfg> (read only), the study name and C<\%fastq> (p1, p2, single_end) where reads are needed; they write into the working directory.

=over

=item map_nu_mt($cfg, $tag, \%fastq)

HISAT2 to the nuclear+MT genome; reads on the MT contig and unmapped reads (pairs with both mates unmapped) to FASTQ. Writes C<indel/E<lt>tagE<gt>.count.txt>; returns the FASTQ for C<map_mt>.

=item enriched_fastq($cfg, $tag, \%fastq)

Input FASTQ for C<map_mt> in enriched mode: C<p1> for single-end, else the mates merged with BBMap reformat.

=item map_mt($cfg, $tag, $fq)

LAST to the MT genome: C<bam/>, C<tab/> (gzipped), C<bw/>, and the alignment count and mean depth in the run summary.

=item copy_number($cfg, $tag)

MT and nuclear depth to C<indel/E<lt>tagE<gt>.cnmt.txt>.

=item check_mt_bam($samtools, $bam), mt_mean_depth($bedgraph, $fai, $refchr)

Record the number of aligned reads (none: exit 3) and the mean depth over C<$refchr> (skipped when the FAI lacks it).

=back

=cut
