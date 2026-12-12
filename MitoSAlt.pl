#!/usr/bin/env perl
use strict;
use warnings;
use File::Path qw(make_path);
use FindBin qw($Bin $RealBin);
use lib "$RealBin/lib";
use MitoSAlt::Run qw(summary_start summary_set summary_get summary_inc write_summary abort
                    find_executable run capture count_lines fai_contig_length);
use MitoSAlt::Config qw(read_config check_steps check_setup);
use MitoSAlt::SplitReads qw(check_paired build_hash remove_duplicates print_bed process_hash);
use MitoSAlt::Cluster qw(get_cluster build_results print_result);
use Cwd qw(getcwd);
use Sys::Hostname qw(hostname);
use Getopt::Long qw(GetOptions);
use Scalar::Util qw(blessed);

#VERSION FILE NEXT TO THE SCRIPT; BUILDS MAY APPEND THE COMMIT AS SEMVER BUILD METADATA (E.G. 1.1.2+abc1234)
my $VERSION = 'unknown';
if(open(my $vf,'<',"$Bin/VERSION")){
  my $line = <$vf>;
  close($vf) or undef $line;
  if(defined $line){chomp($line); $VERSION = $line if length $line;}
}

#INPUT
my @command = @ARGV;
my $usage = "usage: perl $0 <config_file> <fastq file 1> <fastq file 2> <study name>\n"
          . "   or: perl $0 --single-end <config_file> <fastq file> <study name>";
my ($single_end,$show_version);
GetOptions('single-end|se' => \$single_end, 'version' => \$show_version) or abort(1,"Invalid option, $usage");
if($show_version){print "MitoSAlt $VERSION\n"; exit 0;}
my $nargs = $single_end ? 3 : 4;
abort(1,"Expected $nargs arguments, got ".@ARGV.($single_end || @ARGV != 3 ? '' : ' (for single-end reads add --single-end)').", $usage") unless @ARGV == $nargs;
my ($config_file,$p1,$p2,$tag) = $single_end ? ($ARGV[0],$ARGV[1],undef,$ARGV[2]) : @ARGV;

abort(1,"Configuration file missing, $usage") unless $config_file;
abort(1,($single_end ? "Read file" : "Pair 1 file")." missing, $usage") unless $p1;
abort(1,"Pair 2 file missing, $usage") unless $single_end || $p2;
abort(1,"Study name not given, $usage") unless $tag;
#THE STUDY NAME IS USED UNQUOTED IN SHELL COMMANDS AND FILE NAMES
abort(1,"Study name '$tag' may only contain letters, digits, '.', '_' and '-'") unless $tag =~ /^[\w.-]+$/;

make_path(qw(bam bw indel log plot tab));
my $summary_file = "log/$tag.summary.tsv";
summary_start($summary_file, version => $VERSION, sample => $tag, warnings => 0);
#A SUMMARY LEFT AT "running" MEANS THE PROCESS WAS KILLED (E.G. SIGKILL BY THE OOM KILLER)
write_summary('running') or abort(1,"Cannot write $summary_file: $!");

#ONE LOG PER RUN: OUR MESSAGES AND THE STDOUT/STDERR OF EVERY TOOL GO TO log/<study name>.log AND THE TERMINAL
open(STDOUT,'|-','tee','-i',"log/$tag.log") or abort(1,"Cannot open log/$tag.log: $!");
open(STDERR,'>&',\*STDOUT) or abort(1,"Cannot redirect STDERR to log: $!");
$| = 1;
print scalar(localtime).": MitoSAlt $VERSION\n";
print "Command: $0 @command\n";
print "Host: ".hostname()."\n";
print "Working directory: ".getcwd()."\n";
$SIG{__WARN__} = sub {summary_inc('warnings'); print STDERR scalar(localtime).": WARNING: $_[0]";};

#ERRORS RAISED BY THE MODULES EXIT WITH THEIR CODE; PERL ERRORS AND TERMINATION SIGNALS ARE REPORTED AS FAILED STEPS
$SIG{__DIE__} = sub {return if $^S; my $m = shift; abort($m->code,$m->message) if blessed($m) && $m->isa('MitoSAlt::Error'); chomp($m); abort(2,"Perl error: $m");};
$SIG{$_} = sub {abort(2,"Terminated by SIG$_[0]");} for qw(INT TERM HUP);

#TEMPORARY FILES, EXACT NAMES: A GLOB SUCH AS tmp_S1* WOULD ALSO MATCH THE FILES OF SAMPLE S10 IN THE SAME DIRECTORY
my @tmp_sample = ((map {"tmp_$tag.$_"} qw(sam bam bam.bai fq maf bg)),(map {"tmp_${tag}$_"} qw(_nosplit.bed _bps.bed _bpe.bed _bps.cls _bpe.cls .split.start.bed .split.end.bed .intersect.start.bed .intersect.end.bed)));
my @tmp_nu = ("tmp1_$tag.bam","tmp2_$tag.bam","tmp_final_$tag.bam");
my @tmp_cn = ("tmp_random_$tag.bed","tmp_random_$tag.cov");
#A FAILED RUN KEEPS ITS TEMPORARY FILES FOR DIAGNOSIS; A RERUN OVERWRITES THEM
my @leftover = grep {-e} @tmp_sample,@tmp_nu,@tmp_cn;
warn "Temporary files from an earlier run of $tag found, this run overwrites them: @leftover\n" if @leftover;

my $User_Preferences = read_config($config_file,$single_end);

#PROGRAMS
my $hisat2 = $User_Preferences->{hisat2};
my $lastal = $User_Preferences->{lastal};
my $lastsp = $User_Preferences->{lastsp};
my $mfcv = $User_Preferences->{mfcv};
my $b2fq = $User_Preferences->{b2fq};
my $reformat = $User_Preferences->{reformat};
my $samtools = $User_Preferences->{samtools};
my $sambamba = $User_Preferences->{sambamba};
my $gcov = $User_Preferences->{gcov};
my $intersectBed = $User_Preferences->{intersectBed};
my $sortBed = $User_Preferences->{sortBed};
my $clusterBed = $User_Preferences->{clusterBed};
my $randomBed = $User_Preferences->{randomBed};
my $groupBy = $User_Preferences->{groupBy};
my $bg2bw = $User_Preferences->{bg2bw};

#DATABASES
my $hsindex = $User_Preferences->{hsindex};
my $faindex = $User_Preferences->{faindex};
my $lastindex = $User_Preferences->{lastindex};
my $mtfaindex = $User_Preferences->{mtfaindex};
my $gsize = $User_Preferences->{gsize};
my $MT_fasta = $User_Preferences->{MT_fasta};

#COMPUTATION
my $threads = $User_Preferences->{threads};
#OPTIONAL: JAVA HEAP IN GB FOR BBMAP REFORMAT (ENRICHED MODE), DEFAULT 100
my $javamem = $User_Preferences->{javamem};

#MITOCHONDRIA FEATURES
my $refchr = $User_Preferences->{refchr};
my $msize = $User_Preferences->{msize};
my $orihs = $User_Preferences->{orihs};
my $orihe = $User_Preferences->{orihe};
my $orils = $User_Preferences->{orils};
my $orile = $User_Preferences->{orile};
my $exclude = $User_Preferences->{exclude};
my $dloop1 = $exclude;
my $dloop2 = $msize - $exclude;
my $hash;

#SCORING AND FILTERING FEATURES
my $score_threshold = $User_Preferences->{score_threshold};
my $mismap_threshold = $User_Preferences->{mismap_threshold};
my $split_length = $User_Preferences->{split_length};
my $paired_distance = $User_Preferences->{paired_distance};
my $deletion_threshold_min = $User_Preferences->{deletion_threshold_min};
my $deletion_threshold_max = $User_Preferences->{deletion_threshold_max};
my $breakthreshold = $User_Preferences->{breakthreshold};
my $cluster_threshold =  $User_Preferences->{cluster_threshold};
my $breakspan = $User_Preferences->{breakspan};
my $hplimit = $User_Preferences->{hplimit};
my $flank = $User_Preferences->{flank};
my $split_distance_threshold = $User_Preferences->{split_distance_threshold};

#STEPS
my $dna = $User_Preferences->{dna}; #USE SPECIFIC HISAT PARAMETERS FOR DNA AND RNA SEQUENCING
my $enriched = $User_Preferences->{enriched}; #IF THE SEQUENCING IS MITOCHONDRIAL DNA ENRICHED THEN SKIP THE INITIAL NUCLEAR GENOME ALIGNMENT STEP
my $nu_mt = $User_Preferences->{nu_mt}; #MAPPING TO NUCLEAR AND MITOCHONDRIAL GENOME WITH BOWTIE2
my $rmtmp = $User_Preferences->{rmtmp}; #REMOVE TEMPORARY FILES
my $o_mt = $User_Preferences->{o_mt}; #MITOCHONDRIAL READ EXTRACTION AND REMAPPING TO ONLY MITOCHONDRIAL GENOME WITH LASTAL
my $i_del = $User_Preferences->{i_del}; #IDENTIFICATION AND CLUSTERING OF DELETIONS/DUPLICATIONS
my $cn_mt = $User_Preferences->{cn_mt}; #ESTIMATION OF MT DNA COPY NUMBER

check_steps($User_Preferences,$config_file);

check_setup($User_Preferences, single_end => $single_end, p1 => $p1, p2 => $p2, tag => $tag, script_dir => $Bin);

#MAP TO NU+MT GENOME
if($nu_mt eq 'yes' && $enriched eq 'no'){
  print scalar(localtime).": Map to NU+MT genome\n";
  my $reads = $single_end ? "-U $p1" : "-1 $p1 -2 $p2";
  if($dna eq 'yes'){run("$hisat2 -p $threads -x $hsindex --no-temp-splicesite --no-spliced-alignment --max-intronlen 5000 $reads -S tmp_$tag.sam");}
  if($dna eq 'no'){run("$hisat2 -p $threads -x $hsindex $reads -S tmp_$tag.sam");}

  #EXTRACT READS
  print scalar(localtime).": Extract reads\n";
  run("$samtools view -@ $threads -bt $faindex tmp_$tag.sam|$samtools sort -@ $threads -o tmp_$tag.bam -"); 
  run("$samtools index tmp_$tag.bam");
  run("$samtools idxstats tmp_$tag.bam > indel/$tag.count.txt");
  open(my $idx,'<',"indel/$tag.count.txt") or abort(2,"Cannot open indel/$tag.count.txt: $!");
  while(<$idx>){my @f = split /\t/; summary_set(mt_reads => $f[2]) if $f[0] eq $refchr;}
  close($idx) or abort(2,"Cannot read indel/$tag.count.txt: $!");
  abort(3,"No reads mapped to $refchr in the nuclear+MT alignment, check the input FASTQ ".($single_end ? 'file' : 'files')) unless summary_get('mt_reads');
  #UNMAPPED READS; PAIRED: ONLY IF THE MATE IS ALSO UNMAPPED
  my $unmapped = $single_end ? 4 : 12;
  run("$samtools view -u -@ $threads -f $unmapped tmp_$tag.bam > tmp1_$tag.bam");
  run("$samtools view -u -@ $threads tmp_$tag.bam $refchr> tmp2_$tag.bam");
  run("$samtools merge -f -@ $threads tmp_final_$tag.bam tmp1_$tag.bam tmp2_$tag.bam");

  #EXTRACT FASTQ
  print scalar(localtime).": Create FASTQ\n";
  run("$samtools fastq tmp_final_$tag.bam > tmp_$tag.fq"); #ADDS PAIR /1, /2 TO THE READ NAMES HENCE BBMAP REFORMAT NOT REQUIRED
  abort(3,"No reads extracted for MT remapping, tmp_$tag.fq is empty") unless -s "tmp_$tag.fq";
  #system("$reformat in=tmp.fq out=tmp1.fq overwrite=true -uniquenames -Xmx100g &>> log/$tag.log");
}

if($nu_mt eq 'yes' && $o_mt eq 'yes' && $enriched eq 'no'){
  #REMAP ON MT GENOME
  print scalar(localtime).": Map to MT genome\n";
  run("$lastal -Q1 -e$score_threshold -P$threads $lastindex tmp_$tag.fq|$lastsp > tmp_$tag.maf");
  run("$mfcv sam -d tmp_$tag.maf|$samtools view -@ $threads -bt $mtfaindex -|$samtools sort -@ $threads -o bam/$tag.bam -");
  run("$samtools index bam/$tag.bam");
  check_mt_bam();
  run("$mfcv tab tmp_$tag.maf > tab/$tag.tab");

  #COMPRESS TAB
  run("gzip -f tab/$tag.tab");

  #GENERATE BIGWIG
  print scalar(localtime).": Generate Bigwig\n";
  run("$gcov -split -ibam bam/$tag.bam -bg|sort -k1,1 -k2,2n > tmp_$tag.bg");
  run("$bg2bw tmp_$tag.bg $mtfaindex bw/$tag.bw");
  mt_mean_depth("tmp_$tag.bg");
  #unlink("tmp_$tag.bg");
}

if($nu_mt eq 'no' && $o_mt eq 'yes' && $enriched eq 'yes'){
  #REMAP ON MT GENOME
  print scalar(localtime).": Map to MT genome\n";
  #PAIRED: MERGE MATES INTO ONE FASTQ WITH /1 AND /2 READ NAMES
  my $fq = $p1;
  if(!$single_end){
    $fq = "tmp_$tag.fq";
    run("$reformat in=$p1 in2=$p2 out=$fq overwrite=true addslash=t trimreaddescription=t spaceslash=f -Xmx${javamem}g eoom");
    abort(3,"No reads after reformatting the input FASTQ files, $fq is empty") unless -s $fq;
  }
  run("$lastal -Q1 -e$score_threshold -P$threads $lastindex $fq|$lastsp > tmp_$tag.maf");
  run("$mfcv sam -d tmp_$tag.maf|$samtools view -@ $threads -bt $mtfaindex -|$samtools sort -@ $threads -o bam/$tag.bam -");
  run("$samtools index bam/$tag.bam");
  check_mt_bam();
  run("$mfcv tab tmp_$tag.maf > tab/$tag.tab");

  #COMPRESS TAB
  run("gzip -f tab/$tag.tab");

  #GENERATE BIGWIG
  print scalar(localtime).": Generate Bigwig\n";
  run("$gcov -split -ibam bam/$tag.bam -bg|sort -k1,1 -k2,2n > tmp_$tag.bg");
  run("$bg2bw tmp_$tag.bg $mtfaindex bw/$tag.bw");
  mt_mean_depth("tmp_$tag.bg");
  #unlink("tmp_$tag.bg");
}

if($cn_mt eq 'yes' && $enriched eq 'no' && $o_mt eq 'yes' && $nu_mt eq 'yes'){
  run("$sambamba depth window -w $msize bam/$tag.bam|cut -f 1,5 > indel/$tag.cnmt.txt");
  abort(2,"$sambamba depth window wrote no coverage rows to indel/$tag.cnmt.txt") unless count_lines("indel/$tag.cnmt.txt") > 1;
  run("$randomBed -l 1000 -n 3000 -g $gsize > tmp_random_$tag.bed");
  abort(2,"$randomBed produced no regions from $gsize, check that it lists nuclear contigs and their lengths") unless -s "tmp_random_$tag.bed";
  run("$sambamba depth region -L tmp_random_$tag.bed -t $threads -o tmp_random_$tag.cov tmp_$tag.bam");
  #BEDTOOLS GROUPBY EXITS 0 ON AN EMPTY INPUT, SO CHECK FOR COVERAGE ROWS BELOW THE HEADER
  abort(3,"No nuclear reads found in the random regions used for copy number estimation: if the input holds only MT reads, set cn_mt = no (for MT-enriched sequencing also enriched = yes and nu_mt = no)") unless count_lines("tmp_random_$tag.cov") > 1;
  run("$groupBy -g 5 -c 8 -o mean -i tmp_random_$tag.cov >> indel/$tag.cnmt.txt");
}

#IDENTIFY DELETIONS/DUPLICATIONS
if($i_del eq 'yes'){
  my $infile = "tab/$tag.tab.gz";
  my $bedfile = "indel/$tag.bed";
  my $breakpointfile = "indel/$tag.breakpoint";
  my $clusterfile = "indel/$tag.cluster";
  
  my $check_paired = &check_paired($infile);
  print scalar(localtime).": Build split read hash\n";
    $hash = &build_hash($infile,$check_paired,$score_threshold,$mismap_threshold);
  abort(3,"No alignments in $infile passed the score and mismap thresholds") unless $hash && %$hash;
  &remove_duplicates($hash);

  print scalar(localtime).": Generate non-split read BED\n";
  my $nosplitbed_file = &print_bed($hash,$tag,$refchr);

  print scalar(localtime).": Process hash to get best deletion/duplication candidates\n";
  my %split_opt = (msize => $msize, refchr => $refchr, dloop1 => $dloop1, dloop2 => $dloop2, split_length => $split_length,
                   deletion_threshold_min => $deletion_threshold_min, deletion_threshold_max => $deletion_threshold_max,
                   paired_distance => $paired_distance, split_distance_threshold => $split_distance_threshold);
  my ($bps,$bpe) = ("tmp_${tag}_bps.bed","tmp_${tag}_bpe.bed");
  my $delhash = &process_hash($hash,$bedfile,$breakpointfile,$bps,$bpe,\%split_opt);
  summary_set(split_reads => count_lines($breakpointfile));

  print scalar(localtime).": Build split read clusters\n";
  my %cluster_opt = (sortBed => $sortBed, clusterBed => $clusterBed, intersectBed => $intersectBed, breakspan => $breakspan);
  my $clusterhash = &get_cluster($delhash,$bps,$bpe,$breakthreshold,\%cluster_opt);

  print scalar(localtime).": Generate and print results\n";
  my $clustercount = &build_results($clusterhash,$nosplitbed_file,$refchr,$cluster_threshold,$tag,\%cluster_opt);
  &print_result($clustercount,$clusterfile);
  summary_set(clusters => count_lines($clusterfile));

  #PLOT DELETIONS
  print scalar(localtime).":Plot deletions/duplications\n";
  my $tsvfile = "indel/$tag.tsv";
  #A PLOT FROM AN EARLIER RUN WOULD OTHERWISE REMAIN WHEN THIS RUN FINDS NO EVENTS
  unlink $tsvfile,"plot/$tag.pdf";
  run("Rscript '$Bin/delplot.R' $msize $orihs $orihe $orils $orile indel/$tag.cluster indel/$tag.breakpoint $tag $hplimit $MT_fasta $flank");
  abort(2,"delplot.R did not write $tsvfile") unless -s $tsvfile;
  summary_set(events_reported => count_lines($tsvfile) - 1);
}

if($rmtmp eq 'yes'){
  if($nu_mt eq 'yes'){unlink(@tmp_sample,@tmp_nu);}
  if($o_mt eq 'yes' && $enriched eq 'yes'){unlink @tmp_sample;}
  if($i_del eq 'yes'){unlink @tmp_sample;}
  if($cn_mt eq 'yes'){unlink @tmp_cn;}
}

write_summary('ok',0) or abort(2,"Cannot write $summary_file: $!");
print scalar(localtime).":Finished\n";
###########################################################SUBROUTINES################################################################
sub check_mt_bam{
  my $n = capture("$samtools view -c -F 4 bam/$tag.bam");
  chomp($n);
  summary_set(mt_alignments => $n);
  abort(3,"No reads aligned to the MT genome in bam/$tag.bam") unless $n;
  return;
}

#MEAN DEPTH OVER THE MT CONTIG FROM THE BEDGRAPH, TO JUDGE WHETHER A RUN WITHOUT EVENTS HAD ENOUGH COVERAGE
sub mt_mean_depth{
  my ($bg) = @_;
  my $len = fai_contig_length($mtfaindex,$refchr) or return;
  open(my $fh,'<',$bg) or abort(2,"Cannot open $bg: $!");
  my $sum = 0;
  while(<$fh>){my @f = split /\t/; $sum += ($f[2]-$f[1])*$f[3] if $f[0] eq $refchr;}
  close($fh) or abort(2,"Cannot read $bg: $!");
  summary_set(mt_mean_depth => sprintf("%.1f",$sum/$len));
  return;
}
