#!/usr/bin/env perl
use strict;
use warnings;
use File::Path qw(make_path);
use FindBin qw($RealBin);
use lib "$RealBin/lib";
use MitoSAlt::Run qw(summary_start summary_set summary_inc write_summary abort run count_lines tmp_files);
use MitoSAlt::Config qw(read_config check_steps check_setup);
use MitoSAlt::SplitReads qw(check_paired build_hash remove_duplicates print_bed process_hash);
use MitoSAlt::Cluster qw(get_cluster build_results print_result);
use MitoSAlt::Map qw(map_nu_mt enriched_fastq map_mt copy_number);
use MitoSAlt::Events qw(read_mt_fasta call_events write_tsv write_events);
use Cwd qw(getcwd);
use Sys::Hostname qw(hostname);
use Getopt::Long qw(GetOptions);
use Scalar::Util qw(blessed);

#VERSION FILE NEXT TO THE SCRIPT; BUILDS MAY APPEND THE COMMIT AS SEMVER BUILD METADATA (E.G. 1.1.2+abc1234)
my $VERSION = 'unknown';
if(open(my $vf,'<',"$RealBin/VERSION")){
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

my $tmp = tmp_files($tag);
#A FAILED RUN KEEPS ITS TEMPORARY FILES FOR DIAGNOSIS; A RERUN OVERWRITES THEM
my @leftover = grep {-e} sort values %$tmp;
warn "Temporary files from an earlier run of $tag found, this run overwrites them: @leftover\n" if @leftover;

my $cfg = read_config($config_file,$single_end);
check_steps($cfg,$config_file);
check_setup($cfg, single_end => $single_end, p1 => $p1, p2 => $p2, tag => $tag, script_dir => $RealBin);
my %step = map {$_ => $cfg->{$_} eq 'yes'} qw(nu_mt o_mt i_del cn_mt rmtmp);

#MAPPING; CONDITIONS RELY ON check_steps: nu_mt = yes ONLY WITH enriched = no, o_mt = yes NEEDS nu_mt OR enriched, cn_mt NEEDS BOTH
my %fastq = (p1 => $p1, p2 => $p2, single_end => $single_end);
my $fq;
$fq = map_nu_mt($cfg,$tag,\%fastq) if $step{nu_mt};
if($step{o_mt}){
  $fq //= enriched_fastq($cfg,$tag,\%fastq);
  map_mt($cfg,$tag,$fq);
}
copy_number($cfg,$tag) if $step{cn_mt};

#IDENTIFY DELETIONS/DUPLICATIONS
if($step{i_del}){
  my $infile = "tab/$tag.tab.gz";
  my $bedfile = "indel/$tag.bed";
  my $breakpointfile = "indel/$tag.breakpoint";
  my $clusterfile = "indel/$tag.cluster";

  my $check_paired = check_paired($infile);
  print scalar(localtime).": Build split read hash\n";
  my $hash = build_hash($infile,$check_paired,$cfg->{score_threshold},$cfg->{mismap_threshold});
  abort(3,"No alignments in $infile passed the score and mismap thresholds") unless $hash && %$hash;
  remove_duplicates($hash);

  print scalar(localtime).": Generate non-split read BED\n";
  print_bed($hash,$tmp->{nosplit},$cfg->{refchr});

  print scalar(localtime).": Process hash to get best deletion/duplication candidates\n";
  #D-LOOP: READS SPANNING BOTH exclude AND msize - exclude ARE SKIPPED
  my %split_opt = ((map {$_ => $cfg->{$_}} qw(msize refchr split_length deletion_threshold_min deletion_threshold_max paired_distance split_distance_threshold)),
                   dloop1 => $cfg->{exclude}, dloop2 => $cfg->{msize} - $cfg->{exclude});
  my $delhash = process_hash($hash,$bedfile,$breakpointfile,$tmp->{bps},$tmp->{bpe},\%split_opt);
  #THE ALIGNMENTS ARE NOT USED AFTER THIS: FREE THEM BEFORE build_results LOADS THE NON-SPLIT READS
  undef $hash;
  summary_set(split_reads => count_lines($breakpointfile));

  print scalar(localtime).": Build split read clusters\n";
  my %cluster_opt = map {$_ => $cfg->{$_}} qw(sortBed clusterBed breakspan);
  my $clusterhash = get_cluster($delhash,$tmp,$cfg->{breakthreshold},\%cluster_opt);

  print scalar(localtime).": Generate and print results\n";
  my $clustercount = build_results($clusterhash,$tmp,$cfg->{cluster_threshold},\%cluster_opt);
  print_result($clustercount,$clusterfile);
  summary_set(clusters => count_lines($clusterfile));

  #PLOT DELETIONS
  print scalar(localtime).":Plot deletions/duplications\n";
  my $tsvfile = "indel/$tag.tsv";
  my $eventsfile = "indel/$tag.events.tsv";
  my $pdffile = "plot/$tag.pdf";
  #A PLOT FROM AN EARLIER RUN WOULD OTHERWISE REMAIN WHEN THIS RUN FINDS NO EVENTS
  unlink $tsvfile,$eventsfile,$pdffile;
  my $seq = read_mt_fasta($cfg->{MT_fasta});
  my %event_opt = map {$_ => $cfg->{$_}} qw(orihs orihe orils orile hplimit flank);
  my $events = call_events($clusterfile,$breakpointfile,$seq,\%event_opt);
  write_tsv($events,$tsvfile,$tag);
  write_events($events,$eventsfile);
  run("Rscript '$RealBin/delplot.R' $eventsfile ".length($seq)." $pdffile") if @$events;
  summary_set(events_reported => scalar @$events);
}

#nu_* AND cn_* FILES ONLY WHEN THEIR STEP RAN: OTHERWISE THEY ARE LEFT FROM AN EARLIER RUN
if($step{rmtmp}){
  my %ran = (nu => $step{nu_mt}, cn => $step{cn_mt});
  unlink map {$tmp->{$_}} grep {!/^(nu|cn)_/ || $ran{$1}} keys %$tmp;
}

write_summary('ok',0) or abort(2,"Cannot write $summary_file: $!");
print scalar(localtime).":Finished\n";
