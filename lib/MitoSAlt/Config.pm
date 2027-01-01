package MitoSAlt::Config;
use strict;
use warnings;
use Exporter 'import';
use MitoSAlt::Error qw(fail);
use MitoSAlt::Run qw(find_executable fai_contig_length);

our @EXPORT_OK = qw(read_config check_steps check_setup);

#READ AND CHECK THE CONFIGURATION FILE; RETURNS THE KEYS AND VALUES
sub read_config{
  my ($config_file,$single_end) = @_;
  fail(1,"Configuration file not found: $config_file") unless -f $config_file;

  #LOAD CONFIGURATION FILE
  open(my $in,'<',$config_file) or fail(1,"Cannot read configuration file $config_file: $!");
  my $User_Preferences;
  while (<$in>) {
      chomp;                  # no newline
      s/#.*//;                # no comments
      s/^\s+//;               # no leading white
      s/\s+$//;               # no trailing white
      next unless length;     # anything left?
      my ($var, $value) = split(/\s*=\s*/, $_, 2);
      $User_Preferences->{$var} = $value;
      my $line = $_;
      print $line."\n";
  }
  close($in) or fail(1,"Cannot read configuration file $config_file: $!");

  #OLD NAME OF mismap_threshold, KEPT SO EXISTING CONFIGURATIONS RUN
  if(defined $User_Preferences->{evalue_threshold}){
    fail(1,"$config_file sets both mismap_threshold and its old name evalue_threshold, keep only mismap_threshold") if defined $User_Preferences->{mismap_threshold};
    warn "Key 'evalue_threshold' is deprecated, use 'mismap_threshold': the value is compared with the LAST mismap probability\n";
    $User_Preferences->{mismap_threshold} = delete $User_Preferences->{evalue_threshold};
  }

  #RETIRED KEYS, ACCEPTED SO EXISTING CONFIGURATIONS RUN
  for my $key (qw(sizelimit intersectBed b2fq)){
    warn "Key '$key' is not used and is ignored\n" if defined delete $User_Preferences->{$key};
  }

  my @step_keys = qw(dna enriched nu_mt rmtmp o_mt i_del cn_mt);
  my @param_keys = qw(threads refchr msize exclude orihs orihe orils orile score_threshold mismap_threshold split_length paired_distance deletion_threshold_min deletion_threshold_max breakthreshold cluster_threshold breakspan hplimit flank split_distance_threshold);
  my @missing = grep {!defined $User_Preferences->{$_} || $User_Preferences->{$_} eq ''} (@step_keys,@param_keys);
  fail(1,"Missing keys in $config_file: @missing") if @missing;
  for my $key (@step_keys){
    fail(1,"Key '$key' in $config_file must be 'yes' or 'no', got '$User_Preferences->{$key}'") unless $User_Preferences->{$key} =~ /^(yes|no)$/;
  }
  #NON-NUMERIC VALUES WOULD BE USED AS 0 OR A NUMERIC PREFIX WITHOUT AN ERROR
  my @not_numeric = grep {$_ ne 'refchr' && $User_Preferences->{$_} !~ /^[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?$/} @param_keys;
  fail(1,"Keys in $config_file must be numbers: ".join(", ",map {"$_ = '$User_Preferences->{$_}'"} @not_numeric)) if @not_numeric;
  #ALSO THE MINIMUM SCORE OF lastal (-e), WHICH TAKES A WHOLE NUMBER
  fail(1,"Key 'score_threshold' in $config_file must be a whole number, got '$User_Preferences->{score_threshold}'") unless $User_Preferences->{score_threshold} =~ /^[1-9]\d*$/;

  #OPTIONAL: JAVA HEAP IN GB FOR BBMAP REFORMAT (ENRICHED MODE); SAME KEY AS THE NF-CORE/RAREDISEASE PATCH
  my $javamem = (defined $User_Preferences->{javamem} && $User_Preferences->{javamem} ne '') ? $User_Preferences->{javamem} : 100;
  fail(1,"Key 'javamem' in $config_file must be a whole number of GB, got '$javamem'") unless $single_end || $javamem =~ /^[1-9]\d*$/;
  $User_Preferences->{javamem} = $javamem;

  #OPTIONAL dbdir: RELATIVE DATABASE PATHS ARE READ FROM IT, OTHERWISE FROM THE WORKING DIRECTORY
  my $dbdir = defined $User_Preferences->{dbdir} ? $User_Preferences->{dbdir} : q{};
  if($dbdir ne q{}){
    fail(1,"Key 'dbdir' in $config_file is not a directory: '$dbdir'") unless -d $dbdir;
    print "Database directory: $dbdir\n";
    for my $key (qw(hsindex faindex lastindex mtfaindex gsize MT_fasta)){
      my $path = $User_Preferences->{$key};
      $User_Preferences->{$key} = "$dbdir/$path" if defined $path && $path ne q{} && $path !~ m{^/};
    }
  }
  return $User_Preferences;
}

#STOP IF THE CONFIGURATION STEPS DO NOT MATCH
sub check_steps{
  my ($User_Preferences,$config_file) = @_;
  my ($enriched,$nu_mt,$o_mt,$i_del,$cn_mt) = @{$User_Preferences}{qw(enriched nu_mt o_mt i_del cn_mt)};
  my @step_errors;
  push @step_errors, "nu_mt = yes needs enriched = no" if $nu_mt eq 'yes' && $enriched eq 'yes';
  push @step_errors, "o_mt = yes without nu_mt needs enriched = yes, otherwise no reads are mapped" if $o_mt eq 'yes' && $nu_mt eq 'no' && $enriched eq 'no';
  push @step_errors, "no step is on, set nu_mt, o_mt or i_del to yes" if $nu_mt eq 'no' && $o_mt eq 'no' && $i_del eq 'no';
  push @step_errors, "cn_mt = yes needs nu_mt = yes and o_mt = yes" if $cn_mt eq 'yes' && ($nu_mt eq 'no' || $o_mt eq 'no');
  push @step_errors, "i_del = yes after nu_mt needs o_mt = yes" if $i_del eq 'yes' && $o_mt eq 'no' && $nu_mt eq 'yes';
  fail(1,"Invalid STEPS combination in $config_file: ".join('; ',@step_errors)." (enriched=$enriched nu_mt=$nu_mt o_mt=$o_mt i_del=$i_del cn_mt=$cn_mt), see README") if @step_errors;
  return;
}

#INPUT FILES, TOOLS AND REFERENCE FILES NEEDED BY THE ENABLED STEPS
sub check_setup{
  my ($User_Preferences,%run) = @_;
  my ($single_end,$p1,$p2,$tag,$script_dir) = @run{qw(single_end p1 p2 tag script_dir)};
  my ($enriched,$nu_mt,$o_mt,$i_del,$cn_mt,$hsindex,$lastindex,$faindex,$mtfaindex,$gsize,$refchr) =
    @{$User_Preferences}{qw(enriched nu_mt o_mt i_del cn_mt hsindex lastindex faindex mtfaindex gsize refchr)};
  #ONLY THE MAPPING STEPS READ THE FASTQ FILES
  if($nu_mt eq 'yes' || $o_mt eq 'yes'){
    fail(1,"FASTQ file".($single_end ? '' : ' 1')." not found or empty: $p1") unless -s $p1;
    fail(1,"FASTQ file 2 not found or empty: $p2") unless $single_end || -s $p2;
  }

  #CHECK TOOLS AND REFERENCE FILES NEEDED BY THE ENABLED STEPS
  my (@tools,@files,@problems);
  if($nu_mt eq 'yes'){
    push @tools, qw(hisat2 samtools);
    push @files, qw(faindex);
    push @problems, "hsindex: no HISAT2 index found at $hsindex" unless (-s "$hsindex.1.ht2" || -s "$hsindex.1.ht2l");
  }
  if($o_mt eq 'yes'){
    push @tools, qw(lastal lastsp mfcv samtools gcov bg2bw);
    push @tools, 'reformat' if $enriched eq 'yes' && !$single_end;
    push @files, qw(mtfaindex);
    push @problems, "lastindex: no LAST index found at $lastindex" unless -s "$lastindex.prj";
  }
  if($cn_mt eq 'yes'){
    push @tools, qw(sambamba randomBed groupBy);
    push @files, qw(gsize);
  }
  if($i_del eq 'yes'){
    push @tools, qw(sortBed clusterBed);
    push @files, qw(MT_fasta);
    push @problems, "Rscript not found in PATH" unless find_executable('Rscript');
    push @problems, "delplot.R not found in $script_dir" unless -f "$script_dir/delplot.R";
    push @problems, "tab/$tag.tab.gz not found, run with o_mt = yes first" if $o_mt eq 'no' && !-s "tab/$tag.tab.gz";
  }
  my %seen;
  for my $key (grep {!$seen{$_}++} @tools){
    my $cmd = $User_Preferences->{$key};
    if(!defined $cmd || $cmd eq ''){push @problems, "$key: missing from configuration"; next;}
    push @problems, "$key: '$cmd' not found or not executable" unless find_executable($cmd);
  }
  for my $key (@files){
    my $file = $User_Preferences->{$key};
    if(!defined $file || $file eq ''){push @problems, "$key: missing from configuration"; next;}
    push @problems, "$key: file not found or empty: $file" unless -s $file;
  }
  #A WRONG CONTIG NAME (E.G. MT VS chrM) OTHERWISE GIVES EMPTY RESULTS WITHOUT ANY ERROR
  push @problems, "refchr '$refchr' is not a contig in $faindex" if $nu_mt eq 'yes' && -s $faindex && !fai_contig_length($faindex,$refchr);
  push @problems, "refchr '$refchr' is not a contig in $mtfaindex" if $o_mt eq 'yes' && -s $mtfaindex && !fai_contig_length($mtfaindex,$refchr);
  if($cn_mt eq 'yes' && -s $gsize){
    open(my $fh,'<',$gsize) or fail(1,"Cannot read $gsize: $!");
    my @contigs = map {(split ' ')[0]} grep {/\S/} <$fh>;
    #RANDOM REGIONS ON MT WOULD COUNT MT READS AS NUCLEAR
    push @problems, "gsize: lists refchr '$refchr', it must list nuclear contigs only" if grep {$_ eq $refchr} @contigs;
    #SAMBAMBA CRASHES ON A REGION WHOSE CONTIG IS NOT IN THE BAM HEADER
    if(-s $faindex){
      open($fh,'<',$faindex) or fail(1,"Cannot read $faindex: $!");
      my %fai = map {(split /\t/)[0] => 1} <$fh>;
      my @missing = grep {!$fai{$_}} @contigs;
      push @problems, "gsize: ".scalar(@missing)." contigs not in $faindex, first: @missing[0..($#missing < 4 ? $#missing : 4)]" if @missing;
    }
  }
  fail(1,"Configuration check failed:\n  ".join("\n  ",@problems)) if @problems;
  return;
}

1;

__END__

=head1 NAME

MitoSAlt::Config - read the configuration file and check it against the enabled steps

=head1 FUNCTIONS

=over

=item read_config($file, $single_end)

Read C<key = value> lines (comments after C<#>), apply the old key names, and check that every
key is present, steps are yes/no and parameters are numbers. Returns a hash reference;
C<javamem> defaults to 100. With C<dbdir>, relative database paths are returned with it in front.

=item check_steps($config, $file)

Stop if the enabled steps cannot work together.

=item check_setup($config, single_end => ..., p1 => ..., p2 => ..., tag => ..., script_dir => ...)

Stop if FASTQ files, tools or reference files needed by the enabled steps are missing, or if
C<refchr> or C<gsize> do not match the references. All problems are reported at once.

=back

All failures raise a C<MitoSAlt::Error> with exit code 1.

=cut
