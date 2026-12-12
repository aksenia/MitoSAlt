package MitoSAlt::Cluster;
use strict;
use warnings;
use Exporter 'import';
use MitoSAlt::Error qw(fail);
use MitoSAlt::Run qw(run);

our @EXPORT_OK = qw(get_cluster build_results print_result);

sub get_cluster{
  my $delhash = shift;
  my $breakthreshold = shift;
  my $tag = shift;
  my $opt = shift;
  my ($sortBed,$clusterBed) = @{$opt}{qw(sortBed clusterBed)};
  my $bps = "tmp_".$tag."_bps.bed";
  my $bpe = "tmp_".$tag."_bpe.bed";
  my $bpsc = "tmp_".$tag."_bps.cls";
  my $bpec = "tmp_".$tag."_bpe.cls";
  my $clusterhash;

  run("$sortBed -i $bps|$clusterBed -s -d $breakthreshold -i stdin > $bpsc");
  run("$sortBed -i $bpe|$clusterBed -s -d $breakthreshold -i stdin > $bpec");

  open(my $bps_in,"<$bpsc") or fail(2,"Cannot open $bpsc: $!");
  my @bps=<$bps_in>;
  my $bps_hash;
  foreach my $line(@bps){
    chomp $line;
    my @fields=split(/\t/,$line);
    my $readid=$fields[3];
    my $clusterid=$fields[6];
    $bps_hash->{$readid} = $clusterid;
  }
  close($bps_in) or fail(2,"Cannot read $bpsc: $!");

  open(my $bpe_in,"<$bpec") or fail(2,"Cannot open $bpec: $!");
  my @bpe=<$bpe_in>;
  my $bpe_hash;
  foreach my $line(@bpe){
    chomp $line;
    my @fields=split(/\t/,$line);
    my $readid=$fields[3];
    my $clusterid=$fields[6];
    $bpe_hash->{$readid} = $clusterid;
  }
  close($bpe_in) or fail(2,"Cannot read $bpec: $!");
 
  for my $readid(keys %{$delhash}){
    next unless exists $bps_hash->{$readid};
    next unless exists $bpe_hash->{$readid};
    my $clusterids = $bps_hash->{$readid};
    my $clusteride = $bpe_hash->{$readid};
    my $clusterid="cluster".$clusterids."_".$clusteride;
    $clusterhash->{$clusterid}->{$readid} = $delhash->{$readid};
  }
  return $clusterhash;
}

sub build_results{
  my $clusterhash = shift;
  my $nosplitbed_file = shift;
  my $refchr = shift;
  my $cluster_read_count_threshold = shift;
  my $tag = shift;
  my $opt = shift;
  my ($intersectBed,$breakspan) = @{$opt}{qw(intersectBed breakspan)};
  my $clustercount;  

  for my $clusterid (keys %{$clusterhash}){
    my $cluster_read_count = scalar keys %{$clusterhash->{$clusterid}}; 
    next if $cluster_read_count < $cluster_read_count_threshold; 

    print "Check $clusterid\n";
    #EACH BREAKPOINT COUNTS ITS OWN REFERENCE READS: A READ SPANNING BOTH BREAKPOINTS SUPPORTS BOTH
    my ($clustercheckS,$clustercheckE);
    $clustercount->{$clusterid}->{mt} = scalar keys %{$clusterhash->{$clusterid}};    

    my $splitbed_fileS = "tmp_".$tag.".split.start.bed";
    my $splitbed_fileE = "tmp_".$tag.".split.end.bed";

    open(my $sbeds,">$splitbed_fileS") or fail(2,"Cannot open $splitbed_fileS: $!");
    open(my $sbede,">$splitbed_fileE") or fail(2,"Cannot open $splitbed_fileE: $!");

    for my $readid (keys %{$clusterhash->{$clusterid}}){
      my $breakstart = $clusterhash->{$clusterid}->{$readid}->{breakstart};
      my $breakend = $clusterhash->{$clusterid}->{$readid}->{breakend};
      my $lenstart = $clusterhash->{$clusterid}->{$readid}->{lenstart};
      my $lenend = $clusterhash->{$clusterid}->{$readid}->{lenend};

      push(@{$clustercount->{$clusterid}->{starts}},$breakstart);
      push(@{$clustercount->{$clusterid}->{ends}},$breakend);
      push(@{$clustercount->{$clusterid}->{names}},$readid);
      push(@{$clustercount->{$clusterid}->{lenstarts}},$lenstart);
      push(@{$clustercount->{$clusterid}->{lenends}},$lenend);

      print $sbeds "$refchr\t$breakstart\t$breakstart\n";
      print $sbede "$refchr\t$breakend\t$breakend\n";
    }
    close($sbeds) or fail(2,"Cannot write $splitbed_fileS: $!");
    close($sbede) or fail(2,"Cannot write $splitbed_fileE: $!");

    run("sort -u -k2,2n -k3 $splitbed_fileS -o $splitbed_fileS");
    run("sort -u -k2,2n -k3 $splitbed_fileE -o $splitbed_fileE");

    my $intersectbed_fileS = "tmp_".$tag.".intersect.start.bed";
    my $intersectbed_fileE = "tmp_".$tag.".intersect.end.bed";


    run("$intersectBed -wo -sorted -a $nosplitbed_file -b $splitbed_fileS > $intersectbed_fileS");
    open(my $is,"<$intersectbed_fileS") or fail(2,"Cannot open $intersectbed_fileS: $!");
    while(<$is>){
      my $line = $_;
      chomp($line);
      my @crd = split(/\t/,$line);
      my $start = $crd[1];
      my $end = $crd[2];
      my $name = $crd[3];
      my $breakstart = $crd[5];
      next if exists $clustercheckS->{$name};
      my $diffstart = $breakstart - $start;
      my $diffend = $end - $breakstart;
      next if $diffstart <= $breakspan || $diffend <= $breakspan;
      $clustercount->{$clusterid}->{wt1}++;
      $clustercheckS->{$name}++;
    }
    close($is) or fail(2,"Cannot read $intersectbed_fileS: $!");
    unlink $splitbed_fileS,$intersectbed_fileS;

    run("$intersectBed -wo -sorted -a $nosplitbed_file -b $splitbed_fileE > $intersectbed_fileE");
    open(my $ie,"<$intersectbed_fileE") or fail(2,"Cannot open $intersectbed_fileE: $!");
    while(<$ie>){
      my $line = $_;
      chomp($line);
      my @crd = split(/\t/,$line);
      my $start = $crd[1];
      my $end = $crd[2];
      my $name = $crd[3];
      my $breakend = $crd[5];
      next if exists $clustercheckE->{$name};
      my $diffstart = $breakend - $start;
      my $diffend = $end - $breakend;
      next if $diffstart <= $breakspan || $diffend <= $breakspan;
      $clustercount->{$clusterid}->{wt2}++;
      $clustercheckE->{$name}++;
    }
    close($ie) or fail(2,"Cannot read $intersectbed_fileE: $!");
    unlink $splitbed_fileE,$intersectbed_fileE;
  }
  return $clustercount;
}

sub print_result{
  my $clustercount = shift;
  my $clusterfile = shift;
  open(my $cf,">$clusterfile") or fail(2,"Cannot open $clusterfile: $!");

  for my $clusterid(keys %{$clustercount}){
    my $names = $clustercount->{$clusterid}->{names};
    my $starts = $clustercount->{$clusterid}->{starts};
    my $ends = $clustercount->{$clusterid}->{ends};
    my $lenstarts = $clustercount->{$clusterid}->{lenstarts};
    my $lenends = $clustercount->{$clusterid}->{lenends};
    my $mt = $clustercount->{$clusterid}->{mt};
    my $wt1 = 0;
    $wt1 = $clustercount->{$clusterid}->{wt1} if exists $clustercount->{$clusterid}->{wt1};
    my $wt2 = 0;
    $wt2 = $clustercount->{$clusterid}->{wt2} if exists $clustercount->{$clusterid}->{wt2};
    my $sum_wt = $wt1 + $wt2;
    my $mean_wt = sprintf "%.0f",$sum_wt/2;

    my $names_print = join("\,",@$names);
    my $starts_print = join("\,",@$starts);
    my $ends_print = join("\,",@$ends);

    #if fragments overlap, then lenstart and and lenend are committed to NA
    my $lenstarts_print = "NA";
    my $lenends_print = "NA";
    if(defined(@$lenstarts[0])){$lenstarts_print = join("\,",@$lenstarts);}
    if(defined(@$lenends[0])){$lenends_print = join("\,",@$lenends);}

    my $perc_hp = $mt*100/($mt+$mean_wt);

    print $cf "$clusterid\t$names_print\t$starts_print\t$ends_print\t$lenstarts_print\t$lenends_print\t$mt\t$mean_wt\t$perc_hp\n";
  }
  close($cf) or fail(2,"Cannot write $clusterfile: $!");
}

1;

__END__

=head1 NAME

MitoSAlt::Cluster - split-read breakpoints to clusters with mutant and reference read counts

=head1 FUNCTIONS

=over

=item get_cluster($delhash, $breakthreshold, $tag, \%settings)

Cluster the breakpoint starts and ends (C<tmp_E<lt>tagE<gt>_bps.bed>, C<_bpe.bed>) with bedtools; returns the reads per cluster C<clusterE<lt>startE<gt>_E<lt>endE<gt>>.
Settings: sortBed, clusterBed.

=item build_results($clusterhash, $nosplit_bed, $refchr, $cluster_threshold, $tag, \%settings)

For clusters with at least C<$cluster_threshold> reads, collect breakpoints, names and piece lengths, and count the reads in one piece (C<$nosplit_bed>, from C<print_bed>) that extend more than breakspan on both sides of each breakpoint.
Settings: intersectBed, breakspan.

=item print_result($clustercount, $clusterfile)

Write one line per cluster: ID, read names, starts, ends, piece lengths, mutant and mean reference reads, heteroplasmy.

=back

=cut
