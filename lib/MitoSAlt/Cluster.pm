package MitoSAlt::Cluster;
use strict;
use warnings;
use Exporter 'import';
use MitoSAlt::Error qw(fail);
use MitoSAlt::Run qw(run);

our @EXPORT_OK = qw(get_cluster build_results print_result);

sub get_cluster{
  my $delhash = shift;
  my $tmp = shift;
  my $breakthreshold = shift;
  my $opt = shift;
  my ($sortBed,$clusterBed) = @{$opt}{qw(sortBed clusterBed)};
  my ($bps,$bpe,$bpsc,$bpec) = @{$tmp}{qw(bps bpe bps_cls bpe_cls)};
  my $clusterhash;

  run("$sortBed -i $bps|$clusterBed -s -d $breakthreshold -i stdin > $bpsc");
  run("$sortBed -i $bpe|$clusterBed -s -d $breakthreshold -i stdin > $bpec");

  open(my $bps_in,'<',$bpsc) or fail(2,"Cannot open $bpsc: $!");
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

  open(my $bpe_in,'<',$bpec) or fail(2,"Cannot open $bpec: $!");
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
  my $tmp = shift;
  my $cluster_read_count_threshold = shift;
  my $opt = shift;
  my $breakspan = $opt->{breakspan};
  my $nosplit = read_nosplit($tmp->{nosplit});
  my $clustercount;

  for my $clusterid (keys %{$clusterhash}){
    my $cluster_read_count = scalar keys %{$clusterhash->{$clusterid}};
    next if $cluster_read_count < $cluster_read_count_threshold;

    print "Check $clusterid\n";
    $clustercount->{$clusterid}->{mt} = scalar keys %{$clusterhash->{$clusterid}};
    my (%points_start,%points_end);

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

      $points_start{$breakstart} = 1;
      $points_end{$breakend} = 1;
    }
    #EACH BREAKPOINT COUNTS ITS OWN REFERENCE READS: A READ SPANNING BOTH BREAKPOINTS SUPPORTS BOTH
    my $wt1 = count_ref_reads($nosplit,\%points_start,$breakspan);
    my $wt2 = count_ref_reads($nosplit,\%points_end,$breakspan);
    $clustercount->{$clusterid}->{wt1} = $wt1 if $wt1;
    $clustercount->{$clusterid}->{wt2} = $wt2 if $wt2;
  }
  return $clustercount;
}

#NON-SPLIT READS (ALL ON refchr, SORTED BY START: print_bed) GROUPED BY START AND END, WITH THE NUMBER OF READS
sub read_nosplit{
  my $file = shift;
  my (@starts,@ends,@counts);
  my ($maxlen,$prev) = (0,0);
  my %row; #ROW OF EACH END AT THE CURRENT START
  open(my $in,'<',$file) or fail(2,"Cannot open $file: $!");
  while(my $line = <$in>){
    chomp $line;
    my (undef,$start,$end) = split(/\t/,$line);
    fail(2,"$file is not sorted by start at line $.") if $start < $prev;
    %row = () if $start > $prev;
    $prev = $start;
    if(exists $row{$end}){
      $counts[$row{$end}]++;
      next;
    }
    push @starts,$start;
    push @ends,$end;
    push @counts,1;
    $row{$end} = $#starts;
    $maxlen = $end - $start if $end - $start > $maxlen;
  }
  close($in) or fail(2,"Cannot read $file: $!");
  return {starts => \@starts, ends => \@ends, counts => \@counts, maxlen => $maxlen};
}

#READS WITH A BREAKPOINT INSIDE (ENDS INCLUDED, AS bedtools intersect FOR A ZERO-LENGTH INTERVAL)
#AND MORE THAN breakspan ON BOTH SIDES OF IT
sub count_ref_reads{
  my $nosplit = shift;
  my $points = shift;
  my $breakspan = shift;
  my ($starts,$ends,$counts) = @{$nosplit}{qw(starts ends counts)};
  my $n = @{$starts};
  my @points = sort {$a <=> $b} keys %{$points};
  #FIRST ROW THAT CAN REACH THE FIRST BREAKPOINT
  my ($i,$hi) = (0,$n);
  my $from = $points[0] - $nosplit->{maxlen};
  while($i < $hi){
    my $mid = int(($i + $hi)/2);
    if($starts->[$mid] < $from){$i = $mid + 1;}else{$hi = $mid;}
  }
  #FIRST BREAKPOINT AT OR AFTER THE READ START: MOVES FORWARD ONLY, AS THE STARTS ARE SORTED
  my $first = 0;
  my $reads = 0;
  for(; $i < $n; $i++){
    my $start = $starts->[$i];
    last if $start > $points[-1];
    $first++ while $points[$first] < $start;
    my $end = $ends->[$i];
    for(my $k = $first; $k < @points && $points[$k] <= $end; $k++){
      next unless $points[$k] - $start > $breakspan && $end - $points[$k] > $breakspan;
      $reads += $counts->[$i];
      last;
    }
  }
  return $reads;
}

sub print_result{
  my $clustercount = shift;
  my $clusterfile = shift;
  open(my $cf,'>',$clusterfile) or fail(2,"Cannot open $clusterfile: $!");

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
  return;
}

1;

__END__

=head1 NAME

MitoSAlt::Cluster - split-read breakpoints to clusters with mutant and reference read counts

=head1 FUNCTIONS

=over

=item get_cluster($delhash, $tmp, $breakthreshold, \%settings)

Cluster the breakpoint starts and ends (temporary files C<bps>, C<bpe> from C<process_hash>) with bedtools into C<bps_cls>, C<bpe_cls>; returns the reads per cluster C<clusterE<lt>startE<gt>_E<lt>endE<gt>>.
Settings: sortBed, clusterBed.

=item build_results($clusterhash, $tmp, $cluster_threshold, \%settings)

For clusters with at least C<$cluster_threshold> reads, collect breakpoints, names and piece lengths, and count the reads in one piece (temporary file C<nosplit>, from C<print_bed>) that extend more than breakspan on both sides of each breakpoint. Each line of C<nosplit> is one read; the names in it are not used.
Settings: breakspan.

=item print_result($clustercount, $clusterfile)

Write one line per cluster: ID, read names, starts, ends, piece lengths, mutant and mean reference reads, heteroplasmy.

=back

=cut
