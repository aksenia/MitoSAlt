package MitoSAlt::Events;
use strict;
use warnings;
use Exporter 'import';
use List::Util qw(max min);
use POSIX qw(ceil floor);
use MitoSAlt::Error qw(fail);

our @EXPORT_OK = qw(read_mt_fasta call_events write_tsv write_events touches_ori repeat_seq r_num);

sub read_mt_fasta{
  my $file = shift;
  my ($records,$seq) = (0,'');

  open(my $fa,'<',$file) or fail(2,"Cannot open $file: $!");
  while(my $line = <$fa>){
    $line =~ s/\r?\n\z//;
    if($line =~ /^>/){
      $records++;
    }
    else{
      $seq .= uc $line;
    }
  }
  close($fa) or fail(2,"Cannot read $file: $!");
  fail(2,"$file holds $records sequences, MT_fasta must hold one") unless $records == 1;
  fail(2,"$file holds no sequence") unless length $seq;
  return $seq;
}

sub call_events{
  my $clusterfile = shift;
  my $breakpointfile = shift;
  my $seq = shift;
  my $opt = shift;
  my (%cluster,%clusters_of);
  #R TYPES EACH COLUMN AS A WHOLE: AN ALL-INTEGER COLUMN IS WRITTEN AS IS, ANY FRACTION MAKES IT DOUBLE
  my %integer = (alt => 1, ref => 1);

  open(my $cf,'<',$clusterfile) or fail(2,"Cannot open $clusterfile: $!");
  while(my $line = <$cf>){
    chomp $line;
    my ($id,$reads,$starts,$ends,undef,undef,$alt,$ref,$perc) = split(/\t/,$line);
    my @s = sort {$a <=> $b} split(/,/,$starts);
    my @e = sort {$a <=> $b} split(/,/,$ends);
    $cluster{$id} = {alt => $alt, ref => $ref, perc => $perc, start => median(@s), end => median(@e),
                     start_range => [$s[0],$s[-1]], end_range => [$e[0],$e[-1]]};
    push @{$clusters_of{$_}}, $id for split(/,/,$reads);
    $integer{alt} &&= $alt =~ /^-?\d+$/;
    $integer{ref} &&= $ref =~ /^-?\d+$/;
  }
  close($cf) or fail(2,"Cannot read $clusterfile: $!");
  return [] unless %cluster;
  foreach my $c (values %cluster){
    $c->{$_} = $integer{$_} ? 0 + $c->{$_} : r_num($c->{$_}) for qw(alt ref);
  }

  #D-LOOP VALUES OF EACH CLUSTER'S READS: ONE EVENT PER VALUE
  my %dloops;
  open(my $bf,'<',$breakpointfile) or fail(2,"Cannot open $breakpointfile: $!");
  while(my $line = <$bf>){
    chomp $line;
    my ($read,$dloop) = (split(/\t/,$line))[1,9];
    $dloops{$_}{$dloop} = 1 foreach @{$clusters_of{$read} || []};
  }
  close($bf) or fail(2,"Cannot read $breakpointfile: $!");

  #EVERY CLUSTER READ IS WRITTEN TO THE BREAKPOINT FILE, SO A LOST CLUSTER MEANS INCONSISTENT INPUT, NOT A NEGATIVE RESULT
  my $lost = grep {!$dloops{$_}} keys %cluster;
  fail(2,"$lost of ".scalar(keys %cluster)." clusters in $clusterfile have no reads in $breakpointfile") if $lost;

  my @events;
  foreach my $id (sort keys %cluster){
    my $c = $cluster{$id};
    next unless $c->{perc} >= $opt->{hplimit};
    push @events, map {event($id,$c,$_ eq 'yes',$seq,$opt)} sort keys %{$dloops{$id}};
  }
  return \@events;
}

sub event{
  my $id = shift;
  my $c = shift;
  my $dloop = shift;
  my $seq = shift;
  my $opt = shift;
  my $mlength = length $seq;
  my ($ds,$de) = @{$c}{qw(start end)};
  my $delsize = $dloop ? $mlength - $de + $ds : $de - $ds;
  #OriH TAKES THE BREAKPOINTS AS THEY ARE, OriL SWAPS THEM FOR A D-LOOP EVENT
  my $dup = touches_ori(@{$opt}{qw(orihs orihe)},$ds,$de) || touches_ori(@{$opt}{qw(orils orile)},$dloop ? ($de,$ds) : ($ds,$de));
  my ($start,$end,$start_range,$end_range) = $dloop ? ($de,$ds,@{$c}{qw(end_range start_range)}) : ($ds,$de,@{$c}{qw(start_range end_range)});
  my ($fstart,$fend,$fsize) = $dup ? ($end + 1,$start,$mlength - $delsize) : ($start + 1,$end,$delsize);
  $fstart = 1 if $fstart == $mlength + 1;
  my ($seq1,$seq2,$repeat) = repeat_seq($seq,$fstart - 1,$fend,$opt->{flank});

  #start_median, end_median, perc, dloop: FOR THE PLOT, WHICH DRAWS BREAKPOINTS BEFORE THE D-LOOP SWAP
  return {cluster => $id, alt => $c->{alt}, ref => $c->{ref}, heteroplasmy => sprintf("%.4f",$c->{perc}),
          start_median => r_num($ds), end_median => r_num($de), perc => $c->{perc}, dloop => $dloop ? 'yes' : 'no',
          start_range => join(' - ',map {r_num($_)} @$start_range), end_range => join(' - ',map {r_num($_)} @$end_range),
          size => r_num($delsize), type => $dup ? 'dup' : 'del',
          final_start => r_num($fstart), final_end => r_num($fend), final_size => r_num($fsize),
          seq1 => $seq1, seq2 => $seq2, seq => $repeat};
}

sub median{
  my @x = @_;
  my $mid = int(@x / 2);
  return @x % 2 ? $x[$mid] : ($x[$mid - 1] + $x[$mid]) / 2;
}

sub touches_ori{
  my ($rs,$re,$ds,$de) = @_;
  #REGION ACROSS POSITION 0: ANY BREAKPOINT IN IT, OR AN EVENT ACROSS 0
  return $ds >= $rs || $ds <= $re || $de >= $rs || $de <= $re || $de < $ds if $re < $rs;
  return 1 if ($ds >= $rs && $ds <= $re) || ($de >= $rs && $de <= $re);
  return $ds <= $rs && $de >= $re if $de > $ds;
  return $de < $ds && ($de >= $re || $ds <= $rs);
}

sub repeat_seq{
  my $seq = shift;
  my $s = shift;
  my $e = shift;
  my $nb = shift;
  my $width = 2 * $nb + 1;
  my @flanks = map {r_substr($seq,$_ - $nb,$_).'*'.r_substr($seq,$_ + 1,$_ + $nb)} $s,$e;
  my ($wa,$wb) = map {r_substr($seq,$_ - $nb,$_ + $nb)} $s,$e;
  return (@flanks,'NA') if length($wa) < $width || length($wb) < $width;

  #N COUNTS AS A ONLY IN THE SEARCH, NOT IN THE FLANKS
  tr/N/A/ foreach $wa,$wb;
  #LONGEST FIRST; A PIECE OF THE START WINDOW OVER ITS CENTRE THAT ALSO SITS OVER THE CENTRE OF THE END WINDOW
  foreach my $size (reverse 2 .. 14){
    my $from = max(1,ceil($nb - $size + 1));
    foreach my $posa ($from .. floor(min($nb + 2,$width - $size + 1))){
      my $piece = substr($wa,$posa - 1,$size);
      my $hit = index($wb,$piece,$from - 1);
      return (@flanks,$piece) if $hit >= 0 && $hit + 1 <= $nb + 2;
    }
  }
  return (@flanks,'NA');
}

sub r_substr{
  my $seq = shift;
  my $from = max(int(shift),1);
  my $to = min(int(shift),length $seq);
  return $to < $from ? '' : substr($seq,$from - 1,$to - $from + 1);
}

sub r_num{
  my $x = shift;
  return '0' if $x == 0;
  my ($mantissa,$exp) = sprintf("%.14e",$x) =~ /^-?(\d\.\d+)e([-+]\d+)$/;
  (my $digits = $mantissa) =~ tr/.//d;
  $digits =~ s/0+$//;
  my $nsig = length $digits;
  my $neg = $x < 0 ? 1 : 0;
  my $right = max(0,$nsig - $exp - 1);
  my $fixed = $neg + ($exp >= 0 ? $exp + 1 : 1) + ($right ? $right + 1 : 0);
  my $sci = $neg + ($nsig > 1 ? $nsig + 1 : 1) + (abs($exp) >= 100 ? 5 : 4);
  return $fixed <= $sci ? sprintf("%.${right}f",$x) : sprintf("%.".($nsig - 1)."e",$x);
}

sub write_tsv{
  my $events = shift;
  my $tsvfile = shift;
  my $sample = shift;

  open(my $out,'>',$tsvfile) or fail(2,"Cannot open $tsvfile: $!");
  print {$out} join("\t",qw(sample cluster.id alt.reads ref.reads heteroplasmy del.start.range del.end.range del.size final.event final.start final.end final.size seq1 seq2 seq)),"\n";
  foreach my $ev (@$events){
    print {$out} join("\t",$sample,@{$ev}{qw(cluster alt ref heteroplasmy start_range end_range size type final_start final_end final_size seq1 seq2 seq)}),"\n";
  }
  close($out) or fail(2,"Cannot write $tsvfile: $!");
  return;
}

sub write_events{
  my $events = shift;
  my $eventsfile = shift;

  open(my $out,'>',$eventsfile) or fail(2,"Cannot open $eventsfile: $!");
  print {$out} join("\t",qw(cluster.id del.start.median del.end.median heteroplasmy dloop del.size final.event)),"\n";
  foreach my $ev (@$events){
    print {$out} join("\t",@{$ev}{qw(cluster start_median end_median perc dloop size type)}),"\n";
  }
  close($out) or fail(2,"Cannot write $eventsfile: $!");
  return;
}

1;

__END__

=head1 NAME

MitoSAlt::Events - events from breakpoint clusters: size, deletion or duplication, final coordinates, flanking repeat

=head1 FUNCTIONS

=over

=item read_mt_fasta($file)

The one sequence of the MT FASTA, upper case; its length is the genome length used for D-loop events.

=item call_events($clusterfile, $breakpointfile, $seq, \%settings)

One event per cluster and D-loop value with heteroplasmy at least C<hplimit>, in byte order of cluster ID and D-loop value; values formatted as in the TSV.
Settings: orihs, orihe, orils, orile, hplimit, flank.

=item write_tsv($events, $tsvfile, $sample)

Write the events table; header only when there are no events.

=item write_events($events, $eventsfile)

Write what delplot.R draws: breakpoint medians before the D-loop swap, heteroplasmy as in the cluster file, D-loop, size and event type; header only when there are no events.

=item touches_ori($region_start, $region_end, $start, $end)

True if the event touches the origin region (region and event may cross position 0); such events are reported as duplications.

=item repeat_seq($seq, $start, $end, $flank)

Flanks of both breakpoints (C<left*right>) and the longest repeat (14 to 2 bases) over both, or NA.

=item r_num($x)

A number as R writes it: 15 significant digits, fixed or scientific, whichever is shorter (same as R for |x| >= 1e-8).

=back

=cut
