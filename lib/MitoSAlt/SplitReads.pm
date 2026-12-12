package MitoSAlt::SplitReads;
use strict;
use warnings;
use Exporter 'import';
use List::Util qw(min max);
use MitoSAlt::Error qw(fail);
use MitoSAlt::Run qw(run capture summary_set);

our @EXPORT_OK = qw(check_paired build_hash remove_duplicates print_bed process_hash process_hash1
                    paired_support get_frag_distance get_split_distance generate_bed generate_bed1);

sub check_paired{
  my $path = shift;
  #PAIRED (/1, /2) OR UNPAIRED READ NAMES ARE DETECTED FROM THE FIRST ALIGNMENT ROW; AWK READS TO THE END SO PIPEFAIL SEES NO SIGPIPE FROM ZCAT
  my $line = capture("zcat $path|awk '!/^#/ && NF && !n++'");
  fail(3,"No alignments in $path") unless $line =~ /\S/;
  chomp($line);
  my @elements = split(/\t/, $line);
  fail(2,"Cannot detect paired or unpaired read names: the first alignment row of $path has ".scalar(@elements)." columns, expected at least 12") if @elements < 12;
  return $elements[6]=~m/\/.$/ ? 1 : 0;
}

sub build_hash{
  my $file = shift;
  my $check_paired = shift;
  my $score_threshold = shift;
  my $mismap_threshold = shift;

  open(my $in, "gunzip -c $file |") or fail(2,"Cannot read $file: $!");
  my $hash;
  my $check_hash;
  while(<$in>){
    my $line = $_;
    chomp($line);
    next if $line=~m/^\#/;

    my @elements = split(" ",$line);
    my $score = $elements[0];
    my $chr = $elements[1];

    my $start = $elements[2];
    my $length = $elements[3];
    my $end = $start + $length;

    my $read_start = $elements[7];
    my $id;
    my $mate = 1;

    if($check_paired==0){
      $id = $elements[6];
      if($id=~m/\_.$/){
        $mate = $id;
        $mate =~s/.*\_(.)$/$1/;
        $id =~s/\_.$//;
      }
    }
    elsif($check_paired == 1){
      my @name = split(/\//,$elements[6]);       $id = $name[0];
      $mate = $name[1];  
    }

    my $strand = $elements[9];
    my $mismap = $elements[12];
    $mismap=~s/.*\=//;
    $mate = 2 if $mate > 1;
    #SAME ALIGNMENT TWICE FOR ONE MATE; THE OTHER MATE MAY ALIGN AT THE SAME PLACE
    next if exists $check_hash->{$id}->{"$mate:$start:$length"};
    $check_hash->{$id}->{"$mate:$start:$length"}++;
    #print "$id\t$mate\t$start\t$end\t$strand\t$len\t$score\t$eval\n"; 

    #FILTER BY SCORE AND MISMAP PROBABILITY
    next if $score < $score_threshold;
    next if $mismap > $mismap_threshold;
    
    push(@{$hash->{$id}->{$mate}->{starts}},$start);
    push(@{$hash->{$id}->{$mate}->{ends}},$end);
    push(@{$hash->{$id}->{$mate}->{rstarts}},$read_start);
    push(@{$hash->{$id}->{$mate}->{strands}},$strand);
    push(@{$hash->{$id}->{$mate}->{scores}},$score);
    push(@{$hash->{$id}->{$mate}->{mismap}},$mismap);
    push(@{$hash->{$id}->{$mate}->{lengths}},$length);
  }
  undef $check_hash;
  close($in) or fail(2,"Failed to read $file");
  return $hash;
}

sub remove_duplicates{
  my $hash = shift;
  my $check_duplicates;

  for my $id (keys %{$hash}){
    my $starts1='NULL';
    my $ends1='NULL';
    my $lengths1='NULL';
    my $starts2='NULL';
    my $ends2='NULL';
    my $lengths2='NULL';
    my $count1 = 0;
    my $count2 = 0;

    if(exists $hash->{$id}->{1}){
      $starts1 = join("",@{$hash->{$id}->{1}->{starts}});
      $ends1 = join("",@{$hash->{$id}->{1}->{ends}});
      $lengths1 = join("",@{$hash->{$id}->{1}->{lengths}});
      $count1 = @{$hash->{$id}->{1}->{starts}};

    }
    if(exists $hash->{$id}->{2}){
      $starts2 = join("",@{$hash->{$id}->{2}->{starts}});
      $ends2 = join("",@{$hash->{$id}->{2}->{ends}});
      $lengths2 = join("",@{$hash->{$id}->{2}->{lengths}});
      $count2 = @{$hash->{$id}->{2}->{starts}};
    }

    my $signature1 = $starts1.":".$ends1.":".$lengths1;
    my $signature2 = $starts2.":".$ends2.":".$lengths2;

    my @signatures = ($signature1,$signature2);
    @signatures = sort @signatures;
    my $signature = join("",@signatures);    


    if(exists $check_duplicates->{$signature} && $count1>0 && $count2>0){
      delete $hash->{$id};
    }
    else{
      $check_duplicates->{$signature}++;
    }
  }
}

#PRINT NON-SPLIT BED
sub print_bed{
  my $hash = shift;
  my $tag = shift;
  my $refchr = shift;
  my $filename  = "tmp_".$tag."_nosplit.bed";
  open(my $abed,">$filename") or fail(2,"Cannot open $filename: $!");
  for my $id (keys %{$hash}){
     #print $id."\n";
 
    for my $read(keys %{$hash->{$id}}){
      my $name = $id."_".$read;

      #CHECK IF READ IS SPLIT ALIGNED
      my $count = @{$hash->{$id}->{$read}->{starts}};
      next if $count > 1;
      my $start = @{$hash->{$id}->{$read}->{starts}}[0];    
      my $end = @{$hash->{$id}->{$read}->{ends}}[0];
      print $abed "$refchr\t$start\t$end\t$name\n"; 
    }        
  }
  close($abed) or fail(2,"Cannot write $filename: $!");
  run("sort -k2,2n $filename -o $filename");
  return $filename;
}

sub process_hash{
  my $hash = shift;
  my $bedfile = shift;
  my $breakpointfile = shift;
  my $bps = shift;
  my $bpe = shift;
  my $opt = shift;
  my ($msize,$refchr,$dloop1,$dloop2,$split_length,$deletion_threshold_min,$deletion_threshold_max,$paired_distance,$split_distance_threshold) =
    @{$opt}{qw(msize refchr dloop1 dloop2 split_length deletion_threshold_min deletion_threshold_max paired_distance split_distance_threshold)};
  my %out;
  my $delhash=&process_hash1($hash,$bedfile,$breakpointfile,$bps,$bpe,$opt,\%out);

  for my $id (keys %{$hash}){
    #print $id."\n";
    for my $read(keys %{$hash->{$id}}){
      #CHECK IF READ IS SPLIT ALIGNED
      my $name = $id."_".$read;
      my $count = @{$hash->{$id}->{$read}->{starts}};
      next unless $count == 2;
      #next unless $name eq 'C1LUFACXX130228:4:1312:19820:41898_1';
      #CHECK IF THE SPLIT READ FRAGMENTS ARE ABOVE LENGTH THRESHOLD
      my $min_len = min @{$hash->{$id}->{$read}->{lengths}};
      next unless $min_len >= $split_length;

      #GET DISTANCE BETWEEN THE FRAGMENTS AND THE BREAKPOINTS
      my @read_starts = @{$hash->{$id}->{$read}->{starts}};    
      my @read_ends = @{$hash->{$id}->{$read}->{ends}};
      my @read_strands = @{$hash->{$id}->{$read}->{strands}};
      my @read_lengths = @{$hash->{$id}->{$read}->{lengths}};
      my @read_local_starts = @{$hash->{$id}->{$read}->{rstarts}};

      #LOOK FOR SPLIT READS WHICH MAP INVERSELY SPANNING THE D'LOOP
      my $read_check = 'no';
      if($read_starts[0]<$read_starts[1] && $read_local_starts[0]>$read_local_starts[1]){$read_check = 'yes';}
      elsif($read_starts[0]>$read_starts[1] && $read_local_starts[0]<$read_local_starts[1]){$read_check = 'yes';}
      elsif($read_starts[0]<=$read_starts[1] && $read_local_starts[0]<$read_local_starts[1] && $read_starts[1]<$read_ends[0] ){$read_check = 'yes';}
      elsif($read_starts[0]>=$read_starts[1] && $read_local_starts[0]>$read_local_starts[1] && $read_ends[1]>$read_starts[0] ){$read_check = 'yes';}
      
      #CHECK IF THE SPLIT READ FRAGMENTS SPAN THE DLOOP
      my $min_start = min @{$hash->{$id}->{$read}->{starts}};    
      my $max_end = max @{$hash->{$id}->{$read}->{ends}};
      next if $min_start <= $dloop1 && $max_end >= $dloop2;   

      my ($size,$start,$end) = &get_frag_distance(\@read_starts,\@read_ends,$read_check,$msize);
      next if $size < $deletion_threshold_min;
      next if $size > $deletion_threshold_max;
      next if $read_strands[0] ne $read_strands[1];#SPLIT READS IN OPPOSITE STRANDS MAY INDICATE INVERSION
      #print "$name\t$start\t$end\t$size\n";

      $start = 1 if $start == 0;
      $end = 1 if $end == 0;   

      #CHECK IF PAIRED READ EXISTS AND ITS ALIGNMENT POSITION SUPPORTS THE SPLIT READ
      my $pair;
      $pair = 1 if $read == 2;
      $pair = 2 if $read == 1;
      my $paired_support = 'no';
      my $distance_paired_support = &paired_support($hash,$id,$read,$pair);
      $paired_support = 'yes' if $distance_paired_support <= $paired_distance;

      #LOOK FOR SPLIT READS WITH LARGE UNMAPPED AREA
      my ($split_distance) = &get_split_distance(\@read_local_starts,\@read_lengths);
      next if $split_distance > $split_distance_threshold;

      #PRINT SPLIT READ IN BED FORMAT
      my @read_scores = @{$hash->{$id}->{$read}->{scores}};
      my @len = &generate_bed($id,$read,\@read_starts,\@read_ends,\@read_lengths,\@read_scores,$read_strands[0],$refchr,$msize,$out{bed});

      my $readid = $id."_".$read;
      my $clusterid = "cluster_".$count;
      $delhash->{$readid}->{breakstart}=$len[2];
      $delhash->{$readid}->{breakend}=$len[3];
      $delhash->{$readid}->{breaksize}=$len[4];
      $delhash->{$readid}->{readcheck}=$read_check;
      $delhash->{$readid}->{lenstart}=$len[0];
      $delhash->{$readid}->{lenend}=$len[1];
      
      $start = $len[2];
      $end = $len[3];
      $size = $len[4];

      print {$out{bp}} "$refchr\t$name\t$size\t$start\t$end\t$read_lengths[0]\t$read_lengths[1]\t$paired_support\t$distance_paired_support\t$read_check\n";
      print {$out{bps}} "$refchr\t$start\t$start\t$name\t0\t+\n" if $read_check eq 'no';
      print {$out{bps}} "$refchr\t$start\t$start\t$name\t0\t-\n" if $read_check eq 'yes';
      print {$out{bpe}} "$refchr\t$end\t$end\t$name\t0\t+\n" if $read_check eq 'no';
      print {$out{bpe}} "$refchr\t$end\t$end\t$name\t0\t-\n" if $read_check eq 'yes';
    }
  }
  close($out{bp}) or fail(2,"Cannot write $breakpointfile: $!");
  close($out{bed}) or fail(2,"Cannot write $bedfile: $!");
  close($out{bps}) or fail(2,"Cannot write $bps: $!");
  close($out{bpe}) or fail(2,"Cannot write $bpe: $!");
  return $delhash;
}

sub process_hash1{
  my $hash = shift;
  my $bedfile = shift;
  my $breakpointfile = shift;
  my $bps = shift;
  my $bpe = shift;
  my $opt = shift;
  my $out = shift;
  my ($msize,$refchr,$split_length,$deletion_threshold_min,$deletion_threshold_max,$paired_distance,$split_distance_threshold) =
    @{$opt}{qw(msize refchr split_length deletion_threshold_min deletion_threshold_max paired_distance split_distance_threshold)};

  my $delhash;
  my $skipped = 0;
 
  open($out->{bp},">$breakpointfile") or fail(2,"Cannot open $breakpointfile: $!");
  open($out->{bed},">$bedfile") or fail(2,"Cannot open $bedfile: $!");
  open($out->{bps},">$bps") or fail(2,"Cannot open $bps: $!");
  open($out->{bpe},">$bpe") or fail(2,"Cannot open $bpe: $!");

  for my $id (keys %{$hash}){
    #print $id."\n";
    for my $read(keys %{$hash->{$id}}){
      #CHECK IF READ IS SPLIT ALIGNED
      my $name = $id."_".$read;
      my $count = @{$hash->{$id}->{$read}->{starts}};
      next unless $count == 3;

      #GET DISTANCE BETWEEN THE FRAGMENTS AND THE BREAKPOINTS
      my @read_starts = @{$hash->{$id}->{$read}->{starts}};    
      my @read_ends = @{$hash->{$id}->{$read}->{ends}};
      my @read_strands = @{$hash->{$id}->{$read}->{strands}};
      my @read_lengths = @{$hash->{$id}->{$read}->{lengths}};
      my @read_scores = @{$hash->{$id}->{$read}->{scores}};
      my @read_local_starts = @{$hash->{$id}->{$read}->{rstarts}};


      my %strands=map {$_ => 1} @read_strands;
      my $count_read_strands = keys(%strands);
      next unless $count_read_strands == 1;

      my $as=join(';',@read_starts);my $ae=join(';',@read_ends);my $asr=join(';',@read_strands);my $als=join(';',@read_local_starts);
      my @pos = (1000,1000,1000,1000);
      #CHECK FOR FALSE SPLITS AT ORIGIN WITH A REAL DELETION
      $pos[0] = 0 if grep {$_ == 0} @read_starts;
      $pos[1] = $msize if grep {$_ == $msize} @read_starts;
      $pos[2] = 0 if grep {$_ == 0} @read_ends;
      $pos[3] = $msize if grep {$_ == $msize} @read_ends;

      #print "$name\t$as\t$ae\t$asr\t$als\t$pos[0]\t$pos[1]\t$pos[2]\t$pos[3]\n";
      if(($pos[0] != 1000||$pos[1] != 1000)&&($pos[2] != 1000||$pos[3] != 1000)){
        my $sort_hash;
        for(my $i=0;$i<3;$i++){
          $sort_hash->{$read_local_starts[$i]}->{start}=$read_starts[$i];
          $sort_hash->{$read_local_starts[$i]}->{end}=$read_ends[$i];
          $sort_hash->{$read_local_starts[$i]}->{strand}=$read_strands[$i];
          $sort_hash->{$read_local_starts[$i]}->{length}=$read_lengths[$i];
          $sort_hash->{$read_local_starts[$i]}->{score}=$read_scores[$i];
        }
        my $order_count=1;
        foreach my $local_start (sort { $a <=> $b } keys %{$sort_hash}){
          my $start_check=$sort_hash->{$local_start}->{start};
          my $end_check=$sort_hash->{$local_start}->{end};
          my $pos_check='no';
          $pos_check='yes' unless($start_check==0||$start_check==$msize||$end_check==0||$end_check==$msize);
          if($pos_check eq 'yes'){last;}
          $order_count++;
        }

        #THE TWO PIECES AT POSITION 1 MUST BE NEXT TO EACH OTHER IN THE READ TO BE JOINED INTO ONE
        if($order_count != 1 && $order_count != 3){$skipped++; next;}
        my $delete_count = $order_count==1 ? 3 : 1;
        $order_count=1;
        foreach my $local_start (sort { $a <=> $b } keys %{$sort_hash}){
          delete $sort_hash->{$local_start} if($order_count==$delete_count);
          $order_count++;
        }
        my @read_startsN;
        my @read_endsN;
        my @read_strandsN;
        my @read_local_startsN;
        my @read_scoresN;
        my @read_lengthsN;
        foreach my $local_start (sort { $a <=> $b } keys %{$sort_hash}){
          my $start =   $sort_hash->{$local_start}->{start};
          my $end =   $sort_hash->{$local_start}->{end};
          my $score =   $sort_hash->{$local_start}->{score};
          my $length =   $sort_hash->{$local_start}->{length};
          my $strand =   $sort_hash->{$local_start}->{strand};
          push @read_startsN,$start;
          push @read_endsN,$end;
          push @read_local_startsN,$local_start;
          push @read_strandsN,$strand;
          push @read_scoresN,$score;
          push @read_lengthsN,$length;
        }

        #CHECK IF THE SPLIT READ FRAGMENTS ARE ABOVE LENGTH THRESHOLD
        my $min_len = min @read_lengthsN;
        next unless $min_len >= $split_length;
  

        #LOOK FOR SPLIT READS WHICH MAP INVERSELY SPANNING THE D'LOOP
        my $read_check = 'no';
        if($read_startsN[0]<$read_startsN[1] && $read_local_startsN[0]>$read_local_startsN[1]){$read_check = 'yes';}
        elsif($read_startsN[0]>$read_startsN[1] && $read_local_startsN[0]<$read_local_startsN[1]){$read_check = 'yes';}
        my ($size,$start,$end) = &get_frag_distance(\@read_startsN,\@read_endsN,$read_check,$msize);
        next if $size < $deletion_threshold_min;
        next if $size > $deletion_threshold_max;

        #CHECK IF PAIRED READ EXISTS AND ITS ALIGNMENT POSITION SUPPORTS THE SPLIT READ
        my $pair;
        $pair = 1 if $read == 2;
        $pair = 2 if $read == 1;
        my $paired_support = 'no';
        my $distance_paired_support = &paired_support($hash,$id,$read,$pair);
        $paired_support = 'yes' if $distance_paired_support <= $paired_distance;

        $start = 1 if $start == 0;
        $end = 1 if $end == 0;   

        #LOOK FOR SPLIT READS WITH LARGE UNMAPPED AREA
        my ($split_distance) = &get_split_distance(\@read_local_startsN,\@read_lengthsN);
        next if $split_distance > $split_distance_threshold;

        #PRINT SPLIT READ IN BED FORMAT
        my @len = &generate_bed1($id,$read,\@read_startsN,\@read_endsN,\@read_lengthsN,\@read_scoresN,$read_strandsN[0],$refchr,$out->{bed});
        my $readid = $id."_".$read;
        my $clusterid = "cluster_".$count;
        $delhash->{$readid}->{breakstart}=$start;
        $delhash->{$readid}->{breakend}=$end;
        $delhash->{$readid}->{breaksize}=$size;
        $delhash->{$readid}->{readcheck}=$read_check;
        $delhash->{$readid}->{lenstart}=$len[0];
        $delhash->{$readid}->{lenend}=$len[1];
        
        #$start = $len[2];
        #$end = $len[3];
        #$size = $len[4];

        print {$out->{bp}} "$refchr\t$name\t$size\t$start\t$end\t$read_lengthsN[0]\t$read_lengthsN[1]\t$paired_support\t$distance_paired_support\t$read_check\n";
        print {$out->{bps}} "$refchr\t$start\t$start\t$name\t0\t+\n" if $read_check eq 'no';
        print {$out->{bps}} "$refchr\t$start\t$start\t$name\t0\t-\n" if $read_check eq 'yes';
        print {$out->{bpe}} "$refchr\t$end\t$end\t$name\t0\t+\n" if $read_check eq 'no';
        print {$out->{bpe}} "$refchr\t$end\t$end\t$name\t0\t-\n" if $read_check eq 'yes';

      }
    }
  }
  summary_set(three_piece_reads_skipped => $skipped);
  print scalar(localtime).": $skipped reads aligned in three pieces skipped: their two pieces at position 1 are not next to each other in the read\n" if $skipped;
  return $delhash;
}

#CHECK IF THE PAIR OF A SPLIT READ LIES WITHIN A GIVEN THRESHOLD DISTANCE TO A FRAGMENT OF THE SPLIT READ
sub paired_support{
   my $hash = shift;
   my $id = shift;
   my $read = shift;
   my $pair = shift;
   my $distance = 1000;

   if(exists $hash->{$id}->{$pair}){
     my $distance1 = 0;
     my $distance2=0;

     my @read_starts = @{$hash->{$id}->{$read}->{starts}};    
     my @read_ends = @{$hash->{$id}->{$read}->{ends}};
    
     my $pair_start = @{$hash->{$id}->{$pair}->{starts}}[0];    
     my $pair_end = @{$hash->{$id}->{$pair}->{ends}}[0];

     $distance1 = $read_starts[0] - $pair_end if $read_starts[0] > $pair_end;
     $distance1 = $pair_start - $read_ends[0] if $pair_start > $read_ends[0];

     $distance2 = $read_starts[1] - $pair_end if $read_starts[1] > $pair_end;
     $distance2 = $pair_start - $read_ends[1] if $pair_start > $read_ends[1];
     $distance = min ($distance1,$distance2);
   }
   return $distance;
}

#GET THE SIZE OF PUTATIVE DELETION AND THE BREAKPOINTS
sub get_frag_distance{
  my $starts = shift;
  my $ends = shift;
  my $read_check = shift;
  my $msize = shift;
  my @res;

  my $frag1_start = @{$starts}[0];
  my $frag2_start = @{$starts}[1];

  my $frag1_end = @{$ends}[0];
  my $frag2_end = @{$ends}[1];
  
  if($read_check eq 'no'){
    if($frag1_start > $frag2_end){
      my $size = $frag1_start - $frag2_end; 
      @res = ($size,$frag2_end,$frag1_start);
    }
    elsif($frag2_start > $frag1_end){
      my $size = $frag2_start - $frag1_end;
      @res = ($size,$frag1_end,$frag2_start);
    }
    elsif($frag1_start < $frag2_start && $frag2_end <= $frag1_end){
      my $size = $msize - $frag2_end + $frag1_start;
      @res = ($size,$frag1_start,$frag2_end);
    }
    elsif($frag2_start < $frag1_start && $frag1_end <= $frag2_end){
      my $size = $msize - $frag1_end + $frag2_start;
      @res = ($size,$frag2_start,$frag1_end);
    }
    elsif($frag1_start <= $frag2_start && $frag1_end <= $frag2_end){
      my $size = $msize - $frag2_start + $frag1_end ;
      @res = ($size,$frag1_end,$frag2_start);
    }
    elsif($frag2_start <= $frag1_start && $frag2_end <= $frag1_end){
      my $size = $msize - $frag1_end + $frag2_start ;
      @res = ($size,$frag2_start,$frag1_end);
    }
  }

  if($read_check eq 'yes'){
    if($frag1_start > $frag2_end){
      my $size = ($msize -$frag1_end) + $frag2_start; 
      @res = ($size,$frag2_start,$frag1_end);
    }
    elsif($frag2_start > $frag1_end){
      my $size = ($msize-$frag2_end) + $frag1_start;
      @res = ($size,$frag1_start,$frag2_end);
    }
    elsif($frag1_start <= $frag2_start && $frag1_end <= $frag2_end){
      my $size = $msize - $frag2_start + $frag1_end ;
      @res = ($size,$frag1_end,$frag2_start);
    }
    elsif($frag2_start <= $frag1_start && $frag2_end <= $frag1_end){
      my $size = $msize - $frag1_end + $frag2_start ;
      @res = ($size,$frag2_start,$frag1_end);
    }
    elsif($frag1_start < $frag2_start && $frag2_end <= $frag1_end){
      my $size = $msize - $frag2_end + $frag1_start;
      @res = ($size,$frag1_start,$frag2_end);
    }
    elsif($frag2_start < $frag1_start && $frag1_end <= $frag2_end){
      my $size = $msize - $frag1_end + $frag2_start;
      @res = ($size,$frag2_start,$frag1_end);
    }
  }
  return @res;
}

#GET THE DISTANCE BETWEEN SPLIT READS
sub get_split_distance{
  my $starts = shift;
  my $lengths = shift;
  my @res;

  my $local1_start = @{$starts}[0];
  my $local2_start = @{$starts}[1];

  my $local1_length = @{$lengths}[0];
  my $local2_length = @{$lengths}[1];
  
  if($local1_start>$local2_start){
    my $distance = $local1_start - $local2_start - $local2_length;
    @res = ($distance);
  }
  if($local2_start>$local1_start){
    my $distance = $local2_start - $local1_start - $local1_length;
    @res = ($distance);
  }  
  return @res;
}

#GENERATE A BED FILE FOR THE SPLIT READS FOR IGV VISUALIZATION
sub generate_bed{
  my $id = shift;
  my $read = shift;
  my $starts = shift;
  my $ends = shift;
  my $lengths = shift;
  my $scores = shift;
  my $strand = shift;
  my $refchr = shift;
  my $msize = shift;
  my $bed = shift;
  my ($size,$bstart,$bend);
  my @len;

  my $start;
  my $end;

  my $frag1_start = @{$starts}[0];
  my $frag2_start = @{$starts}[1];

  my $frag1_end = @{$ends}[0];
  my $frag2_end = @{$ends}[1];

  my $frag1_length = @{$lengths}[0];
  my $frag2_length = @{$lengths}[1];

  my $frag1_score = @{$scores}[0];
  my $frag2_score = @{$scores}[1];
  my $score = int(($frag1_score+$frag2_score)/2);

  if($frag1_start > $frag2_end && $strand eq '-'){
    $start = $frag2_start;
    $end = $frag1_end;
    $bstart = $frag2_end;
    $bend = $frag1_start;
    $size = $frag1_start - $frag2_end;
    my $block_start=$frag1_start-$start;
    $start = 1 if $start == 0;$end = 1 if $end == 0;$bstart = 1 if $bstart == 0;$bend = 1 if $bend == 0;
    print $bed "$refchr\t$start\t$end\t$id\_$read\t$score\t$strand\t$start\t$end\t0\t2\t$frag2_length\,$frag1_length\t0\,$block_start\n";  
    @len = ($frag2_length,$frag1_length,$bstart,$bend,$size);
  }
  elsif($frag1_start > $frag2_end && $strand eq '+'){
    $start = $frag2_start;
    $end = $frag1_end;
    $bstart = $frag2_start;
    $bend = $frag1_end;
    $size = 1 + $msize- $frag1_end + $frag2_start;
    my $block_start=$frag1_start-$start;
    $start = 1 if $start == 0;$end = 1 if $end == 0;$bstart = 1 if $bstart == 0;$bend = 1 if $bend == 0;
    print $bed "$refchr\t$start\t$end\t$id\_$read\t$score\t$strand\t$start\t$end\t0\t2\t$frag2_length\,$frag1_length\t0\,$block_start\n"; 
    @len = ($frag1_length,$frag2_length,$bstart,$bend,$size);
  }
  elsif($frag2_start > $frag1_end && $strand eq '+'){
    $start = $frag1_start;
    $end = $frag2_end; 
    $bstart = $frag1_end;
    $bend = $frag2_start;
    $size = $frag2_start - $frag1_end;
    my $block_start=$frag2_start-$start;
    $start = 1 if $start == 0;$end = 1 if $end == 0;$bstart = 1 if $bstart == 0;$bend = 1 if $bend == 0;
    print $bed "$refchr\t$start\t$end\t$id\_$read\t$score\t$strand\t$start\t$end\t0\t2\t$frag1_length\,$frag2_length\t0\,$block_start\n";  
    @len = ($frag1_length,$frag2_length,$bstart,$bend,$size);
  }
  elsif($frag2_start > $frag1_end && $strand eq '-'){
    $start = $frag1_start;
    $end = $frag2_end; 
    $bstart = $frag1_start;
    $bend = $frag2_end;
    $size = 1 + $msize - $frag2_end + $frag1_start;
    my $block_start=$frag2_start-$start;
    $start = 1 if $start == 0;$end = 1 if $end == 0;$bstart = 1 if $bstart == 0;$bend = 1 if $bend == 0;
    print $bed "$refchr\t$start\t$end\t$id\_$read\t$score\t$strand\t$start\t$end\t0\t2\t$frag1_length\,$frag2_length\t0\,$block_start\n";  
    @len = ($frag2_length,$frag1_length,$bstart,$bend,$size);
  }
  elsif($frag2_start < $frag1_end && $strand eq '+'){
    $start = $frag1_start;
    $end = $frag2_end; 
    $bstart = $frag2_start;
    $bend = $frag1_end; 
    $size = $msize - $frag1_end + $frag2_start;
    my $block_start=$frag1_end-$start;
    $start = 1 if $start == 0;$end = 1 if $end == 0;$bstart = 1 if $bstart == 0;$bend = 1 if $bend == 0;
    print $bed "$refchr\t$start\t$end\t$id\_$read\t$score\t$strand\t$start\t$end\t0\t2\t$frag1_length\,$frag2_length\t0\,$block_start\n";  
    @len = ($frag2_length,$frag1_length,$bstart,$bend,$size);
  }  
  elsif($frag1_start < $frag2_end && $strand eq '-'){
    $start = $frag2_start;
    $end = $frag1_end; 
    $bstart = $frag1_start;
    $bend = $frag2_end; 
    $size = $msize - $frag2_end + $frag1_start;
    my $block_start=$frag2_end-$start;
    $start = 1 if $start == 0;$end = 1 if $end == 0;$bstart = 1 if $bstart == 0;$bend = 1 if $bend == 0;
    print $bed "$refchr\t$start\t$end\t$id\_$read\t$score\t$strand\t$start\t$end\t0\t2\t$frag1_length\,$frag2_length\t0\,$block_start\n";  
    @len = ($frag2_length,$frag1_length,$bstart,$bend,$size);
  }  

  return @len;
}

#GENERATE A BED FILE FOR THE SPLIT READS FOR IGV VISUALIZATION (reads which split twice, once due to deletion/duplication and once due to genome circularity)
sub generate_bed1{
  my $id = shift;
  my $read = shift;
  my $starts = shift;
  my $ends = shift;
  my $lengths = shift;
  my $scores = shift;
  my $strand = shift;
  my $refchr = shift;
  my $bed = shift;
  my @len;

  my $start;
  my $end;

  my $frag1_start = @{$starts}[0];
  my $frag2_start = @{$starts}[1];

  my $frag1_end = @{$ends}[0];
  my $frag2_end = @{$ends}[1];

  my $frag1_length = @{$lengths}[0];
  my $frag2_length = @{$lengths}[1];

  my $frag1_score = @{$scores}[0];
  my $frag2_score = @{$scores}[1];
  my $score = int(($frag1_score+$frag2_score)/2);

  if($frag1_start > $frag2_end){
    $start = $frag2_start;
    $end = $frag1_end;
    my $block_start=$frag1_start-$start;
    print $bed "$refchr\t$start\t$end\t$id\_$read\t$score\t$strand\t$start\t$end\t0\t2\t$frag2_length\,$frag1_length\t0\,$block_start\n";  
    @len = ($frag2_length,$frag1_length);
  }
  elsif($frag2_start > $frag1_end){
    $start = $frag1_start;
    $end = $frag2_end; 
    my $block_start=$frag2_start-$start;
    print $bed "$refchr\t$start\t$end\t$id\_$read\t$score\t$strand\t$start\t$end\t0\t2\t$frag1_length\,$frag2_length\t0\,$block_start\n";  
    @len = ($frag1_length,$frag2_length);
  }
  return @len;
}

1;

__END__

=head1 NAME

MitoSAlt::SplitReads - split reads from the LAST tab file to breakpoints

=head1 FUNCTIONS

=over

=item check_paired($tab_gz)

1 if read names end in C</1>, C</2> (from the first alignment row), else 0.

=item build_hash($tab_gz, $paired, $score_threshold, $mismap_threshold)

Alignments per read and mate that pass the score and mismap thresholds; the same alignment twice for one mate is kept once.

=item remove_duplicates($hash)

Remove pairs whose alignments of both mates repeat those of another pair.

=item print_bed($hash, $tag, $refchr)

Write the reads aligned in one piece to C<tmp_E<lt>tagE<gt>_nosplit.bed>, sorted by start; returns the file name.

=item process_hash($hash, $bedfile, $breakpointfile, $bps_bed, $bpe_bed, \%settings), process_hash1(...)

Write the breakpoints of reads in two pieces (C<process_hash>) and in three pieces with two halves at position 1 (C<process_hash1>) to the breakpoint, BED and breakpoint start/end files (C<$bps_bed>, C<$bpe_bed>, input of C<get_cluster>); returns the breakpoints per read.
Settings: msize, refchr, dloop1, dloop2, split_length, deletion_threshold_min, deletion_threshold_max, paired_distance, split_distance_threshold.

=item get_frag_distance(\@starts, \@ends, $read_check, $msize), get_split_distance(\@read_starts, \@lengths), paired_support($hash, $id, $read, $pair)

Event size and breakpoints of two pieces; unaligned bases between the pieces in the read; distance of the mate to the pieces (1000 without a mate).

=item generate_bed(...), generate_bed1(...)

Write the BED line of a split read and return the piece lengths (and for C<generate_bed> the breakpoints and size).

=back

=cut
