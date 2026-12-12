#!/usr/bin/env perl
#SINGLE-END ENTRY POINT KEPT FOR EXISTING COMMANDS: RUNS MitoSAlt.pl --single-end
use strict;
use warnings;
use FindBin qw($RealBin);

exec($^X,"$RealBin/MitoSAlt.pl",'--single-end',@ARGV) or die "Cannot run $RealBin/MitoSAlt.pl: $!\n";
