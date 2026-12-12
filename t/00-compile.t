use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw($ROOT);

open my $fh, '<', "$ROOT/VERSION" or die $!;
chomp(my $version = <$fh>);

for my $script (qw(MitoSAlt.pl MitoSAlt_SE.pl)) {
  my $out = `'$^X' -c '$ROOT/$script' 2>&1`;
  is $? >> 8, 0, "$script compiles" or diag $out;

  $out = `'$^X' '$ROOT/$script' --version`;
  is $out, "MitoSAlt $version\n", "$script --version";
}

# every module compiles on its own
for my $module (glob "$ROOT/lib/MitoSAlt/*.pm") {
  my $out = `'$^X' -c -I'$ROOT/lib' '$module' 2>&1`;
  is $? >> 8, 0, "$module compiles" or diag $out;
}

done_testing;
