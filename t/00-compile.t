use strict;
use warnings;
use Test::More;
use FindBin;
use lib "$FindBin::Bin/lib";
use MitoTest qw($ROOT workdir);

open my $fh, '<', "$ROOT/VERSION" or die $!;
chomp(my $version = <$fh>);

for my $script (qw(MitoSAlt.pl MitoSAlt_SE.pl)) {
  my $out = `'$^X' -c '$ROOT/$script' 2>&1`;
  is $? >> 8, 0, "$script compiles" or diag $out;

  $out = `'$^X' '$ROOT/$script' --version`;
  is $out, "MitoSAlt $version\n", "$script --version";
}

# linked into another directory (a bin/ install), each script still finds VERSION, lib/ and MitoSAlt.pl
for my $script (qw(MitoSAlt.pl MitoSAlt_SE.pl)) {
  my $bin = workdir();
  symlink("$ROOT/$script", "$bin/$script") or die $!;
  my $out = `'$^X' '$bin/$script' --version 2>&1`;
  is $out, "MitoSAlt $version\n", "$script --version through a symlink";
}

# every module compiles on its own
for my $module (glob "$ROOT/lib/MitoSAlt/*.pm") {
  my $out = `'$^X' -c -I'$ROOT/lib' '$module' 2>&1`;
  is $? >> 8, 0, "$module compiles" or diag $out;
}

done_testing;
