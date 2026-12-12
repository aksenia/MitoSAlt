package MitoSAlt::Error;
use strict;
use warnings;
use Exporter 'import';
use overload '""' => sub {$_[0]->{message}}, fallback => 1;

our @EXPORT_OK = qw(fail);

sub new{
  my ($class,%args) = @_;
  return bless {code => $args{code}, message => $args{message}}, $class;
}

sub code{return $_[0]->{code};}
sub message{return $_[0]->{message};}

#MODULES RAISE ERRORS, ONLY THE SCRIPT EXITS
sub fail{
  my ($code,$message) = @_;
  die __PACKAGE__->new(code => $code, message => $message);
}

1;

__END__

=head1 NAME

MitoSAlt::Error - errors raised by the modules, with the exit code the script uses

=head1 FUNCTIONS

=over

=item fail($code, $message)

Die with a C<MitoSAlt::Error>. The script turns it into C<abort($code, $message)>;
tests catch it with C<eval> and read C<< $@->code >> and C<< $@->message >>.

=back

=cut
