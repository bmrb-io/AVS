#!/usr/bin/perl
#
# Writes the statistics and shift order rules that AVS (validate_assignments_31.pl) builds into itself as JSON, for
# the Rust port to embed:
#
#   tools/dump_tables.pl PERL_AVS/validate_assignments_31.pl > src/tables.json
#
# where PERL_AVS is a checkout of the main branch of this repository.
#
# The subroutines that build them (initialize_amino_acid_stats and initialize_rules, which run to the end of the
# script) are taken out of the script and run, as AVS runs them for the reports the release makes: with aromatics,
# side chains and no deuteration. Each number is written as a pair: how Perl prints it, and its value to 17 significant
# digits, which reads back as the same double.

use strict;
use warnings;
use JSON::PP;

my $script = shift @ARGV or die "usage: $0 validate_assignments_31.pl\n";
open(my $in, '<', $script) or die "can't read $script: $!\n";
my $source = do { local $/; <$in> };
close($in);

my $start = index($source, "\nsub initialize_amino_acid_stats");
die "initialize_amino_acid_stats not found in $script\n" if $start < 0;
my $subs = substr($source, $start);
{
    no strict;
    no warnings;
    eval $subs;
    die "couldn't load the subroutines: $@" if $@;
}

my ($count, $mean, $variance, $restricted_type_lists, $min, $max, $ambiguity, $invisible) =
    initialize_amino_acid_stats(1, 1, 0);
my $rules = initialize_rules();

sub number { my $value = shift; return defined $value ? ["$value", sprintf("%.17g", $value)] : undef; }

sub numbers {
    my $table = shift;
    my $out = {};
    foreach my $aa (keys %$table) {
        foreach my $atom (keys %{$$table{$aa}}) { $$out{$aa}{$atom} = number($$table{$aa}{$atom}); }
    }
    return $out;
}

my $rule_out = {};
foreach my $aa (keys %$rules) {
    $$rule_out{$aa} = [map { { shift1 => $$_{shift1}, shift2 => $$_{shift2}, consistency => number($$_{consistency}) } }
                       @{$$rules{$aa}}];
}

my $invisible_out = {};
foreach my $aa (keys %$invisible) { $$invisible_out{$aa} = [sort grep { $$invisible{$aa}{$_} } keys %{$$invisible{$aa}}]; }

print JSON::PP->new->canonical->pretty->encode({
    source => "validate_assignments_31.pl: initialize_amino_acid_stats(1, 1, 0) and initialize_rules()",
    mean_count => numbers($count),
    mean => numbers($mean),
    variance => numbers($variance),
    min => numbers($min),
    max => numbers($max),
    restricted_type_lists => $restricted_type_lists,
    invisible => $invisible_out,
    rules => $rule_out,
});
