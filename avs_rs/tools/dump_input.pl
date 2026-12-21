#!/usr/bin/perl
#
# Writes what the Perl AVS reads from an entry (BMRB31Parsing's read_bmrb_file) as JSON, to check that
# python/avs_rs/input.py reads the same:
#
#   tools/dump_input.pl AVS_DIR bmr15000_3.str
#
# AVS_DIR is the directory of validate_assignments_31.pl and BMRB31Parsing.pm. Entities are keyed as the reader files
# them, and residues as each entity's rlist does.

use strict;
use warnings;
no warnings 'uninitialized';
use JSON::PP;

my $avs_dir = shift @ARGV or die "usage: $0 AVS_DIR file.str\n";
my $file = shift @ARGV or die "usage: $0 AVS_DIR file.str\n";
unshift @INC, $avs_dir;
require BMRB31Parsing;

my $bmrb = BMRB31Parsing::read_bmrb_file($file);
my $out = {};
foreach my $key (keys %{$$bmrb{entity_list}}) {
    my $entity = $$bmrb{entity_list}{$key};
    my $rlist = {};
    foreach my $name (keys %{$$entity{rlist} || {}}) {
        my $residue = $$entity{rlist}{$name};
        my $shifts;
        if (exists $$residue{shifts}) {
            $shifts = {};
            foreach my $atom (keys %{$$residue{shifts}}) { $$shifts{$atom} = $$residue{shifts}{$atom}{list} || []; }
        }
        $$rlist{$name} = { name => $$residue{name}, aa => $$residue{aa}, index => $$residue{index}, shifts => $shifts };
    }
    $$out{$key} = { entity_id => $$entity{entity_id}, polymer_class => $$entity{polymer_class},
                    sequence => $$entity{sequence}, name_array => $$entity{name_array}, rlist => $rlist };
}
print JSON::PP->new->canonical->encode($out), "\n";
