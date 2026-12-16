#!/usr/bin/perl
# launch_multiqsub.pl
# Splits the input file into single-row files, then submits one qsub job per
# row so each analysis runs in parallel on the cluster.
#
# Author: Jeremy Tournayre
#
# Usage:  perl launch_multiqsub.pl [input_file]   (defaults to input.tsv)
#
# Each submitted job runs: perl launch.pl input_arg_qsub/<input_file>/<N>
# which processes exactly one row, using the same run.conf-based interface
# as a normal launch.pl call.

use strict;
use warnings;
use FindBin qw($Bin);

# The QIIME2 environment must be set in this shell.
my $conda_env_qiime2 = $ENV{'CONDA_ENV_QIIME2'};
if (!defined($conda_env_qiime2) || !length($conda_env_qiime2)) {
    die "CONDA_ENV_QIIME2 is not set in this shell. Run 'source config.sh && activate_qiime2' first.\n";
}
print "QIIME2 environment (from shell): $conda_env_qiime2\n";

my $file = "input.tsv";
if (defined($ARGV[0])) { $file = $ARGV[0]; }

open(F, $file) or die "Cannot open $file: $!";
my $header = <F>;

my $split_dir = "input_arg_qsub/" . $file;
system("mkdir -p $split_dir");

my $i = 0;
while (<F>) {
    chomp($_);
    $i++;
    open(O, ">" . $split_dir . "/" . $i) or die "Cannot write split file: $!";
    print O $header;
    print O $_ . "\n";
    close(O);

    # One job per row. launch.pl is called by its absolute path ($Bin, the
    # pipeline root) and reads CONDA_ENV_QIIME2 through config.sh.
    system("qsub $Bin/launch.pl " . $split_dir . "/" . $i);
}
close(F);