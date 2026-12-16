#!/usr/bin/perl
# db/launch_multiqsub.pl
# Splits db/input.tsv into one single-row file per classifier target, then
# submits one qsub job per target so each classifier build runs in parallel.
#
# Author: Jeremy Tournayre
#
# Activate the QIIME2 environment to build under before running this script:
#   source ../config.sh
#   activate_qiime2
#   perl launch_multiqsub.pl input.tsv
#
# CONDA_ENV_QIIME2 is passed to every job with `qsub -v`, so all jobs build
# under the same QIIME2 version.
#
# Usage:  perl launch_multiqsub.pl [input_file]   (defaults to input.tsv)
#
# Each submitted job runs: perl launch_db.pl input_arg_qsub/<input_file>/<N>
# which builds exactly one classifier, using the same run.conf-based
# interface as a normal launch_db.pl call.

use strict;
use warnings;

# The QIIME2 environment must be set in this shell.
my $conda_env_qiime2 = $ENV{'CONDA_ENV_QIIME2'};
if (!defined($conda_env_qiime2) || !length($conda_env_qiime2)) {
    die "CONDA_ENV_QIIME2 is not set in this shell. Run 'source ../config.sh && activate_qiime2' first.\n";
}
print "Submitting all jobs with QIIME2 environment: $conda_env_qiime2\n";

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

    # One job per DB target.
    system("qsub -v CONDA_ENV_QIIME2=$conda_env_qiime2 launch_db.pl " . $split_dir . "/" . $i);
}
close(F);