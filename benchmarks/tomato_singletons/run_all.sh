#!/bin/bash
# The three parts of chromosome 1, one after the other. Part A keeps the psp files of principled
# at 3 reads a position, for --explain-loci; parts B and C run their low-depth arms first, so
# that those files can be deleted before the full-depth arms need the space.
S=$(dirname "$0")
$S/run_part.sh A principled.3x || exit 1
export ARMS="main.3x main.10x principled.3x principled.10x main.full principled.full"
$S/run_part.sh B || exit 1
$S/run_part.sh C || exit 1
