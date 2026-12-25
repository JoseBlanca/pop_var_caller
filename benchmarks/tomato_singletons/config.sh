# Shared settings of the tomato low-depth singleton measurement (rick). Source it.
# The suite's tomato CRAMs on rick hold chromosome 1 only, so chromosome 1 is what is measured.
# It is run as three parts, A, B and C (0-30 Mb, 30-60 Mb, 60 Mb to the end), each with its own psp
# files, fit and calls: the psp files of the whole chromosome at full depth are over 100 GB, more
# than the disk allowance of this measurement.
W=~/dv-gap-day/tomato-singletons
CHROM=SL4.0ch01
TREF=~/tomato25/genome/S_lycopersicum_chromosomes.4.00.fa
TCAT=~/dv-gap-day/review-behaviour/catalogs/SL4.0.repeats.parquet   # read-only, made by the earlier review
CATALOGUE=~/pop_var_caller/benchmark_results/inputs/tomato/catalogue.tsv  # sample, project, CRAM
IN=$W/inputs
THREADS=${THREADS:-8}
GEN_JOBS=${GEN_JOBS:-6}

# wait_for_load: sleeps while the one-minute load average is above 28.
wait_for_load() {
  while [ "$(awk '{print ($1 > 28)}' /proc/loadavg)" = 1 ]; do sleep 60; done
}
