//! Refit every sample of a kept autozygosity emission file and write its reliability measures and
//! each site's leave-one-out probability of autozygous genome, for scoring against a truth.
//!
//! usage: autozygosity_reliability <emission file> <comma-separated sample names, run order>
//!        <per-sample out.tsv> <per-site out.tsv>

use std::fmt::Write as _;
use std::io::Write;

use rayon::prelude::*;

use pop_var_caller::calling::local_inbreeding::emission_file::{likelihoods_of, read_samples};
use pop_var_caller::calling::local_inbreeding::model::{
    ChromosomeSites, Clusters, DecisionMeasures, FEWEST_SAMPLES_FOR_COHORT_FREQUENCIES,
    GenotypeFrequencySource, evidence_of_inbreeding, fit_not_inbred, fit_sample,
    frequency_without_sample, judge_sample, segment_model_parameters,
};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = std::path::Path::new(&args[1]);
    let names: Vec<&str> = args[2].split(',').collect();
    let samples = names.len();
    let source = if samples >= FEWEST_SAMPLES_FOR_COHORT_FREQUENCIES {
        GenotypeFrequencySource::CohortFrequency
    } else {
        GenotypeFrequencySource::OwnGenotypeFrequencies
    };
    let indices: Vec<usize> = (0..samples).collect();
    let read = read_samples(path, samples, &indices).expect("read");
    let (headers, likelihoods) = (read.headers, read.likelihoods);
    let mut per_sample = std::fs::File::create(&args[3]).expect("per-sample file");
    let mut per_site =
        std::io::BufWriter::new(std::fs::File::create(&args[4]).expect("per-site file"));
    writeln!(
        per_sample,
        "sample\tsites\tdecided_share\texpected_switches_per_mb\tlikelihood_gain_per_site\tsites_per_mb\tautozygous_share\tcluster_share\tevidence_of_inbreeding\toutcome"
    )
    .expect("write");
    writeln!(
        per_site,
        "sample\tcontig\tposition\tautozygous_probability\tcoefficient"
    )
    .expect("write");
    let fitted: Vec<(String, String)> = names
        .par_iter()
        .enumerate()
        .map(|(slot, name)| {
            let mut sample_line = String::new();
            let mut site_lines = String::new();
            let mut chromosomes: Vec<ChromosomeSites> = Vec::new();
            for (header, &bytes) in headers.iter().zip(&likelihoods[slot]) {
                if bytes == [0, 0, 0] {
                    continue;
                }
                if chromosomes
                    .last()
                    .is_none_or(|last| last.contig != header.contig)
                {
                    chromosomes.push(ChromosomeSites {
                        contig: header.contig,
                        ..ChromosomeSites::default()
                    });
                }
                let c = chromosomes.last_mut().expect("pushed");
                if c.positions
                    .last()
                    .is_some_and(|&last| last >= header.position)
                {
                    continue;
                }
                let l = likelihoods_of(bytes);
                c.positions.push(header.position);
                c.frequencies.push(frequency_without_sample(
                    f64::from(header.alternative_frequency),
                    f64::from(header.samples_scored),
                    l,
                ));
                c.likelihoods.push(l);
            }
            let result = fit_sample(&chromosomes, source, Clusters::Modelled);
            let not_inbred = fit_not_inbred(&chromosomes, source);
            let sites: usize = chromosomes.iter().map(ChromosomeSites::len).sum();
            let gain = (result.log_likelihood_over_all_sites - not_inbred.log_likelihood)
                / sites.max(1) as f64;
            let evidence = evidence_of_inbreeding(
                result.log_likelihood_over_all_sites,
                segment_model_parameters(Clusters::Modelled, source),
                &not_inbred,
                sites,
            );
            writeln!(
                sample_line,
                "{name}\t{sites}\t{:.4}\t{:.4}\t{:.6}\t{:.1}\t{:.4}\t{:.4}\t{:.2}\t{}",
                result.decided_share,
                result.expected_switches_per_mb,
                gain,
                result.sites_per_mb,
                result.realised_autozygous_share,
                result.realised_cluster_share,
                evidence,
                judge_sample(&DecisionMeasures {
                    evidence_of_inbreeding: evidence,
                    sites,
                    expected_switches_per_mb: result.expected_switches_per_mb,
                    decided_share: result.decided_share,
                    source,
                })
                .word()
            )
            .expect("write");
            for (chromosome, probabilities) in chromosomes
                .iter()
                .zip(&result.leave_one_out_autozygous_probability)
            {
                for (&position, &p) in chromosome.positions.iter().zip(probabilities) {
                    writeln!(
                        site_lines,
                        "{name}\t{}\t{position}\t{p:.5}\t{:.5}",
                        chromosome.contig,
                        result.fit.coefficient_at(p)
                    )
                    .expect("write");
                }
            }
            (sample_line, site_lines)
        })
        .collect();
    for (sample_line, site_lines) in fitted {
        per_sample.write_all(sample_line.as_bytes()).expect("write");
        per_site.write_all(site_lines.as_bytes()).expect("write");
    }
}
