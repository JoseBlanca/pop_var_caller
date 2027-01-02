//! Fit one sample of a kept autozygosity emission file and print each start's climb.
//!
//! usage: autozygosity_probe <emission file> <run samples> <sample index>

use pop_var_caller::calling::local_inbreeding::emission_file::{likelihoods_of, read_samples};
use pop_var_caller::calling::local_inbreeding::model::{
    ChromosomeSites, Clusters, GenotypeFrequencySource, fit_sample, frequency_without_sample,
};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = std::path::Path::new(&args[1]);
    let samples: usize = args[2].parse().expect("a count");
    let sample: usize = args[3].parse().expect("an index");
    let read = read_samples(path, samples, &[sample]).expect("read");
    let (headers, likelihoods) = (read.headers, read.likelihoods);
    let mut chromosomes: Vec<ChromosomeSites> = Vec::new();
    for (header, &bytes) in headers.iter().zip(&likelihoods[0]) {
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
    let source = if samples >= 5 {
        GenotypeFrequencySource::CohortFrequency
    } else {
        GenotypeFrequencySource::OwnGenotypeFrequencies
    };
    let result = fit_sample(&chromosomes, source, Clusters::Modelled);
    for (start, trace) in result.start_traces.iter().enumerate() {
        for (iteration, t) in trace.iter().enumerate() {
            println!(
                "start {start} iteration {iteration} ll {:.3} az {:.0} naz {:.0} cluster {:.0} gap {:.0} fhet {:.5}",
                t.log_likelihood,
                t.autozygous_segment_bp,
                t.non_autozygous_segment_bp,
                t.cluster_bp,
                t.cluster_gap_bp,
                t.false_heterozygote_rate
            );
        }
    }
    println!(
        "{:?} share {}",
        result.fit, result.realised_autozygous_share
    );
    let mut histogram = [0usize; 11];
    for chromosome in &result.leave_one_out_autozygous_probability {
        for &p in chromosome {
            histogram[(p * 10.0).floor().min(10.0) as usize] += 1;
        }
    }
    println!("leave-one-out P(autozygous) by tenths: {histogram:?}");
    let segments = pop_var_caller::calling::local_inbreeding::segments::SampleSegments::from_fit(
        "probe",
        &chromosomes,
        &result,
    );
    println!("segments: {}", segments.segment_count());
}
