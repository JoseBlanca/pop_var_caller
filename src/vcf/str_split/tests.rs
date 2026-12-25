use super::*;

/// Run lines through the step and collect what it writes.
fn run(lines: &[&str], may_phase: bool) -> Vec<String> {
    let mut step = StrSplit::new(may_phase);
    let mut out: Vec<String> = Vec::new();
    let mut write = |line: &[u8]| -> Result<(), ()> {
        out.push(String::from_utf8(line.to_vec()).expect("utf-8"));
        Ok(())
    };
    for line in lines {
        step.push(line.as_bytes(), &mut write)
            .expect("no write error");
    }
    step.finish(&mut write).expect("no write error");
    out
}

fn field(line: &str, index: usize) -> &str {
    line.split('\t').nth(index).expect("field")
}

/// One sample's value at `key`.
fn sample<'a>(line: &'a str, key: &str) -> &'a str {
    let keys: Vec<&str> = field(line, 8).split(':').collect();
    let at = keys.iter().position(|k| *k == key).expect("key in FORMAT");
    field(line, 9).split(':').nth(at).expect("value")
}

fn info<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    info_value(field(line, 7), key)
}

/// A window over `ACG TTTT GCA` at 100 (repeat 103..=106): a homozygous flank SNP `G>A` at 102
/// on both alleles, one of which also carries a fifth T.
const SNP_AND_INSERTION: &str = "chr1\t100\t.\tACGTTTTGCA\tACATTTTGCA,ACATTTTTGCA\t253.2\tPASS\t\
AF=0.5,0.5;AC=1,1;AN=2;DP=28;MQALT=70.00,70.00;MQDIFF=.,.;STR;RU=T;PERIOD=1;REPSTART=103;REPEND=106\t\
GT:GQ:DP:AD:PL:GP:REPCNB\t1/2:28:28:0,6,4:100,80,60,50,0,40:0,0,0.002,0,0.998,0:4,5";

#[test]
fn a_flank_snp_and_a_repeat_change_become_two_trimmed_records() {
    let out = run(&[SNP_AND_INSERTION], false);
    assert_eq!(out.len(), 2, "{out:#?}");
    let (snp, repeat) = (&out[0], &out[1]);
    assert_eq!(
        (field(snp, 1), field(snp, 3), field(snp, 4)),
        ("102", "G", "A")
    );
    assert_eq!(sample(snp, "GT"), "1/1");
    assert_eq!(sample(snp, "PL"), "100,50,0");
    assert_eq!(sample(snp, "AD"), "0,10");
    assert!(info(snp, "STR").is_none() && !field(snp, 7).contains("STR"));
    assert!(!field(snp, 8).contains("REPCN"));
    // The repeat: T>TT at the repeat's first base, the copy numbers kept, as REPCN.
    assert_eq!(
        (field(repeat, 1), field(repeat, 3), field(repeat, 4)),
        ("103", "T", "TT")
    );
    assert_eq!(sample(repeat, "GT"), "0/1");
    assert_eq!(sample(repeat, "PL"), "60,0,40");
    assert_eq!(sample(repeat, "GP"), "0.002,0.998,0");
    assert_eq!(sample(repeat, "AD"), "6,4");
    assert_eq!(sample(repeat, "REPCN"), "4,5");
    assert_eq!(sample(repeat, "GQ"), "28");
    assert_eq!(info(repeat, "REPSTART"), Some("103"));
    assert_eq!(
        (info(repeat, "AC"), info(repeat, "AN")),
        (Some("1"), Some("2"))
    );
    // The repeat's quality is its own: P(no carrier) = 0.002, about Phred 27, under the window's.
    let quality: f64 = field(repeat, 5).parse().expect("QUAL");
    assert!((26.0..28.0).contains(&quality), "{quality}");
    // The SNP's reference posterior rounds to 0 in the file, so its likelihood bounds it: PL 100.
    assert_eq!(field(snp, 5), "100.0");
}

/// The window of [`SNP_AND_INSERTION`] with a third allele, the reference flank with a fifth T.
/// The sample's posterior row is the one pvc wrote on three tomato accessions at
/// SL4.0ch01:2888758 (2026-12-24): each entry rounded to three decimals, the row summing to
/// 1.001. Every genotype with any weight is homozygous for the flank SNP.
const ROUNDED_ROW_OVER_ONE: &str = "chr1\t100\t.\tACGTTTTGCA\tACATTTTGCA,ACATTTTTGCA,ACATTTTTTGCA\t\
253.2\tPASS\tAF=0.3,0.3,0.4;AC=0,0,2;AN=2;DP=8;MQALT=70.00,70.00,70.00;MQDIFF=.,.,.;STR;RU=T;PERIOD=1;\
REPSTART=103;REPEND=106\tGT:GQ:DP:AD:PL:GP:REPCNB\t\
3/3:3:8:0,0,0,1:42,42,42,42,42,42,6,6,6,0:0,0,0.001,0,0.001,0.001,0,0.224,0.303,0.471:6,6";

#[test]
fn a_posterior_summed_from_a_rounded_row_is_never_above_one() {
    let out = run(&[ROUNDED_ROW_OVER_ONE], false);
    let snp = out
        .iter()
        .find(|line| field(line, 1) == "102")
        .expect("the flank SNP's record");
    assert_eq!(sample(snp, "GT"), "1/1");
    assert_eq!(sample(snp, "GP"), "0,0,1");
    for line in &out {
        for value in sample(line, "GP").split(',') {
            let probability: f64 = value.parse().expect("a number");
            assert!((0.0..=1.0).contains(&probability), "{value} in {line}");
        }
    }
}

/// The window of [`SNP_AND_INSERTION`], homozygous for its first alternative, as pvc called
/// SRS3394557 at SL4.0ch01:2849481 on 16 tomato accessions at 3 reads a position: five reads, a
/// posterior of 0.9995 for the genotype, which the line writes as `1`, and `GQ` 33.
const POSTERIOR_ROUNDED_TO_ONE: &str = "chr1\t100\t.\tACGTTTTGCA\tACATTTTGCA,ACATTTTTGCA\t130.0\tPASS\t\
AF=0.9,0.1;AC=2,0;AN=2;DP=6;MQALT=60.00,60.00;MQDIFF=.,.;STR;RU=T;PERIOD=1;REPSTART=103;REPEND=106\t\
GT:GQ:DP:AD:PL:GP:REPCNB\t1/1:33:6:0,5,0:130,18,0,129,18,128:0,0,1,0,0,0:4,4";

#[test]
fn a_sum_that_rounds_to_one_does_not_make_a_genotype_certain() {
    let out = run(&[POSTERIOR_ROUNDED_TO_ONE], false);
    assert!(!out.is_empty());
    for line in &out {
        assert_eq!(sample(line, "GQ"), "33", "the window's own quality: {line}");
    }
    // Where the window is less sure than Phred 30, a sum that rounds to one is written as 30:
    // the row of `a_posterior_summed_from_a_rounded_row_is_never_above_one`, window `GQ` 3.
    let out = run(&[ROUNDED_ROW_OVER_ONE], false);
    let snp = out
        .iter()
        .find(|line| field(line, 1) == "102")
        .expect("the flank SNP's record");
    assert_eq!(sample(snp, "GQ"), "30");
}

#[test]
fn a_heterozygous_flank_snp_and_repeat_change_on_one_haplotype_are_phased() {
    // Two flank SNPs (101 C>T on the left, 108 C>G on the right) and an insertion, all on allele 1.
    let line = "chr1\t100\t.\tACGTTTTGCA\tATGTTTTTGGA\t300.0\tPASS\t\
AF=0.5;AC=1;AN=2;DP=30;STR;RU=T;PERIOD=1;REPSTART=103;REPEND=106\t\
GT:GQ:DP:AD:PL:GP:REPCNB\t0/1:99:30:15,15:300,0,300:0,1,0:4,5";
    let out = run(&[line], true);
    let places: Vec<(&str, &str, &str)> = out
        .iter()
        .map(|line| (field(line, 1), field(line, 3), field(line, 4)))
        .collect();
    assert_eq!(
        places,
        vec![("101", "C", "T"), ("103", "T", "TT"), ("108", "C", "G")]
    );
    for line in &out {
        assert_eq!(sample(line, "GT"), "0|1", "{line}");
        assert_eq!(sample(line, "PS"), "101", "{line}");
    }
}

#[test]
fn a_multi_allelic_window_gives_multi_allelic_records() {
    // Allele 1: flank 102 G>A and +1 T; allele 2: flank 102 G>C and -1 T; sample 1/2.
    let line = "chr1\t100\t.\tACGTTTTGCA\tACATTTTTGCA,ACCTTTGCA\t200.0\tPASS\t\
AF=0.5,0.5;AC=1,1;AN=2;DP=20;STR;RU=T;PERIOD=1;REPSTART=103;REPEND=106\t\
GT:GQ:DP:AD:PL:GP:REPCNB\t1/2:50:20:0,10,10:200,150,100,150,0,100:0,0,0,0,1,0:5,3";
    let out = run(&[line], true);
    assert_eq!(out.len(), 2, "{out:#?}");
    let (snp, repeat) = (&out[0], &out[1]);
    assert_eq!((field(snp, 3), field(snp, 4)), ("G", "A,C"));
    assert_eq!(sample(snp, "GT"), "1|2");
    assert_eq!(field(repeat, 4).split(',').count(), 2);
    assert_eq!(sample(repeat, "GT"), "1|2");
    assert_eq!(sample(repeat, "REPCN"), "5,3");
    assert_eq!(sample(snp, "PS"), sample(repeat, "PS"));
}

#[test]
fn a_window_with_a_flank_indel_stays_one_record_trimmed() {
    let line = "chr1\t100\t.\tACGTTTTGCA\tACTTTTTGCA\t80.0\tPASS\t\
AF=0.5;AC=1;AN=2;DP=20;STR;RU=T;PERIOD=1;REPSTART=103;REPEND=106;_PVC_WUNCLEAN=ACTTTTTGCA\t\
GT:GQ:DP:AD:PL:GP:REPCNB\t0/1:50:20:10,10:80,0,80:0,1,0:4,5";
    let out = run(&[line], false);
    assert_eq!(out.len(), 1);
    assert_eq!(
        (field(&out[0], 1), field(&out[0], 3), field(&out[0], 4)),
        ("102", "G", "T")
    );
    assert!(!out[0].contains("_PVC_"));
    assert_eq!(sample(&out[0], "GT"), "0/1");
    assert_eq!(sample(&out[0], "REPCN"), "4,5");
}

#[test]
fn an_already_phased_window_passes_its_phase_set_on() {
    let line = "chr1\t100\t.\tACGTTTTGCA\tACATTTTTGCA\t200.0\tPASS\t\
AF=0.5;AC=1;AN=2;DP=20;STR;RU=T;PERIOD=1;REPSTART=103;REPEND=106\t\
GT:GQ:DP:AD:PL:GP:REPCNB:PS\t1|0:50:20:10,10:200,0,200:0,1,0:5,4:77";
    let out = run(&[line], true);
    assert_eq!(out.len(), 2);
    for line in &out {
        assert_eq!(sample(line, "GT"), "1|0", "{line}");
        assert_eq!(sample(line, "PS"), "77", "{line}");
    }
    assert_eq!(sample(&out[1], "REPCN"), "5,4");
}

#[test]
fn without_a_declared_phase_set_nothing_is_phased() {
    let out = run(&[SNP_AND_INSERTION], false);
    assert!(out.iter().all(|line| !field(line, 8).contains("PS")));
}

#[test]
fn tag_mode_writes_the_tagged_repeat_and_the_flank_record_judged_on_its_own_reads() {
    let window = SNP_AND_INSERTION.replace("\tPASS\t", "\thiddenDup\t");
    let flank = "chr1\t102\t.\tG\tA\t240.0\tPASS\tAF=1;AC=2;AN=2;DP=28;_PVC_FLANKREC\t\
GT:GQ:DP:AD:PL:GP\t1/1:99:28:0,15:240,60,0:0,0,1";
    let out = run(&[&window, flank], true);
    assert_eq!(out.len(), 2, "{out:#?}");
    assert_eq!((field(&out[0], 1), field(&out[0], 6)), ("102", "PASS"));
    assert_eq!(sample(&out[0], "AD"), "0,15");
    assert_eq!((field(&out[1], 1), field(&out[1], 6)), ("103", "hiddenDup"));
    assert!(out.iter().all(|line| !line.contains("_PVC_")));
}

#[test]
fn drop_mode_writes_a_flank_record_one_base_a_record_and_phased() {
    let flank = "chr1\t106\t.\tGCA\tACT\t150.0\tPASS\tAF=0.5;AC=1;AN=2;DP=20;_PVC_FLANKREC\t\
GT:GQ:DP:AD:PL:GP\t0/1:99:20:10,10:150,0,150:0,1,0";
    let out = run(&[flank], true);
    let places: Vec<(&str, &str, &str)> = out
        .iter()
        .map(|line| (field(line, 1), field(line, 3), field(line, 4)))
        .collect();
    assert_eq!(places, vec![("106", "G", "A"), ("108", "A", "T")]);
    assert!(out.iter().all(|line| sample(line, "PS") == "106"));
}

#[test]
fn no_split_record_shares_a_position_with_the_next_record() {
    // A right-flank SNP on the window's last base (109), and a deletion written on that base next.
    let window = "chr1\t100\t.\tACGTTTTGCA\tACGTTTTTGCT\t200.0\tPASS\t\
AF=0.5;AC=1;AN=2;DP=20;STR;RU=T;PERIOD=1;REPSTART=103;REPEND=106\t\
GT:GQ:DP:AD:PL:GP:REPCNB\t0/1:50:20:10,10:200,0,200:0,1,0:4,5";
    let deletion = "chr1\t109\t.\tAGG\tA\t90.0\tPASS\tAF=0.5;AC=1;AN=2;DP=20\t\
GT:GQ:DP:AD:PL:GP\t0/1:50:20:10,10:90,0,90:0,1,0";
    let out = run(&[window, deletion], false);
    let positions: Vec<&str> = out.iter().map(|line| field(line, 1)).collect();
    let mut unique = positions.clone();
    unique.dedup();
    assert_eq!(positions, unique, "{out:#?}");
    assert_eq!(out.last().map(|line| field(line, 1)), Some("109"));
}

#[test]
fn other_records_pass_through_untouched() {
    let line = "chr1\t50\t.\tA\tG\t30.0\tPASS\tAF=0.5;AC=1;AN=2;DP=10\tGT:GQ\t0/1:30";
    assert_eq!(run(&[line], true), vec![line.to_string()]);
}

#[test]
fn genotypes_are_listed_in_vcf_order() {
    assert_eq!(
        genotypes_in_vcf_order(3, 2),
        vec![
            vec![0, 0],
            vec![0, 1],
            vec![1, 1],
            vec![0, 2],
            vec![1, 2],
            vec![2, 2]
        ]
    );
    assert_eq!(genotypes_in_vcf_order(2, 1), vec![vec![0], vec![1]]);
}

#[test]
fn a_flagged_window_whose_only_change_its_flank_record_writes_adds_nothing_in_tag_mode() {
    let window = "chr1\t100\t.\tACGTTTTGCA\tACATTTTGCA\t200.0\thiddenDup\t\
AF=0.5;AC=1;AN=2;DP=20;STR;RU=T;PERIOD=1;REPSTART=103;REPEND=106\t\
GT:GQ:DP:AD:PL:GP:REPCNB\t0/1:50:20:10,10:200,0,200:0,1,0:4,4";
    let flank = "chr1\t102\t.\tG\tA\t190.0\tPASS\tAF=0.5;AC=1;AN=2;DP=20;_PVC_FLANKREC\t\
GT:GQ:DP:AD:PL:GP\t0/1:99:20:10,10:190,0,190:0,1,0";
    let out = run(&[window, flank], false);
    assert_eq!(out.len(), 1, "{out:#?}");
    assert_eq!((field(&out[0], 1), field(&out[0], 6)), ("102", "PASS"));
}
