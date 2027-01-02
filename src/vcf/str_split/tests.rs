use super::*;
use crate::vcf::unrounded_posteriors::unrounded_posteriors_text;

/// **`line` as the encoder sends it to the step**: with each sample's posterior row unrounded
/// under the internal `FORMAT` key. `rows` gives them, one a sample; a sample past its end, or
/// every sample where it is empty, carries the numbers its `GP` shows.
fn carrying_rows(line: &str, rows: &[&[f64]]) -> String {
    let mut fields: Vec<String> = line.split('\t').map(str::to_string).collect();
    let posterior_at = fields[8]
        .split(':')
        .position(|key| key == "GP")
        .expect("GP in FORMAT");
    fields[8].push(':');
    fields[8].push_str(UNROUNDED_POSTERIORS_KEY);
    for (sample, column) in fields[9..].iter_mut().enumerate() {
        let shown = column.split(':').nth(posterior_at).expect("a GP value");
        let row: Option<Vec<f64>> = match rows.get(sample) {
            Some(row) => Some(row.to_vec()),
            None if shown == "." => None,
            None => Some(
                shown
                    .split(',')
                    .map(|value| value.parse().expect("a number"))
                    .collect(),
            ),
        };
        column.push(':');
        column
            .push_str(&row.map_or_else(|| ".".to_string(), |row| unrounded_posteriors_text(&row)));
    }
    fields.join("\t")
}

/// [`carrying_rows`] with every sample's row the numbers its `GP` shows.
fn carrying(line: &str) -> String {
    carrying_rows(line, &[])
}

/// The quality calling gives a genotype this probable, as the file writes it.
fn written_quality(probability: f64) -> String {
    written_genotype_quality(quality_of_a_genotype_this_probable(probability)).to_string()
}

/// Run lines through the step and collect what it writes.
fn run(lines: &[&str], may_phase: bool) -> Vec<String> {
    run_after(lines, may_phase, false)
}

/// [`run`], saying whether refinement re-called the lines.
fn run_after(lines: &[&str], may_phase: bool, refined: bool) -> Vec<String> {
    let mut step = StrSplit::new(may_phase, refined);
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

/// The posteriors [`SNP_AND_INSERTION`]'s `GP` shows rounded: the called `1/2` at 0.9984, which
/// is its `GQ` of 28.
const SNP_AND_INSERTION_ROW: [f64; 6] = [1e-12, 0.0, 0.0016, 0.0, 0.9984 - 1e-12, 0.0];

fn snp_and_insertion() -> String {
    carrying_rows(SNP_AND_INSERTION, &[&SNP_AND_INSERTION_ROW])
}

#[test]
fn a_flank_snp_and_a_repeat_change_become_two_trimmed_records() {
    let out = run(&[&snp_and_insertion()], false);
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
    // The repeat's quality is its own: P(no carrier) = 0.0016, Phred 28.0, under the window's.
    assert_eq!(field(repeat, 5), "28.0");
    // The SNP's is its reference genotype's posterior, which the file's `GP` rounds to 0: 1e-12.
    assert_eq!(field(snp, 5), "120.0");
    assert!(out.iter().all(|line| !line.contains("_PVC_")), "{out:#?}");
}

#[test]
fn a_window_record_that_came_without_unrounded_posteriors_is_written_whole_and_trimmed() {
    // Both records cut from it would hold two window alleles as one. Summing the three-decimal
    // `GP` for them gave figures calling never computed, so nothing is cut.
    let out = run(&[SNP_AND_INSERTION], false);
    assert_eq!(out.len(), 1, "{out:#?}");
    assert_eq!(
        (field(&out[0], 1), field(&out[0], 3), field(&out[0], 4)),
        ("102", "G", "A,AT")
    );
    assert_eq!(field(&out[0], 5), "253.2");
    assert_eq!(
        field(&out[0], 9),
        "1/2:28:28:0,6,4:100,80,60,50,0,40:0,0,0.002,0,0.998,0:4,5"
    );
}

/// A window whose alleles differ in the repeat alone (`ACG TTTT GCA`, a fifth T, one T fewer):
/// the record written is the window's, trimmed.
const REPEAT_CHANGES_ALONE: &str = "chr1\t100\t.\tACGTTTTGCA\tACGTTTTTGCA,ACGTTTGCA\t87.4\tPASS\t\
AF=0.300000,0.200000;AC=1,1;AN=4;DP=19;MQREF=60.00;MQALT=59.50,58.00;MQDIFF=-0.50,-2.00;STR;RU=T;PERIOD=1;\
REPSTART=103;REPEND=106\tGT:GQ:DP:AD:PL:GP:REPCNB\t\
0/1:33:11:6,5,0:60,0,70,90,95,140:0,1,0,0,0,0:4,5\t0/2:12:8:5,0,3:31,40,80,0,45,52:0.061,0,0,0.937,0.001,0.001:4,3";

#[test]
fn a_record_whose_genotypes_are_the_windows_one_for_one_keeps_every_figure_of_the_window() {
    // The first sample's `GP` shows 1 for a posterior of 0.999504, `GQ` 33: until 2026-12-25
    // the step wrote that 99. The line needs no unrounded rows, and gets the same record with
    // them.
    let rows: [&[f64]; 2] = [
        &[0.000_49, 0.999_504, 0.000_006, 0.0, 0.0, 0.0],
        &[0.0612, 0.0003, 0.0001, 0.9369, 0.0008, 0.0007],
    ];
    let out = run(&[REPEAT_CHANGES_ALONE], false);
    assert_eq!(
        out,
        run(&[&carrying_rows(REPEAT_CHANGES_ALONE, &rows)], false)
    );
    assert_eq!(out.len(), 1, "{out:#?}");
    let written: Vec<&str> = out[0].split('\t').collect();
    let window: Vec<&str> = REPEAT_CHANGES_ALONE.split('\t').collect();
    assert_eq!((written[1], written[3], written[4]), ("103", "TT", "TTT,T"));
    assert_eq!(written[5], "87.4", "the window's own QUAL");
    assert_eq!(written[7], window[7]);
    assert_eq!(written[8], "GT:GQ:DP:AD:PL:GP:REPCN");
    assert_eq!(
        &written[9..],
        &window[9..],
        "every sample column as it came"
    );
}

#[test]
fn a_two_allele_window_is_cut_into_records_that_keep_the_windows_figures() {
    // A flank SNP and a fifth T on the one alternative: each record has the window's two
    // alleles, so each keeps its `GQ`, `GP` and `QUAL`, and no unrounded row is needed.
    let line = "chr1\t100\t.\tACGTTTTGCA\tACATTTTTGCA\t41.7\tPASS\t\
AF=0.500000;AC=1;AN=2;DP=9;STR;RU=T;PERIOD=1;REPSTART=103;REPEND=106\t\
GT:GQ:DP:AD:PL:GP:REPCNB\t0/1:33:9:5,4:60,0,70:0,1,0:4,5";
    let out = run(&[line], false);
    let places: Vec<(&str, &str, &str)> = out
        .iter()
        .map(|line| (field(line, 1), field(line, 3), field(line, 4)))
        .collect();
    assert_eq!(places, vec![("102", "G", "A"), ("103", "T", "TT")]);
    for record in &out {
        assert_eq!(field(record, 5), "41.7", "{record}");
        assert!(
            field(record, 9).starts_with("0/1:33:9:5,4:60,0,70:0,1,0"),
            "{record}"
        );
    }
}

/// The window of [`SNP_AND_INSERTION`] with a third alternative, a sixth T, every alternative
/// carrying the flank SNP. The sample's `GP` is the one pvc wrote on three tomato accessions for
/// SRS3394550 in the window at SL4.0ch01:2888758 (2026-12-24): each entry rounded to three
/// decimals, the row summing to 1.001. Every genotype with any weight is homozygous for the
/// flank SNP, which that window holds at 2888817.
const ROUNDED_ROW_OVER_ONE: &str = "chr1\t100\t.\tACGTTTTGCA\tACATTTTGCA,ACATTTTTGCA,ACATTTTTTGCA\t\
253.2\tPASS\tAF=0.3,0.3,0.4;AC=0,0,2;AN=2;DP=8;MQALT=70.00,70.00,70.00;MQDIFF=.,.,.;STR;RU=T;PERIOD=1;\
REPSTART=103;REPEND=106\tGT:GQ:DP:AD:PL:GP:REPCNB\t\
3/3:3:8:0,0,0,1:42,42,42,42,42,42,6,6,6,0:0,0,0.001,0,0.001,0.001,0,0.224,0.303,0.471:6,6";

/// A row that [`ROUNDED_ROW_OVER_ONE`]'s `GP` is the rounding of. Its four genotypes with the
/// reference allele (the first, second, fourth and seventh) sum to 0.000194, the figure
/// `--explain-loci` gave for that window: `GQ` 37 for the flank SNP's `1/1`.
const ROW_OVER_ONE_UNROUNDED: [f64; 10] = [
    1e-9,
    0.000_12,
    0.0006,
    0.000_04,
    0.0008,
    0.0007,
    0.000_033_999,
    0.2236,
    0.3031,
    0.471_006,
];

fn rounded_row_over_one() -> String {
    carrying_rows(ROUNDED_ROW_OVER_ONE, &[&ROW_OVER_ONE_UNROUNDED])
}

#[test]
fn the_fixture_rows_are_what_their_lines_show_rounded() {
    for (line, row) in [
        (SNP_AND_INSERTION, &SNP_AND_INSERTION_ROW[..]),
        (ROUNDED_ROW_OVER_ONE, &ROW_OVER_ONE_UNROUNDED[..]),
        (POSTERIOR_ROUNDED_TO_ONE, &POSTERIOR_ROUNDED_TO_ONE_ROW[..]),
        (SIXTY_SIX_GENOTYPES, &sixty_six_genotypes_row()[..]),
    ] {
        assert_eq!(posteriors_text(row), sample(line, "GP"), "{line}");
        assert!((row.iter().sum::<f64>() - 1.0).abs() < 1e-12, "{line}");
    }
}

#[test]
fn a_posterior_summed_from_a_rounded_row_is_never_above_one() {
    let out = run(&[&rounded_row_over_one()], false);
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
/// SRS3394557 at SL4.0ch01:2849491 on 16 tomato accessions at 3 reads a position: five reads, a
/// posterior of 0.999504 for the genotype, which the line writes as `1`, and `GQ` 33.
const POSTERIOR_ROUNDED_TO_ONE: &str = "chr1\t100\t.\tACGTTTTGCA\tACATTTTGCA,ACATTTTTGCA\t130.0\tPASS\t\
AF=0.9,0.1;AC=2,0;AN=2;DP=6;MQALT=60.00,60.00;MQDIFF=.,.;STR;RU=T;PERIOD=1;REPSTART=103;REPEND=106\t\
GT:GQ:DP:AD:PL:GP:REPCNB\t1/1:33:6:0,5,0:130,18,0,129,18,128:0,0,1,0,0,0:4,4";

const POSTERIOR_ROUNDED_TO_ONE_ROW: [f64; 6] = [0.0, 0.000_49, 0.999_504, 0.0, 0.000_006, 0.0];

#[test]
fn a_posterior_that_rounds_to_one_does_not_make_a_genotype_certain() {
    let line = carrying_rows(POSTERIOR_ROUNDED_TO_ONE, &[&POSTERIOR_ROUNDED_TO_ONE_ROW]);
    let out = run(&[&line], false);
    assert!(!out.is_empty());
    for line in &out {
        assert_eq!(sample(line, "GQ"), "33", "{line}");
        assert_eq!(sample(line, "GP"), "0,0,1", "{line}");
    }
}

#[test]
fn a_flank_record_gets_the_quality_of_its_own_summed_posterior() {
    // SL4.0ch01:2888817, three tomato accessions, SRS3394550: the window's `GQ` is 3, the flank
    // SNP's genotype is wrong 194 times in a million, `GQ` 37. Summed from the line's `GP` it was
    // certain (99 until 2026-12-25, then 30).
    let out = run(&[&rounded_row_over_one()], false);
    let snp = out
        .iter()
        .find(|line| field(line, 1) == "102")
        .expect("the flank SNP's record");
    assert_eq!(sample(snp, "GT"), "1/1");
    assert_eq!(sample(snp, "GQ"), "37");
    assert_eq!(sample(snp, "GQ"), written_quality(1.0 - 0.000_194));
    // `QUAL`: the reference genotype's own 1e-9, Phred 90, where the line's `GP` shows 0.
    assert_eq!(field(snp, 5), "90.0");
    // The repeat record's `3/3` is the window's, 0.471006.
    let repeat = out
        .iter()
        .find(|line| field(line, 1) == "103")
        .expect("the repeat's record");
    assert_eq!(sample(repeat, "GT"), "2/2");
    assert_eq!(sample(repeat, "GQ"), "3");
    assert_eq!(sample(repeat, "GQ"), written_quality(0.471_006));
}

/// A window with eleven alleles, 66 genotypes, as at SL4.0ch01:2014280 on 63 tomato accessions:
/// ten alternatives that are the reference with one to ten more T, the last four also carrying
/// the flank SNP `G>A` at 102.
const SIXTY_SIX_GENOTYPES: &str = "chr1\t100\t.\tACGTTTTGCA\t\
ACGTTTTTGCA,ACGTTTTTTGCA,ACGTTTTTTTGCA,ACGTTTTTTTTGCA,ACGTTTTTTTTTGCA,ACGTTTTTTTTTTGCA,\
ACATTTTTTTTTTTGCA,ACATTTTTTTTTTTTGCA,ACATTTTTTTTTTTTTGCA,ACATTTTTTTTTTTTTTGCA\t\
60.0\tPASS\tAF=0.1,0.1,0.1,0.1,0.1,0.1,0.05,0.05,0.05,0.05;AC=0,0,0,0,0,0,0,0,0,0;AN=2;DP=9;STR;RU=T;\
PERIOD=1;REPSTART=103;REPEND=106\tGT:GQ:DP:AD:PL:GP:REPCNB\t\
0/0:9:9:9,0,0,0,0,0,0,0,0,0,0:0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,\
26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,\
59,60,61,62,63,64,65:0.882,0.093,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,\
0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0:4,4";

/// [`SIXTY_SIX_GENOTYPES`]'s row before rounding: 0.8816, 0.0928, and 0.0004 in each of the
/// other 64 genotypes, which the line shows as 0. The line's `GP` sums to 0.975.
fn sixty_six_genotypes_row() -> Vec<f64> {
    let mut row = vec![0.0004; 66];
    row[0] = 0.8816;
    row[1] = 0.0928;
    row
}

#[test]
fn a_records_probabilities_sum_to_one_within_their_own_rounding() {
    // Summed from the line's `GP` the flank SNP's row came to 0.975 here, and to 0.990 in 415
    // rows on 63 tomato accessions (SL4.0ch01:2014280, sample SRS3394577).
    let line = carrying_rows(SIXTY_SIX_GENOTYPES, &[&sixty_six_genotypes_row()]);
    // A second sample carries every alternative's base, so that every record is written.
    let line = format!("{line}\t{}", {
        let mut carrier = sixty_six_genotypes_row();
        carrier.swap(0, 65);
        let column = line.split('\t').nth(9).expect("the first sample");
        let mut values: Vec<String> = column.split(':').map(str::to_string).collect();
        values[0] = "10/10".to_string();
        *values.last_mut().expect("the internal key") = unrounded_posteriors_text(&carrier);
        values.join(":")
    });
    let out = run(&[&line], false);
    assert_eq!(out.len(), 2, "{out:#?}");
    for record in &out {
        let row: Vec<f64> = sample(record, "GP")
            .split(',')
            .map(|value| value.parse().expect("a number"))
            .collect();
        let total: f64 = row.iter().sum();
        assert!(
            (total - 1.0).abs() <= 0.0005 * row.len() as f64 + 1e-9,
            "{total} over {} genotypes in {record}",
            row.len()
        );
    }
    let snp = &out[0];
    assert_eq!(
        (field(snp, 1), field(snp, 3), field(snp, 4)),
        ("102", "G", "A")
    );
    // 28 genotypes hold the reference base alone, 28 both bases, 10 the alternative alone.
    assert_eq!(sample(snp, "GP"), "0.985,0.011,0.004");
    assert_eq!(
        sample(snp, "GQ"),
        written_quality(0.8816 + 0.0928 + 26.0 * 0.0004)
    );
}

#[test]
fn a_heterozygous_flank_snp_and_repeat_change_on_one_haplotype_are_phased() {
    // Two flank SNPs (101 C>T on the left, 108 C>G on the right) and an insertion, all on allele 1.
    let line = "chr1\t100\t.\tACGTTTTGCA\tATGTTTTTGGA\t300.0\tPASS\t\
AF=0.5;AC=1;AN=2;DP=30;STR;RU=T;PERIOD=1;REPSTART=103;REPEND=106\t\
GT:GQ:DP:AD:PL:GP:REPCNB\t0/1:99:30:15,15:300,0,300:0,1,0:4,5";
    let out = run(&[&carrying(line)], true);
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
    let out = run(&[&carrying(line)], true);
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
    let out = run(&[&carrying(line)], false);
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
    let out = run(&[&carrying(line)], true);
    assert_eq!(out.len(), 2);
    for line in &out {
        assert_eq!(sample(line, "GT"), "1|0", "{line}");
        assert_eq!(sample(line, "PS"), "77", "{line}");
    }
    assert_eq!(sample(&out[1], "REPCN"), "5,4");
}

#[test]
fn without_a_declared_phase_set_nothing_is_phased() {
    let out = run(&[&snp_and_insertion()], false);
    assert_eq!(out.len(), 2);
    assert!(out.iter().all(|line| !field(line, 8).contains("PS")));
}

#[test]
fn tag_mode_writes_the_tagged_repeat_and_the_flank_record_judged_on_its_own_reads() {
    let window = snp_and_insertion().replace("\tPASS\t", "\thiddenDup\t");
    let flank = "chr1\t102\t.\tG\tA\t240.0\tPASS\tAF=1;AC=2;AN=2;DP=28;_PVC_FLANKREC\t\
GT:GQ:DP:AD:PL:GP\t1/1:99:28:0,15:240,60,0:0,0,1";
    let out = run(&[&window, &carrying(flank)], true);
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
    let out = run(&[&carrying(flank)], true);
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
    let out = run(&[&carrying(window), deletion], false);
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
    let out = run(&[&carrying(window), &carrying(flank)], false);
    assert_eq!(out.len(), 1, "{out:#?}");
    assert_eq!((field(&out[0], 1), field(&out[0], 6)), ("102", "PASS"));
}

#[test]
fn a_record_written_as_it_came_loses_the_internal_keys_and_nothing_else() {
    // A window record with no alternative is not cut or trimmed.
    let line = "chr1\t100\t.\tACGTTTTGCA\t.\t0.0\tPASS\tAN=2;DP=3;STR;RU=T;PERIOD=1;REPSTART=103;\
REPEND=106;_PVC_WUNCLEAN=ACG\tGT:GQ:DP:AD:PL:GP:REPCNB:_PVC_GP:PS\t0/0:40:3:3:0:1:4,4:D_wAAAAAAAA:.\t\
./.:.:0:0:.:.:.:.:.";
    let out = run(&[line], true);
    assert_eq!(
        out,
        vec![
            "chr1\t100\t.\tACGTTTTGCA\t.\t0.0\tPASS\tAN=2;DP=3;STR;RU=T;PERIOD=1;REPSTART=103;\
REPEND=106\tGT:GQ:DP:AD:PL:GP:REPCNB:PS\t0/0:40:3:3:0:1:4,4:.\t./.:.:0:0:.:.:.:."
                .to_string()
        ]
    );
}

#[test]
fn a_sample_without_rows_keeps_its_place_in_a_cut_record() {
    // The second sample has no `PL` or `GP`, and so no unrounded row: it does not stop the cut.
    let line = format!(
        "{}\t./.:.:0:0,0,0:.:.:.:.",
        carrying_rows(SNP_AND_INSERTION, &[&SNP_AND_INSERTION_ROW])
    );
    let out = run(&[&line], false);
    assert_eq!(out.len(), 2, "{out:#?}");
    assert_eq!(field(&out[0], 10), "./.:.:0:0,0:.:.");
    assert_eq!(field(&out[1], 10), "./.:.:0:0,0:.:.:.");
}

/// A window over `ACG TTTT GCA` with the flank SNP `G>A` at 102 (allele 1) and a fifth T (allele 2).
/// The first sample carries both; the second has one read, which stops inside the repeat: it rules
/// out the fifth T and says nothing of the SNP.
const ONE_READ_SHORT_OF_THE_FLANK: &str = "chr1\t100\t.\tACGTTTTGCA\tACATTTTGCA,ACGTTTTTGCA\t\
90.0\tPASS\tAF=0.5,0.25;AC=2,1;AN=4;DP=13;STR;RU=T;PERIOD=1;REPSTART=103;REPEND=106\t\
GT:GQ:DP:AD:PL:GP:REPCNB\t\
1/2:50:12:0,6,6:90,80,80,80,0,80:0,0,0,0,1,0:4,5\t\
0/1:5:1:0,0,0:0,0,0,30,30,30:0.2,0.7,0.1,0,0,0:4,4";

fn second_sample<'a>(line: &'a str, key: &str) -> &'a str {
    let at = field(line, 8)
        .split(':')
        .position(|k| k == key)
        .expect("key in FORMAT");
    field(line, 10).split(':').nth(at).expect("value")
}

/// **A record cut from a window calls no sample whose `PL` it writes 0 throughout**
/// (`vcf_output.md` §7.1), and neither counts nor phases it; the record where the sample's `PL`
/// says something keeps its call.
#[test]
fn a_record_cut_from_a_window_calls_no_sample_whose_pl_it_writes_zero_throughout() {
    let out = run(&[&carrying(ONE_READ_SHORT_OF_THE_FLANK)], true);
    assert_eq!(out.len(), 2, "{out:#?}");
    let (snp, repeat) = (&out[0], &out[1]);
    assert_eq!(second_sample(snp, "PL"), "0,0,0");
    assert_eq!(field(snp, 10), "./.:.:1:0,0:0,0,0:0.2,0.7,0.1:.");
    assert_eq!((info(snp, "AC"), info(snp, "AN")), (Some("1"), Some("2")));
    assert_eq!(second_sample(repeat, "GT"), "0/0");
    assert_eq!(second_sample(repeat, "PL"), "0,30,30");
    assert_eq!(
        (info(repeat, "AC"), info(repeat, "AN")),
        (Some("1"), Some("4"))
    );
}

/// The cut record nobody is left carrying is not written.
#[test]
fn a_cut_record_whose_only_carrier_is_a_no_call_is_not_written() {
    let line = ONE_READ_SHORT_OF_THE_FLANK
        .replace("1/2:50:12", "2/2:50:12")
        .replace(
            "90,80,80,80,0,80:0,0,0,0,1,0:4,5",
            "90,80,80,80,80,0:0,0,0,0,0,1:5,5",
        );
    let out = run(&[&carrying(&line)], true);
    assert_eq!(out.len(), 1, "{out:#?}");
    assert_eq!(field(&out[0], 1), "103");
}

/// A sample heterozygous in two records of which one is a no-call is not phased: there is nothing to
/// phase the other with.
#[test]
fn a_no_call_in_one_cut_record_leaves_the_other_unphased() {
    // The second sample is 1/2 in the window: heterozygous for the SNP and for the fifth T.
    let line = ONE_READ_SHORT_OF_THE_FLANK.replace(
        "0/1:5:1:0,0,0:0,0,0,30,30,30:0.2,0.7,0.1,0,0,0:4,4",
        "1/2:5:1:0,0,0:30,30,30,0,0,30:0,0,0,0.4,0.6,0:4,5",
    );
    // Window genotypes 0/2 and 1/2 are equally likely: the SNP's 0/0 and 0/1 at 0, its 1/1 at 30.
    let out = run(&[&carrying(&line)], true);
    assert_eq!(second_sample(&out[0], "PL"), "0,0,30");
    assert_eq!(second_sample(&out[0], "GT"), "1|0");
    // With 2/2 and 1/1 no likelier than they, the SNP's `PL` is flat and the fifth T's is not.
    let line = line.replace(":30,30,30,0,0,30:", ":30,30,0,0,0,30:");
    let out = run(&[&carrying(&line)], true);
    assert_eq!(second_sample(&out[0], "PL"), "0,0,0");
    assert_eq!(second_sample(&out[0], "GT"), "./.");
    assert_eq!(second_sample(&out[1], "GT"), "0/1");
    assert_eq!(second_sample(&out[1], "PS"), ".");
}

/// **After refinement the rule is not asked of a `PASS` record**: its genotypes come from
/// neighbouring sites too, and refinement keeps the ones it fills beside a `PL` of zeros. A record
/// with another filter is not re-called, so the rule holds there.
#[test]
fn refinements_genotypes_are_kept_in_the_records_cut_from_a_window() {
    let line = carrying(ONE_READ_SHORT_OF_THE_FLANK);
    let out = run_after(&[&line], true, true);
    assert_eq!(second_sample(&out[0], "PL"), "0,0,0");
    assert_eq!(second_sample(&out[0], "GT"), "0/1");
    assert_eq!(info(&out[0], "AN"), Some("4"));

    let filtered = line.replace("\tPASS\t", "\ttooManyAlleles\t");
    let out = run_after(&[&filtered], true, true);
    assert_eq!(second_sample(&out[0], "GT"), "./.");
}

/// **An alternative left with no carrier is not written beside one that has some**: the window is
/// written whole, where its carriers are called.
#[test]
fn a_cut_record_that_would_write_an_alternative_nobody_carries_is_not_cut() {
    // Two flank SNPs at 102, G>A (allele 1) and G>C (allele 2); allele 3 is a fifth T. The second
    // sample alone carries G>C, and its read stops before the base.
    let line = "chr1\t100\t.\tACGTTTTGCA\tACATTTTGCA,ACCTTTTGCA,ACGTTTTTGCA\t90.0\tPASS\t\
AF=0.25,0.25,0.25;AC=1,1,1;AN=4;DP=13;STR;RU=T;PERIOD=1;REPSTART=103;REPEND=106\t\
GT:GQ:DP:AD:PL:GP:REPCNB\t\
1/3:50:12:0,6,0,6:90,80,80,80,80,80,80,0,80,80:0,0,0,0,0,0,0,1,0,0:4,5\t\
0/2:5:1:0,0,0,0:0,0,0,0,0,0,30,30,30,30:0.2,0.1,0.1,0.4,0.1,0.1,0,0,0,0:4,4";
    let out = run(&[&carrying(line)], true);
    assert_eq!(out.len(), 1, "{out:#?}");
    assert_eq!(field(&out[0], 4).split(',').count(), 3);
    assert_eq!(second_sample(&out[0], "GT"), "0/2");
}
