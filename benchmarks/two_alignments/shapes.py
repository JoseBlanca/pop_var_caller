"""The constructed cases: one shape each, its true alleles, and who carries them.

Every shape is a short *window* of sequence with its alleles written out whole, so the truth can
be read here without running anything. The window sits in the middle of a contig of its own,
between two 1,000-base flanks. For most shapes the flanks are random sequence drawn from the
shape's seed; four shapes copy a real genome's sequence instead (`genome` set), so that the
aligner sees the context the shape was found in.

Allele 0 is always the reference. `genotypes` gives each sample's two alleles, cycling through
the list for sample 0, 1, 2, ...: sample 0's pair is the single-sample case's genotype, and a
cohort of 20 takes the pattern 20 times round.

`why` says what the shape tests and which phase-2 failure it is there to catch.
"""

UNIT6 = "ATTTTT"

# Genotype patterns, cycled over samples. Biallelic: 8 het, 4 hom-alt, 8 hom-ref in 20.
BIALLELIC = [(0, 1), (1, 1), (0, 0), (0, 1), (0, 0)]
# Three alleles: every pairing appears.
TRIALLELIC = [(1, 2), (0, 1), (0, 2), (1, 1), (2, 2), (0, 0)]


def _shapes():
    s = []

    # 1. The stuttering benchmark's chr1:813,131 shape: a 2-base AA deletion just before a
    # hexanucleotide repeat, plus one extra unit, on one haplotype. minimap2 writes it either as
    # "2-base deletion, 6-base insertion" or "substitution, 4-base insertion" depending on
    # where the read starts and ends.
    left, right = "GTCAGTGCTGC", "GCAGTCAGTCG"
    s.append(dict(
        name="del_plus_unit",
        why="one haplotype, two minimap2 descriptions (2D+6I or 1X+4I); the known stuttering case",
        alleles=[left + "AA" + UNIT6 * 6 + right,
                 left + UNIT6 * 7 + right],
        genotypes=BIALLELIC))

    # 2. The same, beside a repeat longer than half a read: most reads end inside the window, so
    # a rule that needs whole-window reads has few of them.
    s.append(dict(
        name="del_plus_unit_long_repeat",
        why="reads ending inside the window: 14 hexamer units (84 bases); about 1 read in 3 spans",
        alleles=[left + "AA" + UNIT6 * 14 + right,
                 left + UNIT6 * 15 + right],
        genotypes=BIALLELIC))

    # 3. A one-base insertion in a 7-A run (below the calling floor of 8: generic path) with a SNP
    # on the next base. "Insert A, G>T" and "G>A, insert T" score the same.
    s.append(dict(
        name="snp_next_to_indel_generic",
        why="SNP beside a 1-base insertion outside any STR; two equal-score alignments",
        alleles=["CGTACGCT" + "A" * 7 + "GTCAGCTG",
                 "CGTACGCT" + "A" * 8 + "TTCAGCTG"],
        genotypes=BIALLELIC))

    # 4. The same beside an 11-A run (an STR segment).
    s.append(dict(
        name="snp_next_to_indel_str",
        why="SNP on the base after a homopolymer STR that gained one A",
        alleles=["CGTACGCT" + "A" * 11 + "GTCAGCTG",
                 "CGTACGCT" + "A" * 12 + "TTCAGCTG"],
        genotypes=BIALLELIC))

    # 5. A dinucleotide repeat whose left flank ends in the motif's first base, so an insertion
    # of one unit can be placed inside the repeat or slid one base into the flank.
    s.append(dict(
        name="indel_slides_edge",
        why="a unit insertion that can sit on either side of the repeat's left edge",
        alleles=["GTCTGATGC" + "AC" * 9 + "TGCATGGTC",
                 "GTCTGATGC" + "AC" * 10 + "TGCATGGTC"],
        genotypes=BIALLELIC))

    # 6-7. Two repeats a few bases apart; the first gains a unit and the second loses one, on
    # one haplotype. 15 bases is the smallest gap pvc does not bundle (bundles join gaps of
    # 1 to 14), so two STR records meet across a 15-base generic stretch.
    for gap in ("GTCAG", "GTCAGCTGATCGTCA"):
        s.append(dict(
            name=f"two_repeats_{len(gap)}_apart",
            why=f"two STRs {len(gap)} bases apart, a length change in each on one haplotype",
            alleles=["GCTAGC" + "TG" * 8 + gap + "A" * 12 + "CGTCAG",
                     "GCTAGC" + "TG" * 9 + gap + "A" * 11 + "CGTCAG"],
            genotypes=BIALLELIC))

    # 8. An interrupted repeat: (CA)5 TA (CA)6, a unit gained in the first piece.
    s.append(dict(
        name="interrupted_repeat",
        why="interrupted repeat; the gained unit belongs left of the interruption",
        alleles=["GTCGATG" + "CA" * 5 + "TA" + "CA" * 6 + "GTTCGAC",
                 "GTCGATG" + "CA" * 6 + "TA" + "CA" * 6 + "GTTCGAC"],
        genotypes=BIALLELIC))

    # 9. A heterozygote of two alleles one base apart: (TCA)8 and (TCA)8 with one TCG unit.
    s.append(dict(
        name="het_one_base_apart",
        why="two alleles of the same length one substitution apart; must stay two",
        alleles=["GAGCTGC" + "TCA" * 7 + "GTGACG",
                 "GAGCTGC" + "TCA" * 8 + "GTGACG",
                 "GAGCTGC" + "TCA" * 4 + "TCG" + "TCA" * 3 + "GTGACG"],
        genotypes=[(1, 2), (0, 1), (0, 2), (0, 0), (1, 1)]))

    # 10. Three alleles at once: the reference, the deletion-plus-unit allele and a pure
    # one-unit gain. The two non-reference alleles differ only by the AA.
    s.append(dict(
        name="three_alleles",
        why="ref, deletion+unit and plain +1 unit: the two ALTs differ only by the AA",
        alleles=[left + "AA" + UNIT6 * 6 + right,
                 left + UNIT6 * 7 + right,
                 left + "AA" + UNIT6 * 7 + right],
        genotypes=TRIALLELIC))

    # 11. Issue 1 case 1: a G>C on the flank base before (AC)9 plus one extra unit, a real
    # allele that must not be merged into the plain +1 unit.
    s.append(dict(
        name="snp_plus_unit_issue1",
        why="real SNP-plus-unit allele (issue 1 case 1 shape); must not be merged away",
        alleles=["ATCTGAAG" + "AC" * 9 + "GCGTATC",
                 "ATCTGAAC" + "AC" * 10 + "GCGTATC"],
        genotypes=BIALLELIC))

    # 12. Issue 1 case 2: A14 then T C A A C; the ALT has 15 A and a CTC inserted two bases
    # later. minimap2 writes one 4-base insertion plus a mismatch.
    s.append(dict(
        name="homopolymer_plus_insertion_issue1",
        why="+1 A and a CTC insertion two bases on (issue 1 case 2 shape): two gaps or one",
        alleles=["GCTGACG" + "A" * 14 + "TCAACGTGC",
                 "GCTGACG" + "A" * 15 + "TCTCCAACGTGC"],
        genotypes=BIALLELIC))

    # 13. A SNP that completes a unit with no length change (after-issue-1 report §3): the T
    # before (CA)8 becomes C, so the run reads C(AC)... as one unit longer, but no base is gained.
    s.append(dict(
        name="snp_completes_unit",
        why="a SNP that makes the flank read as one more unit, no length change; must stay a SNP",
        alleles=["GTGATCTA" + "CA" * 8 + "GTCGTAG",
                 "GTGATCCA" + "CA" * 8 + "GTCGTAG"],
        genotypes=BIALLELIC))

    # 14. Fix 2's motivating case, HG002 chr10:28,797,709, in its GRCh38 context. Haplotype 1:
    # an AA insertion after 28,797,702 and G>A at 28,797,708 (the A run grows from 5 to 7 and
    # joins the 15-A run); haplotype 2: TAAAAAGA>T. Two real haplotypes that must stay two.
    s.append(dict(
        name="snp_beside_deletion_chr10",
        why="a real SNP haplotype beside a real deletion (fix 2's motivating case); two haplotypes",
        genome="grch38", chrom="chr10", window=(28797690, 28797745),
        edits=[[],
               [(28797702, "T", "TAA"), (28797708, "G", "A")],
               [(28797702, "TAAAAAGA", "T")]],
        genotypes=[(1, 2), (0, 1), (0, 2), (1, 1), (2, 2), (0, 0)]))

    # 15. Tomato SL4.0ch06:14,511,632 in its context, with the haplotype the SRR7279497 reads
    # spell: an A added to GGGAAA, TT lost from TTTTT, AC inserted 17 bases on. minimap2 wrote its
    # reads as 1I+2D+2I or as 1I plus eleven mismatches.
    s.append(dict(
        name="tomato_ch06_shape",
        why="three nearby indels whose reads minimap2 wrote two ways in tomato (ch06:14,511,632)",
        genome="tomato", chrom="SL4.0ch06", window=(14511600, 14511660),
        edits=[[],
               [(14511616, "G", "GA"), (14511632, "GTT", "G"), (14511650, "G", "GAC")]],
        genotypes=BIALLELIC))
    return s


SHAPES = _shapes()
