//! The consequence terms of a change on a transcript: one case per term and
//! per refusal, on a synthetic three-exon transcript and its twin on the
//! minus strand. The expected terms are worked out from the record below and
//! Ensembl's definitions of the terms, most severe first, and where weaver
//! reads a change otherwise than Ensembl, from the choice `choices.md`
//! records.

mod support;

use hgvs_weaver::consequence::Refusal;
use hgvs_weaver::coords::{GenomicPos, TranscriptPos};
use hgvs_weaver::data::{CdsStart, ExonData, Strand, TranscriptData};
use hgvs_weaver::error::HgvsError;
use hgvs_weaver::mapper::VariantMapper;
use hgvs_weaver::parse_hgvs_variant;
use support::{exon, single_exon_transcript, transcript, Provider};

/// The record: a 5'UTR of six (c.-6 to c.-1), the codons `ATG AAA CTG GCC TAT
/// CGC GAG CAG TAA` (c.1 to c.27; Met Lys Leu Ala Tyr Arg Glu Gln Ter) and a
/// 3'UTR of ten (c.*1 to c.*10). Three exons: c.-6 to c.7, c.8 to c.21 and
/// c.22 to c.*10, so the codon `CTG` is split by the first intron.
const RECORD: &str = "GGCACCATGAAACTGGCCTATCGCGAGCAGTAACCGTTGACAT";
/// Forty bases each; `+1` to `+9` read `GTAAGTCCA` and `GTGAGTATC`, and `-1`
/// back to `-18` read `GACATTTTCTCTTTTCCA` and `GACGTTTCTCTCTTTCCA`.
const INTRON_1: &str = "GTAAGTCCATTCAGGACCATTGACCTTTTCTCTTTTACAG";
const INTRON_2: &str = "GTGAGTATCCAGTCAGGACTTGACCTTTCTCTCTTTGCAG";
/// The genome either side of the transcript: 5,010 bases.
const FLANK_BASES: usize = 5010;

fn revcomp(s: &str) -> String {
    s.chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            other => other,
        })
        .collect()
}

/// Exon 1 at genome [5010, 5023), exon 2 at [5063, 5077), exon 3 at
/// [5117, 5133), between two flanks of 5,010 bases.
fn plus_genome() -> String {
    let flank = "ACGT".repeat(FLANK_BASES / 4 + 1);
    let flank = &flank[..FLANK_BASES];
    format!(
        "{flank}{}{INTRON_1}{}{INTRON_2}{}{flank}",
        &RECORD[..13],
        &RECORD[13..27],
        &RECORD[27..]
    )
}

fn plus_exons() -> Vec<ExonData> {
    vec![
        exon((0, 13), (5010, 5022), Strand::Plus),
        exon((13, 27), (5063, 5076), Strand::Plus),
        exon((27, 43), (5117, 5132), Strand::Plus),
    ]
}

/// Exon 2 with `cigar` in place of a plain match, over `tx` transcript indices.
fn with_exon_2(tx: (i32, i32), cigar: &str) -> Vec<ExonData> {
    vec![
        exon((0, 13), (5010, 5022), Strand::Plus),
        ExonData::new(
            TranscriptPos(tx.0),
            TranscriptPos(tx.1),
            GenomicPos(5063),
            GenomicPos(5076),
            Strand::Plus,
            cigar,
        ),
        exon((tx.1, tx.1 + 16), (5117, 5132), Strand::Plus),
    ]
}

/// `NM_F.1` on the plus strand of `NC_000099.1`; `NM_R.1`, the same record on
/// the minus strand of `NC_000098.1`, the other strand of the same genome;
/// `NR_F.1`, the record as a non-coding transcript. `NM_GI.1` carries a base
/// the genome lacks, c.15, in exon 2 (cigar `7=1I7=`); `NM_GD.1` lacks a
/// genome base between c.14 and c.15 (cigar `7=1D6=`). `NM_LI.1` starts exon
/// 2 with four bases the genome lacks, c.8 to c.11 (cigar `4I14=`), so c.12
/// is the fifth base of the exon and the first of its genomic span.
/// `NM_E1.1` is the record with c.8 as an exon of one base. `NM_INT.1` is
/// `NM_F.1` with a first codon at which translation does not start.
/// `NM_OPEN.1` is `NM_F.1` with a CDS open at its 3' end; `NM_U.1` is the record placed on no
/// genome. `NM_020451.2` is SEPN1's record as one exon, whose codon 127,
/// c.379 to c.381, is a selenocysteine `TGA`. `NM_RT.1` is one exon whose CDS,
/// `ATG AAA TAG CTG GCC TAA`, reads through a `TAG`. `NM_NS.1` is one exon
/// whose CDS is declared as `ATG AAA CTG GCC CCC`, with no stop codon.
/// `NM_SF.1` is one exon whose CDS, `ATG AAA CTG AAC TAA`, is followed by
/// `CTAA`.
fn provider() -> Provider {
    let cds = Some((6, 32));
    let real = Provider::from_json_file("../tests/data/real_data.json");
    let sepn1 = real.sequences()["NM_020451.2"].len() as i32;
    real.transcript(single_exon_transcript(
        "NM_020451.2",
        "NC_PLACEHOLDER.1",
        0,
        Strand::Plus,
        55,
        1827,
        sepn1,
    ))
    .sequence("NC_000099.1", &plus_genome())
    .sequence("NC_000098.1", &revcomp(&plus_genome()))
    .sequence("NM_F.1", RECORD)
    .sequence("NM_R.1", RECORD)
    .sequence("NR_F.1", RECORD)
    .sequence("NM_OPEN.1", RECORD)
    .sequence("NM_U.1", RECORD)
    .sequence("NM_GI.1", &format!("{}A{}", &RECORD[..20], &RECORD[20..]))
    .sequence("NM_GD.1", &format!("{}{}", &RECORD[..20], &RECORD[21..]))
    .sequence("NM_E1.1", RECORD)
    .transcript(transcript(
        "NM_E1.1",
        "NC_000099.1",
        Strand::Plus,
        cds,
        vec![
            exon((0, 13), (5010, 5022), Strand::Plus),
            exon((13, 14), (5063, 5063), Strand::Plus),
            exon((14, 43), (5104, 5132), Strand::Plus),
        ],
    ))
    .sequence("NM_INT.1", RECORD)
    .transcript(
        transcript("NM_INT.1", "NC_000099.1", Strand::Plus, cds, plus_exons())
            .with_cds_start(CdsStart::Internal),
    )
    .sequence("NM_NS.1", "ATGAAACTGGCCCCCTAACCGTTG")
    .transcript(single_exon_transcript(
        "NM_NS.1",
        "NC_PLACEHOLDER.1",
        0,
        Strand::Plus,
        0,
        14,
        24,
    ))
    .sequence("NM_SF.1", "ATGAAACTGAACTAACTAACCG")
    .transcript(single_exon_transcript(
        "NM_SF.1",
        "NC_PLACEHOLDER.1",
        0,
        Strand::Plus,
        0,
        14,
        22,
    ))
    .sequence("NM_RT.1", "ATGAAATAGCTGGCCTAACCGTTG")
    .transcript(single_exon_transcript(
        "NM_RT.1",
        "NC_PLACEHOLDER.1",
        0,
        Strand::Plus,
        0,
        17,
        24,
    ))
    .sequence(
        "NM_LI.1",
        &format!("{}AAAA{}", &RECORD[..13], &RECORD[13..]),
    )
    .transcript(transcript(
        "NM_LI.1",
        "NC_000099.1",
        Strand::Plus,
        Some((6, 36)),
        with_exon_2((13, 31), "4I14="),
    ))
    .transcript(transcript(
        "NM_F.1",
        "NC_000099.1",
        Strand::Plus,
        cds,
        plus_exons(),
    ))
    .transcript(transcript(
        "NM_R.1",
        "NC_000098.1",
        Strand::Minus,
        cds,
        vec![
            exon((0, 13), (5120, 5132), Strand::Minus),
            exon((13, 27), (5066, 5079), Strand::Minus),
            exon((27, 43), (5010, 5025), Strand::Minus),
        ],
    ))
    .transcript(transcript(
        "NR_F.1",
        "NC_000099.1",
        Strand::Plus,
        None,
        plus_exons(),
    ))
    .transcript(
        transcript("NM_OPEN.1", "NC_000099.1", Strand::Plus, cds, plus_exons())
            .with_cds_end_open(true),
    )
    .transcript(TranscriptData::unplaced(
        "NM_U.1",
        "TEST",
        cds.map(|(s, e)| (TranscriptPos(s), TranscriptPos(e))),
    ))
    .transcript(transcript(
        "NM_GI.1",
        "NC_000099.1",
        Strand::Plus,
        Some((6, 33)),
        with_exon_2((13, 28), "7=1I7="),
    ))
    .transcript(transcript(
        "NM_GD.1",
        "NC_000099.1",
        Strand::Plus,
        Some((6, 31)),
        with_exon_2((13, 26), "7=1D6="),
    ))
}

fn terms(description: &str) -> Result<Vec<String>, HgvsError> {
    let hdp = provider();
    let var = parse_hgvs_variant(description).unwrap_or_else(|e| panic!("{description}: {e}"));
    VariantMapper::new(&hdp)
        .consequence_terms(&var)
        .map(|terms| terms.iter().map(ToString::to_string).collect())
}

/// One test per case: the description has exactly these terms, in this order.
macro_rules! has_the_terms {
    ($($name:ident: $hgvs:literal => [$($term:literal),+];)*) => {$(
        #[test]
        fn $name() {
            assert_eq!(terms($hgvs).unwrap_or_else(|e| panic!("{}: {e}", $hgvs)), [$($term),+]);
        }
    )*};
}

/// One test per case: the description's terms are refused for this reason.
macro_rules! is_refused {
    ($($name:ident: $hgvs:literal => $refusal:ident;)*) => {$(
        #[test]
        fn $name() {
            match terms($hgvs) {
                Err(HgvsError::NoConsequenceTerms { description, refusal }) => {
                    assert_eq!(refusal, Refusal::$refusal, "{}", $hgvs);
                    assert_eq!(description, $hgvs);
                }
                other => panic!("{}: {other:?}", $hgvs),
            }
        }
    )*};
}

has_the_terms! {
    a_substitution_that_changes_a_residue_is_missense:
        "NM_F.1:c.14A>G" => ["missense_variant"];
    a_substitution_that_keeps_its_residue_is_synonymous:
        "NM_F.1:c.15T>C" => ["synonymous_variant"];
    a_substitution_that_makes_a_stop_is_stop_gained:
        "NM_F.1:c.15T>A" => ["stop_gained"];
    a_substitution_in_the_start_codon_is_start_lost:
        "NM_F.1:c.1A>G" => ["start_lost"];
    a_substitution_that_makes_the_stop_a_residue_is_stop_lost:
        "NM_F.1:c.25T>C" => ["stop_lost"];
    a_substitution_that_makes_the_stop_another_stop_is_stop_retained:
        "NM_F.1:c.26A>G" => ["stop_retained_variant"];
    a_delins_of_as_many_bases_that_changes_a_residue_is_missense:
        "NM_F.1:c.13_14delinsGG" => ["missense_variant"];
    a_delins_that_writes_one_changed_base_among_kept_ones_is_read_at_that_base:
        "NM_F.1:c.14_19delinsGTCGCG" => ["missense_variant"];
    a_selenocysteine_codon_made_a_stop_codon_is_stop_gained:
        "NM_020451.2:c.380G>A" => ["stop_gained"];
    a_selenocysteine_codon_made_another_residues_codon_is_missense:
        "NM_020451.2:c.381A>G" => ["missense_variant"];
    a_change_in_the_last_three_bases_of_an_exon_is_also_splice_region:
        "NM_F.1:c.20A>T" => ["missense_variant", "splice_region_variant"];
    a_change_in_the_first_three_bases_of_an_exon_is_also_splice_region:
        "NM_F.1:c.9G>A" => ["splice_region_variant", "synonymous_variant"];
    a_change_at_the_fourth_base_from_an_exon_border_is_not_splice_region:
        "NM_F.1:c.18C>T" => ["synonymous_variant"];
    a_substitution_of_an_exon_of_one_base_is_read_as_any_other:
        "NM_E1.1:c.8T>C" => ["missense_variant", "splice_region_variant"];
    the_first_bases_of_the_first_exon_are_beside_no_intron:
        "NM_F.1:c.-6G>A" => ["5_prime_UTR_variant"];
    the_last_bases_of_the_last_exon_are_beside_no_intron:
        "NM_F.1:c.*10T>C" => ["3_prime_UTR_variant"];

    a_deletion_of_one_base_is_a_frameshift:
        "NM_F.1:c.14del" => ["frameshift_variant"];
    a_frameshift_that_leaves_the_protein_as_it_was_is_still_a_frameshift:
        "NM_SF.1:c.9_12del" => ["frameshift_variant"];
    a_frameshift_whose_first_changed_residue_is_a_stop_is_also_stop_gained:
        "NM_F.1:c.13_14insA" => ["stop_gained", "frameshift_variant"];
    a_deletion_of_a_codon_is_an_inframe_deletion:
        "NM_F.1:c.13_15del" => ["inframe_deletion"];
    a_deletion_of_three_bases_across_two_codons_is_an_inframe_deletion:
        "NM_F.1:c.14_16del" => ["inframe_deletion"];
    an_insertion_of_a_codon_is_an_inframe_insertion:
        "NM_F.1:c.15_16insGGG" => ["inframe_insertion"];
    a_duplication_of_a_codon_is_an_inframe_insertion:
        "NM_F.1:c.13_15dup" => ["inframe_insertion"];
    an_insertion_of_three_bases_inside_a_codon_is_an_inframe_insertion:
        "NM_F.1:c.16_17insAAA" => ["inframe_insertion"];
    an_inframe_insertion_that_makes_a_stop_is_also_stop_gained:
        "NM_F.1:c.14_15insGGG" => ["stop_gained", "inframe_insertion"];
    a_delins_that_adds_a_codon_is_protein_altering:
        "NM_F.1:c.13_15delinsGGGAAA" => ["protein_altering_variant"];
    a_duplication_of_an_exons_last_base_is_read_in_the_exon:
        "NM_F.1:c.21dup" => ["frameshift_variant", "splice_region_variant"];

    a_deletion_inside_the_start_codon_is_start_lost:
        "NM_F.1:c.2del" => ["start_lost"];
    a_deletion_from_the_5_utr_into_the_start_codon_is_start_lost_in_the_5_utr:
        "NM_F.1:c.-2_2del" => ["start_lost", "5_prime_UTR_variant"];
    an_insertion_before_the_start_codon_that_leaves_it_is_in_the_5_utr:
        "NM_F.1:c.-1_1insGCC" => ["5_prime_UTR_variant"];
    a_deletion_before_the_start_codon_is_in_the_5_utr:
        "NM_F.1:c.-3_-1del" => ["5_prime_UTR_variant"];
    the_same_deletion_written_into_the_start_codon_is_in_the_5_utr:
        "NM_F.1:c.-2_1del" => ["5_prime_UTR_variant"];
    an_insertion_before_the_start_codon_whose_3_prime_spelling_changes_it_is_start_lost:
        "NM_F.1:c.-1_1insATA" => ["start_lost", "5_prime_UTR_variant"];
    a_deletion_inside_the_stop_codon_that_loses_it_is_stop_lost:
        "NM_F.1:c.26del" => ["stop_lost"];
    a_deletion_into_the_stop_codon_that_leaves_the_last_residue_is_stop_lost:
        "NM_F.1:c.24_26del" => ["stop_lost", "splice_region_variant"];
    an_insertion_before_the_stop_codon_that_loses_it_is_stop_lost:
        "NM_F.1:c.24_25insT" => ["stop_lost"];
    the_same_insertion_written_as_a_duplication_in_the_stop_codon_is_stop_lost:
        "NM_F.1:c.25dup" => ["stop_lost"];
    a_codon_inserted_before_the_stop_codon_is_an_inframe_insertion:
        "NM_F.1:c.24_25insTGG" => ["inframe_insertion"];
    the_same_codon_written_inside_the_stop_codon_is_an_inframe_insertion:
        "NM_F.1:c.25_26insGGT" => ["inframe_insertion"];
    an_insertion_inside_the_stop_codon_that_keeps_it_is_stop_retained:
        "NM_F.1:c.26_27insA" => ["stop_retained_variant"];
    a_deletion_from_the_stop_codon_into_the_3_utr_is_stop_lost_in_the_3_utr:
        "NM_F.1:c.26_*2del" => ["stop_lost", "3_prime_UTR_variant"];
    an_insertion_after_the_stop_codon_is_in_the_3_utr:
        "NM_F.1:c.27_*1insA" => ["3_prime_UTR_variant"];
    a_duplication_of_the_stop_codons_last_base_is_in_the_3_utr:
        "NM_F.1:c.27dup" => ["3_prime_UTR_variant"];

    a_change_in_the_5_utr_is_a_5_prime_utr_variant:
        "NM_F.1:c.-3A>G" => ["5_prime_UTR_variant"];
    a_change_in_the_3_utr_is_a_3_prime_utr_variant:
        "NM_F.1:c.*5T>C" => ["3_prime_UTR_variant"];
    a_change_in_an_exon_of_a_non_coding_transcript:
        "NR_F.1:n.5C>T" => ["non_coding_transcript_exon_variant"];
    a_change_beside_an_intron_of_a_non_coding_transcript_is_also_splice_region:
        "NR_F.1:n.14T>C" => ["splice_region_variant", "non_coding_transcript_exon_variant"];

    the_first_base_of_an_intron_is_the_splice_donor:
        "NM_F.1:c.7+1G>A" => ["splice_donor_variant"];
    the_second_base_of_an_intron_is_the_splice_donor:
        "NM_F.1:c.7+2T>C" => ["splice_donor_variant"];
    the_third_base_of_an_intron_is_in_the_donor_region:
        "NM_F.1:c.7+3A>G" => ["splice_donor_region_variant", "intron_variant"];
    the_fifth_base_of_an_intron_is_the_donor_fifth_base:
        "NM_F.1:c.7+5G>A" => ["splice_donor_5th_base_variant", "intron_variant"];
    the_sixth_base_of_an_intron_is_in_the_donor_region:
        "NM_F.1:c.7+6T>C" => ["splice_donor_region_variant", "intron_variant"];
    the_seventh_base_of_an_intron_is_in_the_splice_region:
        "NM_F.1:c.7+7C>T" => ["splice_region_variant", "intron_variant"];
    the_eighth_base_of_an_intron_is_in_the_splice_region:
        "NM_F.1:c.7+8C>T" => ["splice_region_variant", "intron_variant"];
    the_ninth_base_of_an_intron_is_only_intronic:
        "NM_F.1:c.7+9A>G" => ["intron_variant"];
    the_last_base_of_an_intron_is_the_splice_acceptor:
        "NM_F.1:c.8-1G>A" => ["splice_acceptor_variant"];
    the_second_last_base_of_an_intron_is_the_splice_acceptor:
        "NM_F.1:c.8-2A>G" => ["splice_acceptor_variant"];
    the_third_last_base_of_an_intron_is_in_the_region_and_the_tract:
        "NM_F.1:c.8-3C>T" =>
            ["splice_region_variant", "splice_polypyrimidine_tract_variant", "intron_variant"];
    the_eighth_last_base_of_an_intron_is_in_the_region_and_the_tract:
        "NM_F.1:c.8-8T>C" =>
            ["splice_region_variant", "splice_polypyrimidine_tract_variant", "intron_variant"];
    the_ninth_last_base_of_an_intron_is_in_the_tract:
        "NM_F.1:c.8-9C>T" => ["splice_polypyrimidine_tract_variant", "intron_variant"];
    the_seventeenth_last_base_of_an_intron_is_in_the_tract:
        "NM_F.1:c.8-17C>T" => ["splice_polypyrimidine_tract_variant", "intron_variant"];
    the_eighteenth_last_base_of_an_intron_is_only_intronic:
        "NM_F.1:c.8-18A>G" => ["intron_variant"];
    a_deletion_over_the_donor_and_the_fifth_base_has_both_terms:
        "NM_F.1:c.7+2_7+5del" =>
            ["splice_donor_variant", "splice_donor_5th_base_variant", "intron_variant"];
    an_insertion_between_the_two_donor_bases_is_the_splice_donor:
        "NM_F.1:c.7+1_7+2insA" => ["splice_donor_variant"];
    an_insertion_after_the_two_donor_bases_is_in_the_splice_region:
        "NM_F.1:c.7+2_7+3insA" => ["splice_region_variant", "intron_variant"];
    an_insertion_inside_the_donor_region:
        "NM_F.1:c.7+4_7+5insA" => ["splice_donor_region_variant", "intron_variant"];
    an_insertion_before_the_two_acceptor_bases_is_in_the_splice_region:
        "NM_F.1:c.8-3_8-2insA" =>
            ["splice_region_variant", "splice_polypyrimidine_tract_variant", "intron_variant"];
    an_insertion_between_the_two_acceptor_bases_is_the_splice_acceptor:
        "NM_F.1:c.8-2_8-1insA" => ["splice_acceptor_variant"];
    a_duplication_in_an_intron_is_the_insertion_after_its_last_base:
        "NM_F.1:c.7+1_7+2dup" => ["splice_region_variant", "intron_variant"];
    a_delins_in_an_intron_is_read_at_the_base_it_changes:
        "NM_F.1:c.7+1_7+3delinsGTC" => ["splice_donor_region_variant", "intron_variant"];
    an_inversion_in_an_intron_is_read_at_the_base_it_changes:
        "NM_F.1:c.7+2_7+4inv" => ["splice_donor_region_variant", "intron_variant"];
    an_intron_of_a_non_coding_transcript:
        "NR_F.1:n.13+9A>G" => ["intron_variant", "non_coding_transcript_variant"];
    a_splice_donor_of_a_non_coding_transcript:
        "NR_F.1:n.13+1G>A" => ["splice_donor_variant", "non_coding_transcript_variant"];

    a_change_before_the_transcript_is_upstream:
        "NM_F.1:c.-6-100del" => ["upstream_gene_variant"];
    a_change_5000_bases_before_the_transcript_is_upstream:
        "NM_F.1:c.-6-5000del" => ["upstream_gene_variant"];
    a_change_after_the_transcript_is_downstream:
        "NM_F.1:c.*10+100del" => ["downstream_gene_variant"];
    a_change_5000_bases_after_the_transcript_is_downstream:
        "NM_F.1:c.*10+5000del" => ["downstream_gene_variant"];
    a_deletion_whose_nearest_base_is_5000_before_the_transcript_is_upstream:
        "NM_F.1:c.-6-5003_-6-5000del" => ["upstream_gene_variant"];
    a_deletion_whose_nearest_base_is_5000_after_the_transcript_is_downstream:
        "NM_F.1:c.*10+5000_*10+5003del" => ["downstream_gene_variant"];

    on_the_minus_strand_a_coding_change_reads_as_on_the_plus:
        "NM_R.1:c.20A>T" => ["missense_variant", "splice_region_variant"];
    on_the_minus_strand_the_first_base_of_an_intron_is_the_splice_donor:
        "NM_R.1:c.7+1G>A" => ["splice_donor_variant"];
    on_the_minus_strand_the_fifth_base_of_an_intron_is_the_donor_fifth_base:
        "NM_R.1:c.7+5G>A" => ["splice_donor_5th_base_variant", "intron_variant"];
    on_the_minus_strand_the_last_base_of_an_intron_is_the_splice_acceptor:
        "NM_R.1:c.8-1G>A" => ["splice_acceptor_variant"];
    on_the_minus_strand_the_ninth_last_base_of_an_intron_is_in_the_tract:
        "NM_R.1:c.8-9C>T" => ["splice_polypyrimidine_tract_variant", "intron_variant"];
    on_the_minus_strand_an_insertion_after_the_two_donor_bases_is_in_the_splice_region:
        "NM_R.1:c.7+2_7+3insA" => ["splice_region_variant", "intron_variant"];
    on_the_minus_strand_a_change_before_the_transcript_is_upstream:
        "NM_R.1:c.-6-100del" => ["upstream_gene_variant"];
    on_the_minus_strand_a_change_after_the_transcript_is_downstream:
        "NM_R.1:c.*10+100del" => ["downstream_gene_variant"];
}

is_refused! {
    a_deletion_from_an_exon_into_its_intron:
        "NM_F.1:c.6_7+2del" => AcrossExonBorder;
    a_deletion_from_an_intron_into_its_exon:
        "NM_F.1:c.8-2_9del" => AcrossExonBorder;
    an_insertion_between_an_exons_last_base_and_the_intron:
        "NM_F.1:c.7_7+1insA" => AcrossExonBorder;
    an_insertion_between_the_last_base_of_one_exon_and_the_first_of_the_next:
        "NM_F.1:c.7_8insA" => AcrossExonBorder;
    a_deletion_of_bases_of_two_exons:
        "NM_F.1:c.5_9del" => AcrossExonBorder;
    a_delins_over_an_exon_junction_whatever_bases_it_writes_back:
        "NM_F.1:c.6_8delinsGCT" => AcrossExonBorder;
    a_duplication_of_the_transcripts_last_base:
        "NM_F.1:c.*10dup" => AcrossExonBorder;
    a_duplication_of_a_whole_exon_and_bases_beside_it:
        "NM_F.1:c.7_22dup" => AcrossExonBorder;
    a_duplication_of_an_introns_last_bases_lands_on_the_border:
        "NM_F.1:c.8-3_8-1dup" => AcrossExonBorder;
    a_deletion_of_exactly_one_exon:
        "NM_F.1:c.8_21del" => WholeExon;
    a_deletion_from_one_intron_to_the_next:
        "NM_F.1:c.7+5_22-5del" => WholeExon;
    a_delins_from_the_5_utr_that_leaves_the_start_codon_and_changes_a_coding_base:
        "NM_F.1:c.-3_7delinsTCCATGAAAT" => AcrossStartCodon;
    a_deletion_from_the_5_utr_into_a_first_codon_that_does_not_initiate:
        "NM_INT.1:c.-2_2del" => AcrossStartCodon;
    a_deletion_that_changes_the_last_residue_and_reaches_the_stop_codon:
        "NM_F.1:c.23_26del" => AcrossStopCodon;
    a_delins_of_as_many_bases_that_changes_the_last_residue_and_loses_the_stop:
        "NM_F.1:c.23_25delinsTTC" => AcrossStopCodon;
    a_cds_declared_to_end_at_a_codon_that_is_not_a_stop:
        "NM_NS.1:c.10G>A" => NoStopCodon;
    a_base_the_genome_lacks:
        "NM_GI.1:c.15A>G" => AlignmentGap;
    a_deletion_either_side_of_a_base_the_transcript_lacks:
        "NM_GD.1:c.14_15del" => AlignmentGap;
    an_insertion_written_over_a_base_the_genome_lacks:
        "NM_GI.1:c.14_16insA" => AlignmentGap;
    a_base_beside_an_exon_border_on_the_genome_and_not_on_the_record:
        "NM_LI.1:c.12T>C" => AlignmentGap;
    a_transcript_whose_cds_is_open_at_an_end:
        "NM_OPEN.1:c.14A>G" => OpenCds;
    a_position_numbered_from_the_open_end_of_a_cds:
        "NM_OPEN.1:c.*5T>C" => OpenCds;
    a_coding_change_where_the_reference_reads_through_a_stop_that_is_not_tga:
        "NM_RT.1:c.4A>G" => ReadThroughStop;
    a_change_5001_bases_before_the_transcript:
        "NM_F.1:c.-6-5001del" => BeyondFlank;
    a_change_5001_bases_after_the_transcript:
        "NM_F.1:c.*10+5001del" => BeyondFlank;
    an_insertion_with_a_base_5001_before_the_transcript_beside_it:
        "NM_F.1:c.-6-5001_-6-5000insA" => BeyondFlank;
    a_cis_allele:
        "NM_F.1:c.[14A>G;15T>C]" => CisAllele;
}

#[test]
fn a_transcript_placed_on_no_genome_is_unplaced() {
    let result = terms("NM_U.1:c.14A>G");
    assert!(
        matches!(&result, Err(HgvsError::Unplaced { accession }) if accession == "NM_U.1"),
        "{result:?}"
    );
}

/// One test per case: not one change of written bases on a transcript, for
/// the reason the message gives.
macro_rules! is_not_read {
    ($($name:ident: $hgvs:literal => $why:literal;)*) => {$(
        #[test]
        fn $name() {
            match terms($hgvs) {
                Err(HgvsError::UnsupportedOperation(message)) => {
                    assert!(message.contains($why), "{message}");
                }
                other => panic!("{}: {other:?}", $hgvs),
            }
        }
    )*};
}

is_not_read! {
    a_genomic_description_has_no_terms:
        "NC_000099.1:g.5030A>G" => "not a c. or n. description";
    a_genomic_cis_allele_has_no_terms:
        "NC_000099.1:g.[5030A>G;5032A>G]" => "not a c. or n. description";
    an_identity_has_no_terms:
        "NM_F.1:c.14=" => "states its bases unchanged";
    a_delins_that_writes_its_bases_back_has_no_terms:
        "NM_F.1:c.13_15delinsTAT" => "changes no base";
    a_delins_in_an_intron_that_writes_its_base_back_has_no_terms:
        "NM_F.1:c.7+3delinsA" => "changes no base";
    an_inversion_in_an_intron_that_reads_the_same_has_no_terms:
        "NM_F.1:c.7+2_7+3inv" => "changes no base";
    a_written_base_that_is_any_base_has_no_terms:
        "NM_F.1:c.14A>N" => "other than A, C, G and T";
    an_uncertain_position_has_no_terms:
        "NM_F.1:c.(13_15)del" => "uncertain position";
    an_insertion_of_bases_known_by_count_has_no_terms:
        "NM_F.1:c.13_14insN[5]" => "written bases";
    a_repeat_has_no_terms:
        "NM_F.1:c.13TAT[3]" => "written bases";
}

#[test]
fn an_insertion_between_bases_that_are_not_neighbours_is_a_validation_error() {
    let result = terms("NM_F.1:c.13_15insA");
    assert!(
        matches!(&result, Err(HgvsError::ValidationError(m)) if m.contains("not neighbours")),
        "{result:?}"
    );
}

#[test]
fn a_written_base_the_record_does_not_hold_is_a_reference_mismatch() {
    let result = terms("NM_F.1:c.14C>G");
    assert!(
        matches!(result, Err(HgvsError::ReferenceMismatch { .. })),
        "{result:?}"
    );
}

/// The standard genetic code, written out so that the expectations below do
/// not come from the translation under test.
fn residue(codon: &str) -> char {
    match codon {
        "TTT" | "TTC" => 'F',
        "TTA" | "TTG" | "CTT" | "CTC" | "CTA" | "CTG" => 'L',
        "ATT" | "ATC" | "ATA" => 'I',
        "ATG" => 'M',
        "GTT" | "GTC" | "GTA" | "GTG" => 'V',
        "TCT" | "TCC" | "TCA" | "TCG" | "AGT" | "AGC" => 'S',
        "CCT" | "CCC" | "CCA" | "CCG" => 'P',
        "ACT" | "ACC" | "ACA" | "ACG" => 'T',
        "GCT" | "GCC" | "GCA" | "GCG" => 'A',
        "TAT" | "TAC" => 'Y',
        "TAA" | "TAG" | "TGA" => '*',
        "CAT" | "CAC" => 'H',
        "CAA" | "CAG" => 'Q',
        "AAT" | "AAC" => 'N',
        "AAA" | "AAG" => 'K',
        "GAT" | "GAC" => 'D',
        "GAA" | "GAG" => 'E',
        "TGT" | "TGC" => 'C',
        "TGG" => 'W',
        "CGT" | "CGC" | "CGA" | "CGG" | "AGA" | "AGG" => 'R',
        "GGT" | "GGC" | "GGA" | "GGG" => 'G',
        other => panic!("{other} is not a codon"),
    }
}

/// The term of a substitution of `alt` at index `at` of `cds`, a coding
/// sequence from its start codon to its stop codon with no selenocysteine.
fn substitution_term(cds: &str, at: usize, alt: char) -> &'static str {
    let codon = at / 3;
    let before = &cds[3 * codon..3 * codon + 3];
    let mut after = before.to_string();
    after.replace_range(at % 3..at % 3 + 1, &alt.to_string());
    let (was, is) = (residue(before), residue(&after));
    if codon == 0 {
        "start_lost"
    } else if was == '*' && is == '*' {
        "stop_retained_variant"
    } else if was == '*' {
        "stop_lost"
    } else if is == '*' {
        "stop_gained"
    } else if is == was {
        "synonymous_variant"
    } else {
        "missense_variant"
    }
}

/// `coding`, with `splice_region_variant` where `beside_an_intron`, in
/// Ensembl's order: after a term that changes the protein, before one that
/// leaves it.
fn with_splice_region(coding: &'static str, beside_an_intron: bool) -> Vec<&'static str> {
    match (beside_an_intron, coding) {
        (false, _) => vec![coding],
        (true, "synonymous_variant" | "stop_retained_variant") => {
            vec!["splice_region_variant", coding]
        }
        (true, _) => vec![coding, "splice_region_variant"],
    }
}

/// The terms of a substitution `offset` bases into an intron of sixty bases
/// or more: after its first base when positive, before its last when negative.
fn intron_substitution_terms(offset: i32) -> Vec<&'static str> {
    match offset {
        1 | 2 => vec!["splice_donor_variant"],
        3 | 4 | 6 => vec!["splice_donor_region_variant", "intron_variant"],
        5 => vec!["splice_donor_5th_base_variant", "intron_variant"],
        7 | 8 => vec!["splice_region_variant", "intron_variant"],
        -2 | -1 => vec!["splice_acceptor_variant"],
        -8..=-3 => vec![
            "splice_region_variant",
            "splice_polypyrimidine_tract_variant",
            "intron_variant",
        ],
        -17..=-9 => vec!["splice_polypyrimidine_tract_variant", "intron_variant"],
        _ => vec!["intron_variant"],
    }
}

/// The position of transcript index `n` in `c.`, for a CDS at `cds`.
fn coding_position(n: i32, cds: (i32, i32)) -> String {
    if n < cds.0 {
        format!("{}", n - cds.0)
    } else if n <= cds.1 {
        format!("{}", n - cds.0 + 1)
    } else {
        format!("*{}", n - cds.1)
    }
}

/// Every substitution over the coding sequence of the synthetic record, on
/// either strand, against the codon table above.
#[test]
fn every_coding_substitution_of_the_synthetic_record_has_its_codons_term() {
    let hdp = provider();
    let mapper = VariantMapper::new(&hdp);
    let cds = &RECORD[6..33];
    // c.5 to c.10 and c.19 to c.24 are the three bases either side of an intron.
    let beside_an_intron = |c: usize| matches!(c, 5..=10 | 19..=24);
    let mut failures = Vec::new();
    let mut checked = 0;
    for accession in ["NM_F.1", "NM_R.1"] {
        for (at, was) in cds.char_indices() {
            for alt in "ACGT".chars().filter(|&alt| alt != was) {
                let description = format!("{accession}:c.{}{was}>{alt}", at + 1);
                let expected =
                    with_splice_region(substitution_term(cds, at, alt), beside_an_intron(at + 1));
                let var = parse_hgvs_variant(&description).unwrap();
                let actual: Vec<String> = match mapper.consequence_terms(&var) {
                    Ok(terms) => terms.iter().map(ToString::to_string).collect(),
                    Err(e) => vec![format!("error: {e}")],
                };
                checked += 1;
                if actual != expected {
                    failures.push(format!("{description}: {actual:?}, expected {expected:?}"));
                }
            }
        }
    }
    assert_eq!(checked, 2 * 27 * 3);
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

const REAL: &str = "../tests/data/projection_reference_real.json";
/// SHANK3, on the plus strand of chromosome 22: 23 exons, a CDS of 1,807
/// codons, and 39 bases at the end of exon 11 that GRCh38 lacks.
const SHANK3: &str = "NM_001372044.2";

/// What the fixture says of SHANK3: its exons as transcript and genome
/// indices, its CDS, and the transcript indices the genome lacks.
struct Shank3 {
    exons: Vec<((i32, i32), (i32, i32))>,
    cds: (i32, i32),
    genome_lacks: std::ops::Range<i32>,
    record: String,
    genome: String,
}

fn shank3() -> Shank3 {
    let text = std::fs::read_to_string(REAL).expect("fixture");
    let fixture: serde_json::Value = serde_json::from_str(&text).expect("fixture JSON");
    let index = |v: &serde_json::Value| v.as_i64().expect("an index") as i32;
    let model = &fixture["transcripts"][SHANK3];
    let lacks = &fixture["discrepancies"][SHANK3]["transcript_only"];
    assert_eq!(
        lacks.as_array().map(Vec::len),
        Some(1),
        "one run of bases the genome lacks"
    );
    let start = index(&lacks[0]["transcript_index_start"]);
    Shank3 {
        exons: model["exons"]
            .as_array()
            .expect("exons")
            .iter()
            .map(|e| {
                (
                    (index(&e["transcript_start"]), index(&e["transcript_end"])),
                    (index(&e["reference_start"]), index(&e["reference_end"])),
                )
            })
            .collect(),
        cds: (
            index(&model["cds_start_index"]),
            index(&model["cds_end_index"]),
        ),
        genome_lacks: start..start + index(&lacks[0]["length"]),
        record: fixture["sequences"][SHANK3]
            .as_str()
            .expect("record")
            .to_string(),
        genome: fixture["sequences"]["NC_000022.11"]
            .as_str()
            .expect("genome")
            .to_string(),
    }
}

/// Every substitution over SHANK3's coding sequence against the codon table
/// above and the exon table of the fixture. One at a base the genome lacks is
/// refused, and so is one at the three bases before those: the genome's exon
/// ends there, and the record's 39 bases later.
#[test]
fn every_coding_substitution_of_shank3_has_its_codons_term() {
    let hdp = Provider::from_json_file(REAL);
    let mapper = VariantMapper::new(&hdp);
    let gene = shank3();
    let cds = &gene.record[gene.cds.0 as usize..=gene.cds.1 as usize];
    assert_eq!(cds.len(), 3 * 1807);
    let last = gene.exons.len() - 1;
    let beside_an_intron = |n: i32| {
        gene.exons
            .iter()
            .enumerate()
            .any(|(i, &((start, end), _))| {
                (i > 0 && (start..start + 3).contains(&n))
                    || (i < last && (end - 3..end).contains(&n))
            })
    };
    let mut failures = Vec::new();
    let (mut answered, mut refused) = (0, 0);
    for (at, was) in cds.char_indices() {
        let n = gene.cds.0 + at as i32;
        for alt in "ACGT".chars().filter(|&alt| alt != was) {
            let description = format!("{SHANK3}:c.{}{was}>{alt}", at + 1);
            let var = parse_hgvs_variant(&description).unwrap();
            let actual = mapper.consequence_terms(&var);
            if (gene.genome_lacks.start - 3..gene.genome_lacks.end).contains(&n) {
                refused += 1;
                if !matches!(
                    actual,
                    Err(HgvsError::NoConsequenceTerms {
                        refusal: Refusal::AlignmentGap,
                        ..
                    })
                ) {
                    failures.push(format!("{description}: {actual:?}, expected a refusal"));
                }
                continue;
            }
            answered += 1;
            let expected = with_splice_region(substitution_term(cds, at, alt), beside_an_intron(n));
            let actual: Vec<String> = match actual {
                Ok(terms) => terms.iter().map(ToString::to_string).collect(),
                Err(e) => vec![format!("error: {e}")],
            };
            if actual != expected {
                failures.push(format!("{description}: {actual:?}, expected {expected:?}"));
            }
        }
    }
    assert_eq!((answered, refused), (3 * (5421 - 42), 3 * 42));
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

/// Every substitution in the first and last 25 bases of each SHANK3 intron
/// against Ensembl's windows.
#[test]
fn every_substitution_beside_a_shank3_exon_has_its_windows_terms() {
    let hdp = Provider::from_json_file(REAL);
    let mapper = VariantMapper::new(&hdp);
    let gene = shank3();
    let mut failures = Vec::new();
    let mut checked = 0;
    for pair in gene.exons.windows(2) {
        let ((_, donor_end), (_, donor_last)) = pair[0];
        let ((acceptor_start, _), (acceptor_first, _)) = pair[1];
        assert!(
            acceptor_first - donor_last > 60,
            "an intron of sixty bases or more"
        );
        for offset in (1..=25).chain(-25..=-1) {
            let (border, g) = if offset > 0 {
                (donor_end - 1, donor_last + offset)
            } else {
                (acceptor_start, acceptor_first + offset)
            };
            let was = gene.genome.as_bytes()[g as usize] as char;
            for alt in "ACGT".chars().filter(|&alt| alt != was) {
                let description = format!(
                    "{SHANK3}:c.{}{offset:+}{was}>{alt}",
                    coding_position(border, gene.cds)
                );
                let var = parse_hgvs_variant(&description).unwrap();
                let actual: Vec<String> = match mapper.consequence_terms(&var) {
                    Ok(terms) => terms.iter().map(ToString::to_string).collect(),
                    Err(e) => vec![format!("error: {e}")],
                };
                checked += 1;
                if actual != intron_substitution_terms(offset) {
                    failures.push(format!(
                        "{description}: {actual:?}, expected {:?}",
                        intron_substitution_terms(offset)
                    ));
                }
            }
        }
    }
    assert_eq!(checked, 22 * 50 * 3);
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}
