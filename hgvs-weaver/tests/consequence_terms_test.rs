//! The consequence terms of a change on a transcript: one case per term and
//! per refusal, on a synthetic three-exon transcript and its twin on the
//! minus strand. The expected terms are worked out from the record below and
//! Ensembl's definitions of the terms, most severe first, and where weaver
//! reads a change otherwise than Ensembl, from the choice `choices.md`
//! records.

mod support;

use std::collections::BTreeMap;

use hgvs_weaver::consequence::Refusal;
use hgvs_weaver::coords::{GenomicPos, TranscriptPos};
use hgvs_weaver::data::{CdsStart, DataProvider, ExonData, Strand, TranscriptData};
use hgvs_weaver::error::HgvsError;
use hgvs_weaver::mapper::VariantMapper;
use hgvs_weaver::parse_hgvs_variant;
use support::{exon, single_exon_transcript, transcript, Provider};

/// The record: a 5'UTR of six (c.-6 to c.-1), the codons `ATG AAA CTG GCC TAT
/// CGC GAG CAG TAA` (c.1 to c.27; Met Lys Leu Ala Tyr Arg Glu Gln Ter) and a
/// 3'UTR of ten (c.*1 to c.*10). Three exons: c.-6 to c.7, c.8 to c.21 and
/// c.22 to c.*10, so the codon `CTG` is split by the first intron.
const RECORD: &str = "GGCACCATGAAACTGGCCTATCGCGAGCAGTAACCGTTGACAT";
/// Forty bases each; `+1` to `+12` read `GTAAGTCCATTC` and `GTGAGTATCCAG`,
/// and `-1` back to `-18` read `GACATTTTCTCTTTTCCA` and `GACGTTTCTCTCTTTCCA`.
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

/// `length` bases in which no base equals its neighbour and none recurs four
/// bases on, so that no deletion of one or of four of them can be shifted.
fn flank(length: usize) -> String {
    (0..length)
        .map(|i| ['A', 'C', 'G', 'T'][(i + i / 4) % 4])
        .collect()
}

/// Exon 1 at genome [5010, 5023), exon 2 at [5063, 5077), exon 3 at
/// [5117, 5133), between two flanks of 5,010 bases.
fn plus_genome() -> String {
    let flank = flank(FLANK_BASES);
    format!(
        "{flank}{}{INTRON_1}{}{INTRON_2}{}{flank}",
        &RECORD[..13],
        &RECORD[13..27],
        &RECORD[27..]
    )
}

/// [`plus_genome`] with flanks that repeat the record's ends: `GCGGGG`
/// before a record that starts `GG`, and `ATATAT` after one that ends `ACAT`.
fn repeat_flank_genome() -> String {
    let genome = plus_genome();
    format!(
        "{}GCGGGG{}ATATAT{}",
        &genome[..5004],
        &genome[5010..5133],
        &genome[5139..]
    )
}

fn plus_exons() -> Vec<ExonData> {
    vec![
        exon((0, 13), (5010, 5022), Strand::Plus),
        exon((13, 27), (5063, 5076), Strand::Plus),
        exon((27, 43), (5117, 5132), Strand::Plus),
    ]
}

fn minus_exons() -> Vec<ExonData> {
    vec![
        exon((0, 13), (5120, 5132), Strand::Minus),
        exon((13, 27), (5066, 5079), Strand::Minus),
        exon((27, 43), (5010, 5025), Strand::Minus),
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

/// The record's three exons with an intron of thirteen bases and one of
/// fourteen between them: exon 1 at [100, 113), exon 2 at [126, 140), exon 3
/// at [154, 170).
fn short_intron_genome() -> String {
    format!(
        "{}{}GTAAGTCTCTCAG{}GTAAGTCTTCTCAG{}{}",
        flank(100),
        &RECORD[..13],
        &RECORD[13..27],
        &RECORD[27..],
        flank(100)
    )
}

/// The transcripts of the cases below.
///
/// - `NM_F.1` is the record on the plus strand of `NC_000099.1`; `NM_R.1` is
///   it on the minus strand of `NC_000098.1`, the other strand of the same
///   genome; `NR_F.1` is it as a non-coding transcript; `NM_FL.1` is it on
///   `NC_000094.1`, whose flanks repeat its first and last bases.
/// - Three records differ from the genome in exon 2 and keep a whole coding
///   sequence. `NM_GI.1` carries three bases the genome lacks, c.15 to c.17
///   (cigar `7=3I7=`), reading `... GCC TAC CCT CGC GAG CAG TAA`. `NM_GD.1`
///   lacks three genome bases between c.14 and c.15 (cigar `7=3D4=`), reading
///   `... GCC TAC GAG CAG TAA`. `NM_LI.1` starts exon 2 with three bases the
///   genome lacks, c.8 to c.10 (cigar `3I14=`), reading `ATG AAA CCC CTG ...`,
///   so c.11 is the fourth base of the exon and the first of its genomic
///   span. `NM_MM.1` differs from the genome in one base of exon 2, c.16,
///   with no gap (cigar `8=1X5=`).
/// - `NM_E1.1` is the record with c.8 as an exon of one base. `NM_S.1` is it
///   on `NC_000097.1`, with an intron of thirteen bases and one of fourteen.
/// - `NM_INT.1` is `NM_F.1` with a first codon at which translation does not
///   start; `NM_OPEN.1` is it with a CDS open at its 3' end and `NM_OPEN5.1`
///   with one open at its 5' end; `NM_NS3.1` is it with a CDS declared to end
///   at `CAG`, c.24; `NM_U.1` is the record placed on no genome.
/// - One-exon records, each on a genome with no bases around it:
///   `NM_020451.2`, SEPN1's, whose codon 127, c.379 to c.381, is a
///   selenocysteine `TGA`; `NM_RT.1`, `ATG AAA TAG CTG GCC TAA`, which reads
///   through a `TAG`; `NM_NS.1`, declared as `ATG AAA CTG GCC CCC`, with no
///   stop codon; `NM_SF.1`, `ATG AAA CTG AAC TAA` followed by `CTAA`;
///   `NM_TT.1`, `GCC` then `ATG AAA TAT TAA` then `CCG`; `NM_B.1`, whose
///   start codon and stop codon each stand in a repeat, `GGC ATG AAA` then
///   `ATG ATG AAA CTG GCC TAA` then `TAA AAA CCG TT`; `NM_G.1`, `GCCATGA`
///   then `ATG AAA CTG GCC TAA` then `CCG`; `NM_K.1`, `GCCA` then
///   `ATG AAA CTG TAA` then `CCG`; `NM_NOUTR.1`, `ATG AAA CTG GCC TAA` and
///   nothing else. `NM_BADEND.1` and `NM_BADORD.1` are that record with a CDS
///   declared past its last base, and one that ends before it starts.
fn provider() -> Provider {
    let cds = Some((6, 32));
    let real = Provider::from_json_file("../tests/data/real_data.json");
    let sepn1 = real.sequences()["NM_020451.2"].len() as i32;
    let one_exon = |ac: &str, cds: (i32, i32), length: i32| {
        single_exon_transcript(
            ac,
            "NC_PLACEHOLDER.1",
            0,
            Strand::Plus,
            cds.0,
            cds.1,
            length,
        )
    };
    let on_plus = |ac: &str, cds: Option<(i32, i32)>, exons: Vec<ExonData>| {
        transcript(ac, "NC_000099.1", Strand::Plus, cds, exons)
    };
    let mut half_declared = on_plus("NM_HALF.1", cds, plus_exons());
    half_declared.cds_end_index = None;
    real.sequence("NC_PLACEHOLDER.1", "")
        .transcript(one_exon("NM_020451.2", (55, 1827), sepn1))
        .sequence("NC_000099.1", &plus_genome())
        .sequence("NC_000098.1", &revcomp(&plus_genome()))
        .sequence("NC_000097.1", &short_intron_genome())
        .sequence("NM_F.1", RECORD)
        .transcript(on_plus("NM_F.1", cds, plus_exons()))
        .sequence("NC_000094.1", &repeat_flank_genome())
        .sequence("NM_FL.1", RECORD)
        .transcript(transcript(
            "NM_FL.1",
            "NC_000094.1",
            Strand::Plus,
            cds,
            plus_exons(),
        ))
        .sequence("NM_R.1", RECORD)
        .transcript(transcript(
            "NM_R.1",
            "NC_000098.1",
            Strand::Minus,
            cds,
            minus_exons(),
        ))
        .sequence("NR_F.1", RECORD)
        .transcript(on_plus("NR_F.1", None, plus_exons()))
        .sequence("NM_GI.1", &format!("{}CCC{}", &RECORD[..20], &RECORD[20..]))
        .transcript(on_plus(
            "NM_GI.1",
            Some((6, 35)),
            with_exon_2((13, 30), "7=3I7="),
        ))
        .sequence("NM_GD.1", &format!("{}{}", &RECORD[..20], &RECORD[23..]))
        .transcript(on_plus(
            "NM_GD.1",
            Some((6, 29)),
            with_exon_2((13, 24), "7=3D4="),
        ))
        .sequence("NM_LI.1", &format!("{}CCC{}", &RECORD[..13], &RECORD[13..]))
        .transcript(on_plus(
            "NM_LI.1",
            Some((6, 35)),
            with_exon_2((13, 30), "3I14="),
        ))
        .sequence("NM_GN.1", &format!("{}{}", &RECORD[..20], &RECORD[23..]))
        .transcript(on_plus(
            "NM_GN.1",
            Some((6, 29)),
            with_exon_2((13, 24), "7=3N4="),
        ))
        .sequence("NM_GS.1", &format!("{}CCC{}", &RECORD[..13], &RECORD[13..]))
        .transcript(on_plus(
            "NM_GS.1",
            Some((6, 35)),
            with_exon_2((13, 30), "3S14="),
        ))
        .sequence("NM_MM.1", &format!("{}A{}", &RECORD[..21], &RECORD[22..]))
        .transcript(on_plus("NM_MM.1", cds, with_exon_2((13, 27), "8=1X5=")))
        .sequence("NM_E1.1", RECORD)
        .transcript(on_plus(
            "NM_E1.1",
            cds,
            vec![
                exon((0, 13), (5010, 5022), Strand::Plus),
                exon((13, 14), (5063, 5063), Strand::Plus),
                exon((14, 43), (5104, 5132), Strand::Plus),
            ],
        ))
        .sequence("NM_S.1", RECORD)
        .transcript(transcript(
            "NM_S.1",
            "NC_000097.1",
            Strand::Plus,
            cds,
            vec![
                exon((0, 13), (100, 112), Strand::Plus),
                exon((13, 27), (126, 139), Strand::Plus),
                exon((27, 43), (154, 169), Strand::Plus),
            ],
        ))
        .sequence("NM_INT.1", RECORD)
        .transcript(on_plus("NM_INT.1", cds, plus_exons()).with_cds_start(CdsStart::Internal))
        .sequence("NM_OPEN.1", RECORD)
        .transcript(on_plus("NM_OPEN.1", cds, plus_exons()).with_cds_end_open(true))
        .sequence("NM_OPEN5.1", RECORD)
        .transcript(on_plus("NM_OPEN5.1", cds, plus_exons()).with_cds_start(CdsStart::Open))
        .sequence("NM_NS3.1", RECORD)
        .transcript(on_plus("NM_NS3.1", Some((6, 29)), plus_exons()))
        .sequence("NM_U.1", RECORD)
        .transcript(TranscriptData::unplaced(
            "NM_U.1",
            "TEST",
            cds.map(|(s, e)| (TranscriptPos(s), TranscriptPos(e))),
        ))
        .sequence("NM_RT.1", "ATGAAATAGCTGGCCTAACCGTTG")
        .transcript(one_exon("NM_RT.1", (0, 17), 24))
        .sequence("NM_NS.1", "ATGAAACTGGCCCCCTAACCGTTG")
        .transcript(one_exon("NM_NS.1", (0, 14), 24))
        .sequence("NM_SF.1", "ATGAAACTGAACTAACTAACCG")
        .transcript(one_exon("NM_SF.1", (0, 14), 22))
        .sequence("NM_TT.1", "GCCATGAAATATTAACCG")
        .transcript(one_exon("NM_TT.1", (3, 14), 18))
        .sequence("NM_K.1", "GCCAATGAAACTGTAACCG")
        .transcript(one_exon("NM_K.1", (4, 15), 19))
        .sequence("NM_B.1", "GGCATGAAAATGATGAAACTGGCCTAATAAAAAACCGTT")
        .transcript(one_exon("NM_B.1", (9, 26), 39))
        .sequence("NM_G.1", "GCCATGAATGAAACTGGCCTAACCG")
        .transcript(one_exon("NM_G.1", (7, 21), 25))
        .sequence("NM_NOUTR.1", "ATGAAACTGGCCTAA")
        .transcript(one_exon("NM_NOUTR.1", (0, 14), 15))
        .sequence("NM_BADEND.1", "ATGAAACTGGCCTAA")
        .transcript(one_exon("NM_BADEND.1", (0, 15), 15))
        .sequence("NM_BADORD.1", "ATGAAACTGGCCTAA")
        .transcript(one_exon("NM_BADORD.1", (9, 3), 15))
        .sequence("NM_HALF.1", RECORD)
        .transcript(half_declared)
        .sequence("NC_012920.1", &plus_genome())
        .sequence("NM_MT.1", RECORD)
        .transcript(transcript(
            "NM_MT.1",
            "NC_012920.1",
            Strand::Plus,
            cds,
            plus_exons(),
        ))
}

/// The terms of `description`, or the refusal's name, or `error: ` and the
/// error.
fn answer(mapper: &VariantMapper, description: &str) -> String {
    let var = parse_hgvs_variant(description).unwrap_or_else(|e| panic!("{description}: {e}"));
    match mapper.consequence_terms(&var) {
        Ok(terms) => terms
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(","),
        Err(HgvsError::NoConsequenceTerms { refusal, .. }) => format!("{refusal:?}"),
        Err(e) => format!("error: {e}"),
    }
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
    a_delins_that_writes_one_base_of_the_stop_codon_as_another_is_that_substitution:
        "NM_F.1:c.26_27delinsGA" => ["stop_retained_variant"];
    a_delins_of_as_many_bases_that_changes_a_residue_is_missense:
        "NM_F.1:c.13_14delinsGG" => ["missense_variant"];
    a_delins_that_writes_one_changed_base_among_kept_ones_is_read_at_that_base:
        "NM_F.1:c.14_19delinsGTCGCG" => ["missense_variant"];
    a_delins_that_writes_the_stop_codon_back_between_two_changes_leaves_it:
        "NM_F.1:c.24_*1delinsATAAT" =>
            ["splice_region_variant", "synonymous_variant", "3_prime_UTR_variant"];
    a_deletion_of_an_intron:
        "NM_F.1:c.7+1_8-1del" => [
            "splice_acceptor_variant", "splice_donor_variant", "splice_donor_5th_base_variant",
            "splice_polypyrimidine_tract_variant", "intron_variant"
        ];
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
    a_coding_sequence_that_ends_with_its_record_is_read:
        "NM_NOUTR.1:c.5A>C" => ["missense_variant"];

    a_deletion_of_one_base_is_a_frameshift:
        "NM_F.1:c.14del" => ["frameshift_variant"];
    a_deletion_in_a_repeat_is_read_at_its_last_position:
        "NM_F.1:c.16_17del" => ["frameshift_variant", "splice_region_variant"];
    the_same_deletion_written_at_the_repeats_last_position:
        "NM_F.1:c.18_19del" => ["frameshift_variant", "splice_region_variant"];
    the_same_deletion_written_as_a_delins:
        "NM_F.1:c.16_18delinsC" => ["frameshift_variant", "splice_region_variant"];
    a_frameshift_that_changes_the_last_residue_and_keeps_the_stop_codons_bases:
        "NM_F.1:c.23del" => ["frameshift_variant", "splice_region_variant"];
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

    a_deletion_in_the_5_utr_that_no_spelling_brings_to_the_start_codon:
        "NM_F.1:c.-4_-3del" => ["5_prime_UTR_variant"];
    an_insertion_in_the_5_utr_that_no_spelling_brings_to_the_start_codon:
        "NM_F.1:c.-3_-2insG" => ["5_prime_UTR_variant"];
    a_deletion_in_the_3_utr_that_no_spelling_brings_to_the_stop_codon:
        "NM_F.1:c.*2_*3del" => ["3_prime_UTR_variant"];
    an_insertion_in_the_3_utr_that_no_spelling_brings_to_the_stop_codon:
        "NM_F.1:c.*2_*3insA" => ["3_prime_UTR_variant"];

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
        "NM_F.1:c.7+2_7+6del" =>
            ["splice_donor_variant", "splice_donor_5th_base_variant", "intron_variant"];
    an_insertion_between_the_two_donor_bases_is_the_splice_donor:
        "NM_F.1:c.7+1_7+2insA" => ["splice_donor_variant"];
    an_insertion_after_the_two_donor_bases_is_in_the_splice_region:
        "NM_F.1:c.7+2_7+3insC" => ["splice_region_variant", "intron_variant"];
    an_insertion_inside_the_donor_region:
        "NM_F.1:c.7+4_7+5insC" => ["splice_donor_region_variant", "intron_variant"];
    an_insertion_before_the_two_acceptor_bases_is_in_the_splice_region:
        "NM_F.1:c.8-3_8-2insT" =>
            ["splice_region_variant", "splice_polypyrimidine_tract_variant", "intron_variant"];
    an_insertion_between_the_two_acceptor_bases_is_the_splice_acceptor:
        "NM_F.1:c.8-2_8-1insC" => ["splice_acceptor_variant"];
    a_duplication_in_an_intron_whose_every_position_is_only_intronic:
        "NM_F.1:c.7+9_7+10dup" => ["intron_variant"];
    a_delins_in_an_intron_is_read_at_the_base_it_changes:
        "NM_F.1:c.7+1_7+3delinsGTC" => ["splice_donor_region_variant", "intron_variant"];
    a_delins_in_an_intron_that_writes_the_fifth_base_back_leaves_it:
        "NM_F.1:c.7+4_7+6delinsCGC" => ["splice_donor_region_variant", "intron_variant"];
    an_inversion_in_an_intron_is_read_at_the_base_it_changes:
        "NM_F.1:c.7+2_7+4inv" => ["splice_donor_region_variant", "intron_variant"];
    an_intron_of_a_non_coding_transcript:
        "NR_F.1:n.13+9A>G" => ["intron_variant", "non_coding_transcript_variant"];
    a_splice_donor_of_a_non_coding_transcript:
        "NR_F.1:n.13+1G>A" => ["splice_donor_variant", "non_coding_transcript_variant"];
    an_intron_of_fourteen_bases_is_read_from_both_its_ends:
        "NM_S.1:c.21+1G>A" => ["splice_donor_variant", "splice_polypyrimidine_tract_variant"];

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
        "NM_R.1:c.7+2_7+3insC" => ["splice_region_variant", "intron_variant"];
    on_the_minus_strand_a_delins_in_an_intron_is_read_at_the_base_it_changes:
        "NM_R.1:c.7+1_7+3delinsGTC" => ["splice_donor_region_variant", "intron_variant"];
    on_the_minus_strand_a_change_before_the_transcript_is_upstream:
        "NM_R.1:c.-6-100del" => ["upstream_gene_variant"];
    on_the_minus_strand_a_change_after_the_transcript_is_downstream:
        "NM_R.1:c.*10+100del" => ["downstream_gene_variant"];

    an_intron_of_a_transcript_whose_cds_is_open_at_an_end:
        "NM_OPEN.1:c.7+1G>A" => ["splice_donor_variant"];
    the_5_utr_of_a_transcript_whose_cds_is_open_at_its_other_end:
        "NM_OPEN.1:c.-3A>G" => ["5_prime_UTR_variant"];
    the_flank_of_a_transcript_whose_cds_is_open_at_an_end:
        "NM_OPEN.1:c.-6-100del" => ["upstream_gene_variant"];
    the_3_utr_of_a_transcript_whose_cds_is_open_at_its_other_end:
        "NM_OPEN5.1:c.*5T>C" => ["3_prime_UTR_variant"];
    the_5_utr_of_a_transcript_whose_cds_has_no_stop_codon:
        "NM_NS3.1:c.-3A>G" => ["5_prime_UTR_variant"];
    an_intron_of_a_transcript_whose_cds_has_no_stop_codon:
        "NM_NS3.1:c.7+1G>A" => ["splice_donor_variant"];

    a_base_of_another_exon_than_the_one_aligned_with_a_gap:
        "NM_GI.1:c.5A>G" => ["missense_variant", "splice_region_variant"];
    a_base_the_record_and_the_genome_differ_in_is_read_on_the_record:
        "NM_MM.1:c.16A>C" => ["missense_variant"];
    an_intron_base_beside_an_exon_aligned_with_a_gap:
        "NM_GI.1:c.8-1G>A" => ["splice_acceptor_variant"];
}

is_refused! {
    a_deletion_from_an_exon_into_its_intron:
        "NM_F.1:c.6_7+2del" => AcrossExonBorder;
    a_deletion_from_an_intron_into_its_exon:
        "NM_F.1:c.8-2_9del" => AcrossExonBorder;
    an_insertion_between_an_exons_last_base_and_the_intron:
        "NM_F.1:c.7_7+1insA" => AcrossExonBorder;
    the_same_insertion_written_as_a_delins_of_the_exons_last_base:
        "NM_F.1:c.7delinsCA" => AcrossExonBorder;
    an_insertion_between_the_last_base_of_one_exon_and_the_first_of_the_next:
        "NM_F.1:c.7_8insA" => AcrossExonBorder;
    an_insertion_before_an_exons_first_base_written_as_a_delins_of_it:
        "NM_F.1:c.8delinsAT" => AcrossExonBorder;
    a_duplication_of_an_exons_last_base:
        "NM_F.1:c.7dup" => AcrossExonBorder;
    a_duplication_of_an_exons_last_base_that_the_intron_starts_with:
        "NM_F.1:c.21dup" => AcrossExonBorder;
    the_same_duplication_written_on_the_introns_first_base:
        "NM_F.1:c.21+1dup" => AcrossExonBorder;
    an_insertion_of_the_introns_first_base_at_the_border:
        "NM_F.1:c.7_7+1insG" => AcrossExonBorder;
    the_same_insertion_written_as_a_duplication_of_the_introns_first_base:
        "NM_F.1:c.7+1dup" => AcrossExonBorder;
    an_insertion_of_the_introns_last_base_before_it:
        "NM_F.1:c.8-2_8-1insG" => AcrossExonBorder;
    the_same_insertion_written_as_a_duplication_of_the_introns_last_base:
        "NM_F.1:c.8-1dup" => AcrossExonBorder;
    a_deletion_of_an_exons_last_base_that_the_intron_starts_with:
        "NM_F.1:c.21del" => AcrossExonBorder;
    a_deletion_of_bases_of_two_exons:
        "NM_F.1:c.5_9del" => AcrossExonBorder;
    a_delins_that_changes_bases_of_two_exons:
        "NM_F.1:c.7_8delinsGA" => AcrossExonBorder;
    a_delins_over_an_exon_junction_that_writes_one_base_anew:
        "NM_F.1:c.6_8delinsGCT" => AcrossExonBorder;
    a_delins_over_an_exon_junction_that_writes_its_bases_back:
        "NM_F.1:c.6_8delinsACT" => AcrossExonBorder;
    an_inversion_over_an_exon_junction:
        "NM_F.1:c.6_9inv" => AcrossExonBorder;
    a_refused_description_is_given_back_with_its_gene_symbol:
        "NM_F.1(GENE):c.7_8delinsGA" => AcrossExonBorder;
    a_deletion_of_bases_of_three_exons:
        "NM_F.1:c.5_23del" => WholeExon;
    a_duplication_of_the_transcripts_last_base:
        "NM_F.1:c.*10dup" => AcrossExonBorder;
    a_duplication_of_a_whole_exon_and_bases_beside_it:
        "NM_F.1:c.7_22dup" => AcrossExonBorder;
    a_duplication_of_an_introns_first_two_bases:
        "NM_F.1:c.7+1_7+2dup" => AcrossExonBorder;
    a_duplication_of_an_introns_last_bases:
        "NM_F.1:c.8-3_8-1dup" => AcrossExonBorder;
    a_deletion_of_exactly_one_exon:
        "NM_F.1:c.8_21del" => WholeExon;
    a_deletion_from_one_intron_to_the_next:
        "NM_F.1:c.7+5_22-5del" => WholeExon;
    a_change_in_an_intron_of_thirteen_bases:
        "NM_S.1:c.7+1G>A" => ShortIntron;
    a_change_in_the_exon_bases_before_an_intron_of_thirteen_bases:
        "NM_S.1:c.6A>C" => ShortIntron;
    a_change_in_the_exon_bases_after_an_intron_of_thirteen_bases:
        "NM_S.1:c.9G>A" => ShortIntron;
    a_deletion_in_an_intron_that_could_be_written_on_the_donor_or_past_it:
        "NM_F.1:c.7+2_7+5del" => PositionsDiffer;
    an_insertion_in_an_intron_that_could_be_written_in_two_windows:
        "NM_F.1:c.7+2_7+3insA" => PositionsDiffer;
    an_insertion_that_could_be_written_5000_or_5001_bases_before_the_transcript:
        "NM_F.1:c.-6-5001_-6-5000insA" => PositionsDiffer;
    a_delins_from_the_5_utr_that_leaves_the_start_codon_and_changes_a_coding_base:
        "NM_F.1:c.-3_7delinsTCCATGAAAT" => AcrossStartCodon;
    a_delins_of_as_many_bases_that_changes_the_5_utr_and_the_start_codon:
        "NM_F.1:c.-1_1delinsTG" => AcrossStartCodon;
    a_delins_of_two_bases_of_the_start_codon_by_two_others:
        "NM_F.1:c.1_2delinsCC" => AcrossStartCodon;
    a_delins_of_as_many_bases_that_changes_the_start_codon_and_the_next_codon:
        "NM_F.1:c.3_4delinsCC" => AcrossStartCodon;
    a_deletion_inside_the_start_codon:
        "NM_F.1:c.2del" => AcrossStartCodon;
    a_deletion_from_the_5_utr_into_the_start_codon:
        "NM_F.1:c.-2_2del" => AcrossStartCodon;
    a_deletion_that_ends_at_the_base_before_the_start_codon:
        "NM_F.1:c.-3_-1del" => AcrossStartCodon;
    a_deletion_that_starts_at_the_base_after_the_start_codon:
        "NM_F.1:c.4del" => AcrossStartCodon;
    the_same_deletion_written_further_along_its_run:
        "NM_F.1:c.6del" => AcrossStartCodon;
    an_insertion_between_the_5_utr_and_the_start_codon:
        "NM_F.1:c.-1_1insGCC" => AcrossStartCodon;
    an_insertion_of_the_start_codons_first_base_before_it:
        "NM_F.1:c.-1_1insA" => AcrossStartCodon;
    the_same_insertion_written_as_a_duplication_of_that_base:
        "NM_F.1:c.1dup" => AcrossStartCodon;
    on_the_minus_strand_the_same_duplication:
        "NM_R.1:c.1dup" => AcrossStartCodon;
    a_duplication_of_the_bases_before_the_start_codon:
        "NM_F.1:c.-3_-1dup" => AcrossStartCodon;
    a_duplication_of_the_start_codon:
        "NM_K.1:c.1_3dup" => AcrossStartCodon;
    a_duplication_from_the_5_utr_past_the_start_codon:
        "NM_F.1:c.-2_5dup" => AcrossStartCodon;
    a_deletion_of_the_base_before_a_start_codon_that_begins_with_the_same_base:
        "NM_K.1:c.-1del" => AcrossStartCodon;
    a_deletion_from_the_5_utr_into_a_first_codon_that_does_not_initiate:
        "NM_INT.1:c.-2_2del" => AcrossStartCodon;
    an_insertion_before_a_first_codon_that_does_not_initiate:
        "NM_INT.1:c.-1_1insGCC" => AcrossStartCodon;
    a_deletion_inside_the_stop_codon:
        "NM_F.1:c.26del" => AcrossStopCodon;
    a_deletion_into_the_stop_codon_that_leaves_the_last_residue:
        "NM_F.1:c.24_26del" => AcrossStopCodon;
    a_deletion_of_the_last_codon_that_could_be_written_into_the_stop_codon:
        "NM_TT.1:c.7_9del" => AcrossStopCodon;
    a_deletion_from_the_stop_codon_into_the_3_utr:
        "NM_F.1:c.26_*2del" => AcrossStopCodon;
    an_insertion_between_the_last_codon_and_the_stop_codon:
        "NM_F.1:c.24_25insT" => AcrossStopCodon;
    a_codon_inserted_between_the_last_codon_and_the_stop_codon:
        "NM_F.1:c.24_25insTGG" => AcrossStopCodon;
    a_duplication_in_the_stop_codon:
        "NM_F.1:c.25dup" => AcrossStopCodon;
    an_insertion_that_makes_the_stop_codon_another_stop_codon:
        "NM_F.1:c.25_26insAG" => AcrossStopCodon;
    an_insertion_between_the_stop_codon_and_the_3_utr:
        "NM_F.1:c.27_*1insA" => AcrossStopCodon;
    the_same_insertion_written_as_a_duplication_of_the_stop_codons_last_base:
        "NM_F.1:c.27dup" => AcrossStopCodon;
    a_delins_of_the_base_before_the_stop_codon_by_more_bases:
        "NM_F.1:c.24delinsATAAT" => AcrossStopCodon;
    an_insertion_in_the_last_codon_that_makes_a_stop_and_leaves_the_protein:
        "NM_F.1:c.23_24insATAA" => AcrossStopCodon;
    an_insertion_in_frame_in_the_last_codon_that_makes_a_stop_and_leaves_the_protein:
        "NM_F.1:c.23_24insATAACC" => AcrossStopCodon;
    a_frameshift_that_leaves_the_protein_as_it_was:
        "NM_SF.1:c.9_12del" => AcrossStopCodon;
    a_frameshift_that_changes_the_last_residue_and_removes_a_base_of_the_stop_codon:
        "NM_F.1:c.23_26del" => AcrossStopCodon;
    a_frameshift_from_the_last_codon_through_the_stop_codon_into_the_3_utr:
        "NM_F.1:c.23_*2del" => AcrossStopCodon;
    a_deletion_in_frame_that_changes_the_last_residue_and_loses_the_stop:
        "NM_F.1:c.22_27del" => AcrossStopCodon;
    a_delins_of_as_many_bases_that_changes_the_last_residue_and_loses_the_stop:
        "NM_F.1:c.23_25delinsTTC" => AcrossStopCodon;
    a_delins_of_as_many_bases_that_changes_the_last_residue_and_makes_the_stop_another_stop:
        "NM_F.1:c.24_26delinsCTG" => AcrossStopCodon;
    a_delins_of_two_bases_of_the_stop_codon_by_two_others:
        "NM_F.1:c.26_27delinsGG" => AcrossStopCodon;
    a_base_the_genome_lacks:
        "NM_GI.1:c.15C>G" => AlignmentGap;
    a_base_of_an_exon_that_carries_bases_the_genome_lacks:
        "NM_GI.1:c.12C>T" => AlignmentGap;
    a_base_of_an_exon_that_lacks_bases_of_the_genome:
        "NM_GD.1:c.12C>T" => AlignmentGap;
    a_base_of_an_exon_that_starts_with_bases_the_genome_lacks:
        "NM_LI.1:c.17A>G" => AlignmentGap;
    a_deletion_in_an_intron_that_could_be_written_into_an_exon_aligned_with_a_gap:
        "NM_GI.1:c.24+1del" => AlignmentGap;
    a_deletion_either_side_of_bases_the_transcript_lacks:
        "NM_GD.1:c.14_15del" => AlignmentGap;
    an_insertion_written_over_bases_the_genome_lacks:
        "NM_GI.1:c.14_18insA" => AlignmentGap;
    a_base_beside_an_exon_border_on_the_genome_and_not_on_the_record:
        "NM_LI.1:c.11T>C" => AlignmentGap;
    a_base_of_an_exon_aligned_with_skipped_genome_bases:
        "NM_GN.1:c.15delinsA" => AlignmentGap;
    a_base_of_an_exon_aligned_with_clipped_record_bases:
        "NM_GS.1:c.8C>A" => AlignmentGap;
    a_coding_change_on_a_transcript_of_the_mitochondrial_genome:
        "NM_MT.1:c.14A>G" => MitochondrialTranscript;
    an_intron_change_on_a_transcript_of_the_mitochondrial_genome:
        "NM_MT.1:c.7+1G>A" => MitochondrialTranscript;
    a_coding_change_where_the_reference_reads_through_a_stop_that_is_not_tga:
        "NM_RT.1:c.4A>G" => ReadThroughStop;
    a_coding_change_on_a_cds_open_at_an_end:
        "NM_OPEN.1:c.14A>G" => OpenCds;
    a_position_numbered_from_the_open_end_of_a_cds:
        "NM_OPEN.1:c.*5T>C" => OpenCds;
    a_position_numbered_from_the_open_start_of_a_cds:
        "NM_OPEN5.1:c.14A>G" => OpenCds;
    an_intronic_position_numbered_from_the_open_start_of_a_cds:
        "NM_OPEN5.1:c.7+1G>A" => OpenCds;
    a_change_before_a_first_codon_that_does_not_initiate:
        "NM_INT.1:c.-3_-2insG" => OpenCds;
    a_coding_change_on_a_cds_declared_to_end_at_a_codon_that_is_not_a_stop:
        "NM_NS.1:c.10G>A" => NoStopCodon;
    a_change_after_a_cds_declared_to_end_at_a_codon_that_is_not_a_stop:
        "NM_NS3.1:c.*5C>G" => NoStopCodon;
    a_change_5001_bases_before_the_transcript:
        "NM_F.1:c.-6-5001del" => BeyondFlank;
    a_change_5001_bases_after_the_transcript:
        "NM_F.1:c.*10+5001del" => BeyondFlank;
    an_insertion_with_a_base_5001_before_the_transcript_beside_it:
        "NM_F.1:c.-6-5001_-6-5000insC" => BeyondFlank;
    a_cis_allele:
        "NM_F.1:c.[14A>G;15T>C]" => CisAllele;
}

/// The names a store may give the human mitochondrial genome. By the
/// standard code `c.9G>A`, `TGG` to `TGA`, would be `stop_gained`; the
/// mitochondrion reads `TGA` as tryptophan.
#[test]
fn a_transcript_on_the_mitochondrial_genome_is_refused_under_each_of_its_names() {
    for genome in [
        "MT",
        "chrM",
        "chrMT",
        "M",
        "NC_012920",
        "NC_012920.1",
        "NC_001807.4",
    ] {
        let hdp = Provider::new()
            .sequence(genome, "ATGAAATGGAGCATATAACCG")
            .sequence("NM_MTG.1", "ATGAAATGGAGCATATAACCG")
            .transcript(single_exon_transcript(
                "NM_MTG.1",
                genome,
                0,
                Strand::Plus,
                0,
                17,
                21,
            ));
        assert_eq!(
            answer(&VariantMapper::new(&hdp), "NM_MTG.1:c.9G>A"),
            "MitochondrialTranscript",
            "placed on {genome}"
        );
    }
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

/// One test per case: a description or a transcript model that is wrong, for
/// the reason the message gives.
macro_rules! is_a_validation_error {
    ($($name:ident: $hgvs:literal => $why:literal;)*) => {$(
        #[test]
        fn $name() {
            match terms($hgvs) {
                Err(HgvsError::ValidationError(message)) => {
                    assert!(message.contains($why), "{message}");
                }
                other => panic!("{}: {other:?}", $hgvs),
            }
        }
    )*};
}

is_a_validation_error! {
    an_insertion_between_bases_that_are_not_neighbours:
        "NM_F.1:c.13_15insA" => "not neighbours";
    a_position_too_large_to_count_from_the_start_codon:
        "NM_F.1:c.2147483647A>T" => "past the end of any sequence";
    a_position_too_large_to_count_from_the_stop_codon:
        "NM_F.1:c.*2147483647A>T" => "past the end of any sequence";
    a_cds_declared_past_the_last_base_of_its_record:
        "NM_BADEND.1:c.5A>C" => "does not lie in its record";
    a_cds_declared_to_end_before_it_starts:
        "NM_BADORD.1:c.1G>A" => "does not lie in its record";
    a_cds_declared_with_a_start_and_no_end:
        "NM_HALF.1:c.4A>G" => "does not lie in its record";
    an_intron_of_a_transcript_whose_cds_is_declared_with_a_start_and_no_end:
        "NM_HALF.1:c.7+1G>A" => "does not lie in its record";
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
                    with_splice_region(substitution_term(cds, at, alt), beside_an_intron(at + 1))
                        .join(",");
                let actual = answer(&mapper, &description);
                checked += 1;
                if actual != expected {
                    failures.push(format!("{description}: {actual}, expected {expected}"));
                }
            }
        }
    }
    assert_eq!(checked, 2 * 27 * 3);
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

const REAL: &str = "../tests/data/projection_reference_real.json";
const REAL_MINUS: &str = "../tests/data/minus_strand_reference_real.json";
/// SHANK3, on the plus strand of chromosome 22: 23 exons, a CDS of 1,807
/// codons, and 39 bases at the end of exon 11 that GRCh38 lacks.
const SHANK3: &str = "NM_001372044.2";
/// SHANK3's record on the other strand of the same window of chromosome 22
/// turned round: a transcript of the minus strand with bases its genome lacks.
const SHANK3_TURNED: &str = "NM_TURNED.1";
/// HBB, on the minus strand of chromosome 11: three exons and a CDS of 148
/// codons, each exon aligned to the genome base for base.
const HBB: &str = "NM_000518.5";

/// What a fixture says of a gene: its exons, its CDS as transcript indices,
/// its record, and the genome it is placed on.
struct Gene {
    accession: String,
    strand: Strand,
    exons: Vec<ExonData>,
    cds: (i32, i32),
    record: String,
    genome_accession: String,
    genome: String,
}

impl Gene {
    fn read(fixture: &str, accession: &str) -> Gene {
        let hdp = Provider::from_json_file(fixture);
        let model = hdp.get_transcript(accession, None).expect("a transcript");
        let placed = model.placed().expect("a placement");
        let index = |at: Option<TranscriptPos>| at.expect("a CDS").0;
        Gene {
            accession: accession.to_string(),
            strand: placed.strand,
            exons: placed.exons.clone(),
            cds: (index(model.cds_start_index), index(model.cds_end_index)),
            record: hdp.sequences()[accession].clone(),
            genome_accession: placed.reference_accession.clone(),
            genome: hdp.sequences()[&placed.reference_accession].clone(),
        }
    }

    /// The gene's record as `accession`, on the other strand of its genome
    /// turned round, `genome_accession`.
    fn turned(&self, accession: &str, genome_accession: &str) -> Gene {
        let length = self.genome.len() as i32;
        let strand = match self.strand {
            Strand::Plus => Strand::Minus,
            Strand::Minus => Strand::Plus,
        };
        Gene {
            accession: accession.to_string(),
            strand,
            exons: self
                .exons
                .iter()
                .map(|e| {
                    ExonData::new(
                        e.transcript_start,
                        e.transcript_end,
                        GenomicPos(length - 1 - e.reference_end.0),
                        GenomicPos(length - 1 - e.reference_start.0),
                        strand,
                        e.cigar.as_str(),
                    )
                })
                .collect(),
            cds: self.cds,
            record: self.record.clone(),
            genome_accession: genome_accession.to_string(),
            genome: revcomp(&self.genome),
        }
    }

    fn provider(&self) -> Provider {
        Provider::new()
            .sequence(&self.genome_accession, &self.genome)
            .sequence(&self.accession, &self.record)
            .transcript(transcript(
                &self.accession,
                &self.genome_accession,
                self.strand,
                Some(self.cds),
                self.exons.clone(),
            ))
    }

    /// The base, on the transcript's strand, `offset` bases into an intron:
    /// after the last base of exon `exon` for a positive offset, before its
    /// first base for a negative one.
    fn intron_base(&self, exon: usize, offset: i32) -> char {
        let (first, last) = (
            self.exons[exon].reference_start.0,
            self.exons[exon].reference_end.0,
        );
        let g = match (self.strand, offset > 0) {
            (Strand::Plus, true) => last + offset,
            (Strand::Plus, false) => first + offset,
            (Strand::Minus, true) => first - offset,
            (Strand::Minus, false) => last - offset,
        };
        let base = &self.genome[g as usize..=g as usize];
        match self.strand {
            Strand::Plus => base.to_string(),
            Strand::Minus => revcomp(base),
        }
        .chars()
        .next()
        .expect("a base")
    }
}

/// The transcript indices of SHANK3's record that the genome lacks.
/// Every substitution over the coding sequence of `gene`, against the codon
/// table above and the gene's exon table: how many are answered, how many
/// refused, and each that differs. One in an exon whose alignment has a gap
/// is refused as an alignment gap.
fn coding_substitutions(gene: &Gene) -> (usize, usize, Vec<String>) {
    let hdp = gene.provider();
    let mapper = VariantMapper::new(&hdp);
    let cds = &gene.record[gene.cds.0 as usize..=gene.cds.1 as usize];
    let last = gene.exons.len() - 1;
    let beside_an_intron = |n: i32| {
        gene.exons.iter().enumerate().any(|(i, e)| {
            let (start, end) = (e.transcript_start.0, e.transcript_end.0);
            (i > 0 && (start..start + 3).contains(&n)) || (i < last && (end - 3..end).contains(&n))
        })
    };
    let in_a_gapped_exon = |n: i32| {
        gene.exons.iter().any(|e| {
            e.cigar.contains(['I', 'D']) && (e.transcript_start.0..e.transcript_end.0).contains(&n)
        })
    };
    let mut failures = Vec::new();
    let (mut answered, mut refused) = (0, 0);
    for (at, was) in cds.char_indices() {
        let n = gene.cds.0 + at as i32;
        for alt in "ACGT".chars().filter(|&alt| alt != was) {
            let description = format!("{}:c.{}{was}>{alt}", gene.accession, at + 1);
            let actual = answer(&mapper, &description);
            let expected = if in_a_gapped_exon(n) {
                refused += 1;
                "AlignmentGap".to_string()
            } else {
                answered += 1;
                with_splice_region(substitution_term(cds, at, alt), beside_an_intron(n)).join(",")
            };
            if actual != expected {
                failures.push(format!("{description}: {actual}, expected {expected}"));
            }
        }
    }
    (answered, refused, failures)
}

#[test]
fn every_coding_substitution_of_shank3_has_its_codons_term() {
    let gene = Gene::read(REAL, SHANK3);
    let (answered, refused, failures) = coding_substitutions(&gene);
    assert_eq!((answered, refused), (3 * (5421 - 756), 3 * 756));
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

#[test]
fn every_coding_substitution_of_shank3_turned_to_the_minus_strand_has_its_codons_term() {
    let gene = Gene::read(REAL, SHANK3).turned(SHANK3_TURNED, "NC_000096.1");
    let (answered, refused, failures) = coding_substitutions(&gene);
    assert_eq!((answered, refused), (3 * (5421 - 756), 3 * 756));
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

#[test]
fn every_coding_substitution_of_hbb_on_the_minus_strand_has_its_codons_term() {
    let gene = Gene::read(REAL_MINUS, HBB);
    assert_eq!(gene.strand, Strand::Minus);
    let (answered, refused, failures) = coding_substitutions(&gene);
    assert_eq!((answered, refused), (3 * 444, 0));
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

/// Every substitution in the first and last 25 bases of each intron of
/// `gene`, against Ensembl's windows: how many were checked, and each that
/// differs.
fn substitutions_beside_exons(gene: &Gene) -> (usize, Vec<String>) {
    let hdp = gene.provider();
    let mapper = VariantMapper::new(&hdp);
    let mut failures = Vec::new();
    let mut checked = 0;
    for donor in 0..gene.exons.len() - 1 {
        let acceptor = donor + 1;
        let between = (gene.exons[acceptor].reference_start.0 - gene.exons[donor].reference_end.0)
            .max(gene.exons[donor].reference_start.0 - gene.exons[acceptor].reference_end.0);
        assert!(between > 60, "an intron of sixty bases or more");
        for offset in (1..=25).chain(-25..=-1) {
            let (exon, border) = if offset > 0 {
                (donor, gene.exons[donor].transcript_end.0 - 1)
            } else {
                (acceptor, gene.exons[acceptor].transcript_start.0)
            };
            let was = gene.intron_base(exon, offset);
            for alt in "ACGT".chars().filter(|&alt| alt != was) {
                let description = format!(
                    "{}:c.{}{offset:+}{was}>{alt}",
                    gene.accession,
                    coding_position(border, gene.cds)
                );
                let expected = intron_substitution_terms(offset).join(",");
                let actual = answer(&mapper, &description);
                checked += 1;
                if actual != expected {
                    failures.push(format!("{description}: {actual}, expected {expected}"));
                }
            }
        }
    }
    (checked, failures)
}

#[test]
fn every_substitution_beside_a_shank3_exon_has_its_windows_terms() {
    let (checked, failures) = substitutions_beside_exons(&Gene::read(REAL, SHANK3));
    assert_eq!(checked, 22 * 50 * 3);
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

#[test]
fn every_substitution_beside_an_exon_of_shank3_turned_to_the_minus_strand_has_its_windows_terms() {
    let gene = Gene::read(REAL, SHANK3).turned(SHANK3_TURNED, "NC_000096.1");
    let (checked, failures) = substitutions_beside_exons(&gene);
    assert_eq!(checked, 22 * 50 * 3);
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

#[test]
fn every_substitution_beside_an_hbb_exon_on_the_minus_strand_has_its_windows_terms() {
    let gene = Gene::read(REAL_MINUS, HBB);
    assert_eq!(gene.strand, Strand::Minus);
    let (checked, failures) = substitutions_beside_exons(&gene);
    assert_eq!(checked, 2 * 50 * 3);
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

/// The position on the record in three exons of the base at index `g` of its
/// genome: a `c.` position, or an `n.` position on the non-coding record.
fn position_on_f(g: usize, coding: bool) -> String {
    let at = |n: usize| match coding {
        true => coding_position(n as i32, (6, 32)),
        false => format!("{}", n + 1),
    };
    match g {
        ..=5009 => format!("{}-{}", at(0), 5010 - g),
        5010..=5022 => at(g - 5010),
        5023..=5042 => format!("{}+{}", at(12), g - 5022),
        5043..=5062 => format!("{}-{}", at(13), 5063 - g),
        5063..=5076 => at(g - 5050),
        5077..=5096 => format!("{}+{}", at(26), g - 5076),
        5097..=5116 => format!("{}-{}", at(27), 5117 - g),
        5117..=5132 => at(g - 5090),
        _ => format!("{}+{}", at(42), g - 5132),
    }
}

/// The spellings of each change made to `genome` at its bases `window`,
/// grouped by the genome they make, which is worked out here on the genome's
/// own bases: one group is one change, wherever in a repeat it is written.
/// The changes are every deletion of one to three bases, every duplication of
/// one to three, every insertion of one base, and every delins of one or two
/// bases by one or two others. Each is written as itself and as a delins that
/// writes a neighbouring base back; an insertion of a copy is also written as
/// a duplication, and a duplication as an insertion on either side.
fn spellings_by_change(
    genome: &str,
    window: std::ops::Range<usize>,
    coding: bool,
) -> BTreeMap<String, Vec<String>> {
    let base = |g: usize| &genome[g..=g];
    let range = |g: usize, h: usize| match g == h {
        true => position_on_f(g, coding),
        false => format!("{}_{}", position_on_f(g, coding), position_on_f(h, coding)),
    };
    // No change reaches further than this from the window.
    let (kept_before, kept_after) = (window.start - 8, genome.len() - window.end - 8);
    let mut spellings: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut spell = |made: String, spelling: String| {
        spellings
            .entry(made[kept_before..made.len() - kept_after].to_string())
            .or_default()
            .push(spelling)
    };
    let written = base_strings(2);
    for g in window.clone() {
        for h in g..(g + 3).min(window.end) {
            let made = format!("{}{}", &genome[..g], &genome[h + 1..]);
            spell(made.clone(), format!("{}del", range(g, h)));
            spell(
                made.clone(),
                format!("{}delins{}", range(g - 1, h), base(g - 1)),
            );
            spell(made, format!("{}delins{}", range(g, h + 1), base(h + 1)));

            let copy = &genome[g..=h];
            let made = format!("{}{copy}{}", &genome[..=h], &genome[h + 1..]);
            spell(made.clone(), format!("{}dup", range(g, h)));
            spell(made.clone(), format!("{}ins{copy}", range(h, h + 1)));
            spell(made.clone(), format!("{}ins{copy}", range(g - 1, g)));
            spell(made, format!("{}delins{copy}{copy}", range(g, h)));
        }
        for h in g..(g + 2).min(window.end) {
            for bases in written.iter().filter(|bases| **bases != genome[g..=h]) {
                let made = format!("{}{bases}{}", &genome[..g], &genome[h + 1..]);
                spell(made.clone(), format!("{}delins{bases}", range(g, h)));
                spell(
                    made.clone(),
                    format!("{}delins{}{bases}", range(g - 1, h), base(g - 1)),
                );
                spell(
                    made,
                    format!("{}delins{bases}{}", range(g, h + 1), base(h + 1)),
                );
            }
        }
        for added in ["A", "C", "G", "T"] {
            let made = format!("{}{added}{}", &genome[..=g], &genome[g + 1..]);
            spell(made.clone(), format!("{}ins{added}", range(g, g + 1)));
            spell(
                made.clone(),
                format!("{}delins{}{added}", range(g, g), base(g)),
            );
            spell(
                made,
                format!("{}delins{added}{}", range(g + 1, g + 1), base(g + 1)),
            );
        }
    }
    spellings
}

/// Every spelling of one change has the same answer, and none is an error:
/// around the record in three exons on either strand, around its ends on a
/// genome whose flanks repeat the record's first and last bases, and on the
/// non-coding record in `n.` positions.
#[test]
fn every_spelling_of_one_change_has_the_same_answer() {
    let hdp = provider();
    let mapper = VariantMapper::new(&hdp);
    let (mut changes, mut answered) = (0, 0);
    let mut failures = Vec::new();
    // Six bases of each flank, and everything between them.
    for (genome, window, descriptions) in [
        (plus_genome(), 5004..5139, &["NM_F.1:c.", "NM_R.1:c."][..]),
        (plus_genome(), 5010..5132, &["NR_F.1:n."][..]),
        (repeat_flank_genome(), 5000..5020, &["NM_FL.1:c."][..]),
        (repeat_flank_genome(), 5123..5143, &["NM_FL.1:c."][..]),
    ] {
        let coding = descriptions[0].ends_with("c.");
        for of_one_change in spellings_by_change(&genome, window, coding).values() {
            let answers: Vec<(String, String)> = descriptions
                .iter()
                .flat_map(|on| {
                    of_one_change
                        .iter()
                        .map(move |spelling| format!("{on}{spelling}"))
                })
                .map(|description| (answer(&mapper, &description), description))
                .collect();
            changes += 1;
            answered += answers.len();
            if answers.iter().any(|(a, _)| *a != answers[0].0) || answers[0].0.starts_with("error")
            {
                failures.push(format!("{answers:?}"));
            }
        }
    }
    assert!(changes > 5000, "{changes} changes");
    assert!(answered > 30_000, "{answered} spellings");
    assert!(
        failures.is_empty(),
        "{} of them:\n{}",
        failures.len(),
        failures[..failures.len().min(20)].join("\n\n")
    );
}

/// The residues `coding` encodes up to its first stop, by the codon table
/// above, and whether it reaches a stop.
fn protein(coding: &str) -> (Vec<char>, bool) {
    let mut residues = Vec::new();
    for codon in coding.as_bytes().as_chunks::<3>().0 {
        match residue(std::str::from_utf8(codon).expect("bases")) {
            '*' => return (residues, true),
            other => residues.push(other),
        }
    }
    (residues, false)
}

/// The terms of an insertion or deletion inside a coding sequence, from the
/// protein the edited sequence encodes: `coding` and `edited` run from the
/// start codon to the end of the record, and the edit lies between the start
/// codon and the stop codon.
fn indel_terms(coding: &str, edited: &str) -> Vec<&'static str> {
    let ((was, _), (is, stops)) = (protein(coding), protein(edited));
    let in_frame = (coding.len() as i64 - edited.len() as i64) % 3 == 0;
    // The first residue that differs, the stop counting as one.
    let first = (0..=was.len()).find(|&i| was.get(i) != is.get(i));
    let kind = match (in_frame, edited.len() > coding.len()) {
        (false, _) => "frameshift_variant",
        (true, true) => "inframe_insertion",
        (true, false) => "inframe_deletion",
    };
    match first {
        // No residue before the stop changes.
        None => vec!["AcrossStopCodon"],
        Some(i) if i == was.len() => vec!["AcrossStopCodon"],
        // A stop of the edit's making, not the reference's read earlier.
        Some(i) if i == is.len() && stops && (!in_frame || is.len() + 1 < was.len()) => {
            vec!["stop_gained", kind]
        }
        _ => vec![kind],
    }
}

/// Whether `edited` is `coding` after a deletion or an insertion that could be
/// written so that it touches the codon at `codon` or abuts it: every place
/// such a spelling could lie at is tried.
fn reaches_codon(coding: &str, edited: &str, codon: usize) -> bool {
    let (was, is) = (coding.as_bytes(), edited.as_bytes());
    if is.len() < was.len() {
        let removed = was.len() - is.len();
        (codon.saturating_sub(removed)..=codon + 3)
            .any(|at| was[..at] == is[..at] && was[at + removed..] == is[at..])
    } else {
        let added = is.len() - was.len();
        (codon..=codon + 3).any(|at| was[..at] == is[..at] && was[at..] == is[at + added..])
    }
}

/// Every deletion of one base, every deletion of three, and every insertion
/// of one base between the start codon and the stop codon of TPM3's record,
/// against the protein the edited sequence encodes by the codon table above:
/// refused where a spelling of it reaches the start codon or the stop codon,
/// or where it leaves every residue before the stop. The record is served as
/// one exon, so no term of place applies.
#[test]
fn every_small_insertion_and_deletion_in_tpm3_has_its_proteins_terms() {
    const TPM3: &str = "NM_152263.2";
    let (cds_start, cds_end) = (115, 972);
    let real = Provider::from_json_file("../tests/data/real_data.json");
    let record = real.sequences()[TPM3].clone();
    let hdp = real
        .sequence("NC_PLACEHOLDER.1", "")
        .transcript(single_exon_transcript(
            TPM3,
            "NC_PLACEHOLDER.1",
            0,
            Strand::Plus,
            cds_start,
            cds_end,
            record.len() as i32,
        ));
    let mapper = VariantMapper::new(&hdp);
    let coding = &record[cds_start as usize..];
    let cds_len = (cds_end - cds_start + 1) as usize;
    assert_eq!(
        protein(coding).0.len(),
        cds_len / 3 - 1,
        "a stop where the CDS ends"
    );
    let mut failures = Vec::new();
    let mut checked = 0;
    let mut check = |description: String, edited: String| {
        let expected = if reaches_codon(coding, &edited, 0) {
            "AcrossStartCodon".to_string()
        } else if reaches_codon(coding, &edited, cds_len - 3) {
            "AcrossStopCodon".to_string()
        } else {
            indel_terms(coding, &edited).join(",")
        };
        let actual = answer(&mapper, &description);
        checked += 1;
        if actual != expected {
            failures.push(format!("{description}: {actual}, expected {expected}"));
        }
    };
    // c.4 to the last base before the stop codon, as 0-based offsets.
    for at in 3..cds_len - 3 {
        let c = at + 1;
        check(
            format!("{TPM3}:c.{c}del"),
            format!("{}{}", &coding[..at], &coding[at + 1..]),
        );
        if at + 3 <= cds_len - 3 {
            check(
                format!("{TPM3}:c.{c}_{}del", c + 2),
                format!("{}{}", &coding[..at], &coding[at + 3..]),
            );
        }
        if at + 1 < cds_len - 3 {
            for added in ["A", "C", "G", "T"] {
                check(
                    format!("{TPM3}:c.{c}_{}ins{added}", c + 1),
                    format!("{}{added}{}", &coding[..=at], &coding[at + 1..]),
                );
            }
        }
    }
    assert!(checked > 5000, "{checked} changes");
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

/// Every string of one to `longest` bases.
fn base_strings(longest: usize) -> Vec<String> {
    let mut all: Vec<String> = Vec::new();
    let mut last = vec![String::new()];
    for _ in 0..longest {
        last = last
            .iter()
            .flat_map(|s| ["A", "C", "G", "T"].map(|base| format!("{s}{base}")))
            .collect();
        all.extend(last.iter().cloned());
    }
    all
}

/// The terms about the protein that agree in kind with `p`, the `p.`
/// description of a change that removes `removed` bases and adds `added`;
/// `None` for `p.?`, which says nothing of the protein.
fn protein_terms_in_kind(p: &str, removed: usize, added: usize) -> Option<Vec<&'static str>> {
    let in_frame = removed.abs_diff(added).is_multiple_of(3);
    let kind = match (removed, added) {
        _ if removed == added => "missense_variant",
        _ if !in_frame => "frameshift_variant",
        (0, _) => "inframe_insertion",
        (_, 0) => "inframe_deletion",
        _ => "protein_altering_variant",
    };
    Some(if p == "p.?" {
        return None;
    } else if p.contains("Met1?") {
        vec!["start_lost"]
    } else if p == "p.(=)" {
        vec![]
    } else if p.contains("ext") {
        vec!["stop_lost"]
    } else if p.contains('=') && p.contains("Ter") {
        vec!["stop_retained_variant"]
    } else if p.contains('=') {
        vec!["synonymous_variant"]
    } else if p.contains("fs") {
        vec!["frameshift_variant"]
    } else if p.ends_with("Ter)") && removed == added {
        vec!["stop_gained"]
    } else if p.ends_with("Ter)") {
        vec!["stop_gained", kind]
    } else if !in_frame {
        vec!["a frameshift that the p. description does not write as one"]
    } else {
        vec![kind]
    })
}

/// Whenever a change has terms, they agree in kind with its `p.` description:
/// a frameshift term exactly where the description is a frameshift or the
/// stop a frameshift makes at once, `stop_gained` where it ends in a stop,
/// `synonymous_variant` or `stop_retained_variant` where it is `=`,
/// `stop_lost` where it is an extension, `start_lost` where it is `Met1?`,
/// an in-frame term where residues are gained or lost with no shift, and no
/// term about the protein where the description says the protein is
/// unchanged. Every deletion and duplication of one to four bases, every
/// insertion of one to three, and every delins of one to four bases by one
/// to three others is tried from seven bases before the coding sequence to
/// seven after it, on a record in three exons on either strand and on four
/// records in one exon, two of them with their start codon and stop codon in
/// repeats.
#[test]
fn the_terms_of_a_change_agree_in_kind_with_its_protein_consequence() {
    const ABOUT_THE_PROTEIN: [&str; 10] = [
        "stop_gained",
        "frameshift_variant",
        "stop_lost",
        "start_lost",
        "inframe_insertion",
        "inframe_deletion",
        "missense_variant",
        "protein_altering_variant",
        "stop_retained_variant",
        "synonymous_variant",
    ];
    let hdp = provider();
    let mapper = VariantMapper::new(&hdp);
    let written = base_strings(3);
    let mut failures = Vec::new();
    let mut seen: BTreeMap<String, usize> = BTreeMap::new();
    let mut check = |description: String, removed: usize, added: usize| {
        let var = parse_hgvs_variant(&description).unwrap_or_else(|e| panic!("{description}: {e}"));
        let Ok(terms) = mapper.consequence_terms(&var) else {
            return;
        };
        let hgvs_weaver::SequenceVariant::Coding(coding) = &var else {
            panic!("{description} is not a c. description");
        };
        let p = match mapper.c_to_p(coding, Some("NP_TEST.1")) {
            Ok(p) => p.to_string(),
            Err(e) => {
                return failures.push(format!("{description}: {terms:?}, and c_to_p fails: {e}"))
            }
        };
        let p = p.rsplit(':').next().expect("a description");
        let Some(expected) = protein_terms_in_kind(p, removed, added) else {
            return;
        };
        let about_the_protein: Vec<String> = terms
            .iter()
            .map(ToString::to_string)
            .filter(|term| ABOUT_THE_PROTEIN.contains(&term.as_str()))
            .collect();
        *seen.entry(about_the_protein.join(",")).or_default() += 1;
        if about_the_protein != expected {
            failures.push(format!("{description}: {about_the_protein:?} against {p}"));
        }
    };
    for (accession, cds) in [
        ("NM_F.1", (6, 32)),
        ("NM_R.1", (6, 32)),
        ("NM_B.1", (9, 26)),
        ("NM_G.1", (7, 21)),
        ("NM_K.1", (4, 15)),
        ("NM_TT.1", (3, 14)),
    ] {
        let record = hdp.sequences()[accession].clone();
        let at = |n: usize| coding_position(n as i32, cds);
        let window = (cds.0 as usize).saturating_sub(7)..(cds.1 as usize + 8).min(record.len());
        for g in window.clone() {
            for h in g..(g + 4).min(window.end) {
                let range = match g == h {
                    true => at(g),
                    false => format!("{}_{}", at(g), at(h)),
                };
                let length = h - g + 1;
                check(format!("{accession}:c.{range}del"), length, 0);
                check(format!("{accession}:c.{range}dup"), 0, length);
                // A delins whose first and last bases are not the record's
                // writes no base back.
                for bases in written.iter().filter(|bases| {
                    bases.as_bytes()[0] != record.as_bytes()[g]
                        && bases.as_bytes()[bases.len() - 1] != record.as_bytes()[h]
                }) {
                    check(
                        format!("{accession}:c.{range}delins{bases}"),
                        length,
                        bases.len(),
                    );
                }
            }
            if g + 1 < window.end {
                for bases in &written {
                    check(
                        format!("{accession}:c.{}_{}ins{bases}", at(g), at(g + 1)),
                        0,
                        bases.len(),
                    );
                }
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} of them:\n{}",
        failures.len(),
        failures.join("\n")
    );
    for term in ABOUT_THE_PROTEIN {
        assert!(
            seen.keys().any(|terms| terms.split(',').any(|t| t == term)),
            "no change with {term}: {seen:?}"
        );
    }
    assert!(seen.values().sum::<usize>() > 15_000, "{seen:?}");
}
