//! A position or an intronic offset is a 32-bit number, and so is every
//! position it is projected to. A description whose number, added to the
//! start of the CDS or to the end of an exon, leaves that range is refused
//! with the error its smaller neighbour gets, or as a position past the end
//! of any sequence, which names the position as the description writes it.
//! Each test names one operation at one limit.

mod support;

use hgvs_weaver::coords::{GenomicPos, TranscriptPos};
use hgvs_weaver::data::Strand;
use hgvs_weaver::error::HgvsError;
use hgvs_weaver::mapper::VariantMapper;
use hgvs_weaver::structs::IntronicOffset;
use hgvs_weaver::transcript_mapper::TranscriptMapper;
use hgvs_weaver::{parse_hgvs_variant, CVariant, GVariant, SequenceVariant};
use support::{exon, transcript, Provider};

/// The record: a 5'UTR of three (c.-3 to c.-1), eight codons `ATG AAA CTG GCC
/// TAT CGC GAG TAA` (c.1 to c.24) and a 3'UTR of three (c.*1 to c.*3). Three
/// exons of ten: c.-3 to c.7, c.8 to c.17, c.18 to c.*3.
const RECORD: &str = "GGCATGAAACTGGCCTATCGCGAGTAACCG";
const FLANK_5: &str = "AACCAACCAA";
const INTRON_1: &str = "GTAAGTTCAG";
const INTRON_2: &str = "GTGAGTCTAG";
const FLANK_3: &str = "TTGGTTGGTT";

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

/// Exon 1 at genome [10, 20), exon 2 at [30, 40), exon 3 at [50, 60).
fn plus_genome() -> String {
    format!(
        "{FLANK_5}{}{INTRON_1}{}{INTRON_2}{}{FLANK_3}",
        &RECORD[..10],
        &RECORD[10..20],
        &RECORD[20..]
    )
}

/// `NM_P.1` is the record on the plus strand of `NC_P.1`; `NM_M.1` is it on
/// the minus strand of `NC_M.1`, the other strand of the same genome.
fn provider() -> Provider {
    Provider::new()
        .sequence("NC_P.1", &plus_genome())
        .sequence("NC_M.1", &revcomp(&plus_genome()))
        .sequence("NM_P.1", RECORD)
        .transcript(transcript(
            "NM_P.1",
            "NC_P.1",
            Strand::Plus,
            Some((3, 26)),
            vec![
                exon((0, 10), (10, 19), Strand::Plus),
                exon((10, 20), (30, 39), Strand::Plus),
                exon((20, 30), (50, 59), Strand::Plus),
            ],
        ))
        .sequence("NM_M.1", RECORD)
        .transcript(transcript(
            "NM_M.1",
            "NC_M.1",
            Strand::Minus,
            Some((3, 26)),
            vec![
                exon((0, 10), (50, 59), Strand::Minus),
                exon((10, 20), (30, 39), Strand::Minus),
                exon((20, 30), (10, 19), Strand::Minus),
            ],
        ))
}

fn coding(s: &str) -> CVariant {
    match parse_hgvs_variant(s).unwrap() {
        SequenceVariant::Coding(c) => c,
        other => panic!("{other} is not c."),
    }
}

fn c_to_g(s: &str) -> Result<GVariant, HgvsError> {
    let provider = provider();
    VariantMapper::new(&provider).c_to_g(&coding(s), None)
}

/// `result` is a `ValidationError` whose message holds `needle`.
fn assert_validation_error<T: std::fmt::Debug>(result: Result<T, HgvsError>, needle: &str) {
    match result {
        Err(HgvsError::ValidationError(message)) => {
            assert!(message.contains(needle), "{message}");
        }
        other => panic!("expected a ValidationError holding {needle:?}, got {other:?}"),
    }
}

/// `result` is the refusal of `position` of `accession` as past the end of
/// any sequence.
fn assert_past_any_sequence<T: std::fmt::Debug>(
    result: Result<T, HgvsError>,
    accession: &str,
    position: &str,
) {
    match result {
        Err(HgvsError::PositionPastAnySequence {
            accession: found_accession,
            position: found_position,
        }) => assert_eq!(
            (found_accession.as_str(), found_position.as_str()),
            (accession, position)
        ),
        other => {
            panic!("expected {accession}:{position} refused as past any sequence, got {other:?}")
        }
    }
}

#[test]
fn c_to_g_refuses_a_coding_position_whose_index_is_past_any_sequence() {
    // The CDS starts at index 3, so c.2147483647 is index 2147483649.
    assert_past_any_sequence(c_to_g("NM_P.1:c.2147483647del"), "NM_P.1", "c.2147483647");
}

#[test]
fn c_to_g_refuses_a_position_after_the_stop_whose_index_is_past_any_sequence() {
    assert_past_any_sequence(c_to_g("NM_P.1:c.*2147483647del"), "NM_P.1", "c.*2147483647");
}

#[test]
fn c_to_g_refuses_an_offset_downstream_of_the_last_base_past_any_sequence() {
    // c.*3 is genome index 59; 2147483647 bases on is past a 32-bit position.
    assert_past_any_sequence(
        c_to_g("NM_P.1:c.*3+2147483647del"),
        "NM_P.1",
        "c.*3+2147483647",
    );
}

#[test]
fn c_to_g_refuses_an_offset_upstream_of_the_first_base_past_any_sequence_on_the_minus_strand() {
    // c.-3 is genome index 59 of the minus strand's genome, and upstream of
    // it the genome's indices rise.
    assert_past_any_sequence(
        c_to_g("NM_M.1:c.-3-2147483647del"),
        "NM_M.1",
        "c.-3-2147483647",
    );
}

#[test]
fn r_to_g_names_an_offset_past_any_sequence_as_the_rna_description_writes_it() {
    let provider = provider();
    let SequenceVariant::Rna(r) = parse_hgvs_variant("NM_P.1:r.*3+2147483647del").unwrap() else {
        panic!("not r.");
    };
    assert_past_any_sequence(
        VariantMapper::new(&provider).r_to_g(&r, None),
        "NM_P.1",
        "r.*3+2147483647",
    );
}

#[test]
fn validate_answers_false_for_a_coding_position_whose_index_is_past_any_sequence() {
    let provider = provider();
    let variant = parse_hgvs_variant("NM_P.1:c.2147483647del").unwrap();
    assert!(!VariantMapper::new(&provider).validate(&variant).unwrap());
}

#[test]
fn validate_answers_false_for_an_offset_past_any_sequence() {
    let provider = provider();
    let variant = parse_hgvs_variant("NM_P.1:c.*3+2147483647del").unwrap();
    assert!(!VariantMapper::new(&provider).validate(&variant).unwrap());
}

#[test]
fn c_to_g_refuses_the_most_negative_offset_as_past_the_end_of_its_intron() {
    match c_to_g("NM_P.1:c.8-2147483648del") {
        Err(HgvsError::OffsetPastIntron {
            accession,
            position,
            intron_length,
        }) => assert_eq!(
            (accession.as_str(), position.as_str(), intron_length),
            ("NM_P.1", "c.8-2147483648", 10)
        ),
        other => panic!("expected c.8-2147483648 refused as past its intron, got {other:?}"),
    }
}

#[test]
fn validate_answers_false_for_the_most_negative_offset() {
    let provider = provider();
    let variant = parse_hgvs_variant("NM_P.1:c.8-2147483648del").unwrap();
    assert!(!VariantMapper::new(&provider).validate(&variant).unwrap());
}

#[test]
fn g_to_n_refuses_a_genomic_index_further_from_every_exon_than_an_offset_counts() {
    let provider = provider();
    let model = hgvs_weaver::DataProvider::get_transcript(&provider, "NM_P.1", None).unwrap();
    let mapper = TranscriptMapper::new(model).unwrap();
    assert_validation_error(
        mapper.g_to_n(GenomicPos(i32::MIN)),
        "further from every exon than an intronic offset counts",
    );
}

#[test]
fn n_to_c_refuses_a_transcript_index_before_any_position_the_cds_numbers() {
    let provider = provider();
    let model = hgvs_weaver::DataProvider::get_transcript(&provider, "NM_P.1", None).unwrap();
    let mapper = TranscriptMapper::new(model).unwrap();
    assert_validation_error(
        mapper.n_to_c(TranscriptPos(i32::MIN)),
        "before any position its CDS numbers",
    );
}

#[test]
fn n_to_g_refuses_an_offset_from_the_last_index_32_bits_hold_as_past_the_transcript() {
    let provider = provider();
    let model = hgvs_weaver::DataProvider::get_transcript(&provider, "NM_P.1", None).unwrap();
    let mapper = TranscriptMapper::new(model).unwrap();
    match mapper.n_to_g(TranscriptPos(i32::MAX), IntronicOffset(1)) {
        Err(HgvsError::PositionOutsideSequence {
            accession,
            start,
            end,
            length,
        }) => assert_eq!(
            (accession.as_str(), start, end, length),
            ("NM_P.1", 2_147_483_647, 2_147_483_648, 30)
        ),
        other => panic!("expected the index refused as past the transcript, got {other:?}"),
    }
}
