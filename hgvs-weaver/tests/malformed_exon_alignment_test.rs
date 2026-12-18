//! An exon's alignment is a CIGAR string of the operations `=`, `M`, `X`,
//! `I`, `D` and `N`, and covers the genomic span the exon is declared over.
//! One that is not such a string is a `CigarError`, and one that covers
//! another number of genome bases is a malformed transcript model, from the
//! first operation that needs a position. Each test names one fault.

mod support;

use hgvs_weaver::coords::{GenomicPos, TranscriptPos};
use hgvs_weaver::data::{ExonData, Strand};
use hgvs_weaver::error::HgvsError;
use hgvs_weaver::mapper::VariantMapper;
use hgvs_weaver::{parse_hgvs_variant, GVariant, SequenceVariant};
use support::{exon, transcript, Provider};

/// The record: a 5'UTR of three, the codons `ATG AAA CTG GCC TAA` at indices
/// 3 to 17 (c.1 to c.15) and a 3'UTR of two.
const RECORD: &str = "GGCATGAAACTGGCCTAACC";
const FLANK: &str = "AACCAACCAA";
const INTRON: &str = "GTAAGTTCAG";

/// Exon 1, the record's first ten bases, at genome [10, 20); exon 2, its
/// last ten, at [30, 40).
fn genome() -> String {
    format!("{FLANK}{}{INTRON}{}{FLANK}", &RECORD[..10], &RECORD[10..])
}

/// `NM_X.1:c.8del`, the first base of exon 2, projected to `NC_X.1` through
/// a model whose exon 2 is the transcript indices 10 to `transcript_end`,
/// aligned to the genomic indices 30 to 39 by `cigar`.
fn c_to_g_through(transcript_end: i32, cigar: &str) -> Result<GVariant, HgvsError> {
    let exon_2 = ExonData::new(
        TranscriptPos(10),
        TranscriptPos(transcript_end),
        GenomicPos(30),
        GenomicPos(39),
        Strand::Plus,
        cigar,
    );
    let provider = Provider::new()
        .sequence("NC_X.1", &genome())
        .sequence("NM_X.1", RECORD)
        .transcript(transcript(
            "NM_X.1",
            "NC_X.1",
            Strand::Plus,
            Some((3, 17)),
            vec![exon((0, 10), (10, 19), Strand::Plus), exon_2],
        ));
    let SequenceVariant::Coding(c) = parse_hgvs_variant("NM_X.1:c.8del").unwrap() else {
        panic!("not c.");
    };
    VariantMapper::new(&provider).c_to_g(&c, None)
}

/// `result` is a `CigarError` that names the transcript and says `why`.
fn assert_cigar_error(result: Result<GVariant, HgvsError>, why: &str) {
    match result {
        Err(HgvsError::CigarError(message)) => {
            assert!(
                message.starts_with("NM_X.1: the exon alignment") && message.contains(why),
                "{message}"
            );
        }
        other => panic!("expected a CigarError ({why}), got {other:?}"),
    }
}

/// `result` is the refusal of a malformed transcript model, for the reason `why`.
fn assert_malformed(result: Result<GVariant, HgvsError>, why: &str) {
    match result {
        Err(HgvsError::ValidationError(message)) => {
            assert!(
                message.contains("NM_X.1: the transcript model is malformed")
                    && message.contains(why),
                "{message}"
            );
        }
        other => panic!("expected the model refused as malformed ({why}), got {other:?}"),
    }
}

#[test]
fn an_exon_alignment_of_matches_projects() {
    assert_eq!(
        c_to_g_through(20, "4=1X5=").unwrap().to_string(),
        "NC_X.1:g.31del"
    );
}

#[test]
fn an_operation_with_no_count_is_one_base() {
    assert_eq!(
        c_to_g_through(20, "9==").unwrap().to_string(),
        "NC_X.1:g.31del"
    );
}

#[test]
fn c_to_g_refuses_an_exon_alignment_with_a_letter_that_is_no_operation() {
    assert_cigar_error(
        c_to_g_through(20, "10=5Q"),
        "\"10=5Q\" has 'Q', which is not one of the operations",
    );
}

#[test]
fn c_to_g_refuses_an_exon_alignment_with_a_soft_clip() {
    // A clipped end is written as `I`, which takes up transcript bases.
    assert_cigar_error(
        c_to_g_through(20, "10=2S"),
        "\"10=2S\" has 'S', which is not one of the operations",
    );
}

#[test]
fn c_to_g_refuses_an_exon_alignment_with_an_operation_of_no_bases() {
    assert_cigar_error(
        c_to_g_through(20, "0I10="),
        "\"0I10=\" has an operation I of no bases",
    );
}

#[test]
fn c_to_g_refuses_an_exon_alignment_that_ends_with_a_count() {
    assert_cigar_error(
        c_to_g_through(20, "10=5"),
        "\"10=5\" ends with the count 5 and no operation after it",
    );
}

#[test]
fn c_to_g_refuses_an_exon_alignment_that_covers_fewer_genome_bases_than_the_span() {
    assert_malformed(
        c_to_g_through(19, "9="),
        "the exon at the genomic indices 30 to 39 holds 10 genome bases, and its alignment 9= \
         covers 9",
    );
}

#[test]
fn c_to_g_refuses_an_exon_alignment_that_covers_more_genome_bases_than_the_span() {
    assert_malformed(
        c_to_g_through(21, "11="),
        "the exon at the genomic indices 30 to 39 holds 10 genome bases, and its alignment 11= \
         covers 11",
    );
}
