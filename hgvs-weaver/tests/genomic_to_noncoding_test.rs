//! A `c.` position is numbered from a CDS, so a transcript with no CDS has
//! no `c.` description: `g_to_c` refuses it and names `g_to_n`, which writes
//! the projection in `n.`, numbered from the transcript's first base, on
//! any placed transcript. Each test names one operation on one transcript.

mod support;

use hgvs_weaver::data::Strand;
use hgvs_weaver::error::HgvsError;
use hgvs_weaver::mapper::VariantMapper;
use hgvs_weaver::{parse_hgvs_variant, CisPhasedVariant, GVariant, NVariant, SequenceVariant};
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

fn placed(ac: &str, cds: Option<(i32, i32)>) -> hgvs_weaver::TranscriptData {
    transcript(
        ac,
        "NC_X.1",
        Strand::Plus,
        cds,
        vec![
            exon((0, 10), (10, 19), Strand::Plus),
            exon((10, 20), (30, 39), Strand::Plus),
        ],
    )
}

/// `NR_X.1` is the record with no CDS, on the plus strand of `NC_X.1`.
fn noncoding_only() -> Provider {
    Provider::new()
        .sequence("NC_X.1", &genome())
        .sequence("NR_X.1", RECORD)
        .transcript(placed("NR_X.1", None))
}

/// [`noncoding_only`] and `NM_X.1`, the same record with its CDS.
fn provider() -> Provider {
    noncoding_only()
        .sequence("NM_X.1", RECORD)
        .transcript(placed("NM_X.1", Some((3, 17))))
}

fn genomic(s: &str) -> GVariant {
    match parse_hgvs_variant(s).unwrap() {
        SequenceVariant::Genomic(g) => g,
        other => panic!("{other} is not g."),
    }
}

fn cis(s: &str) -> CisPhasedVariant {
    match parse_hgvs_variant(s).unwrap() {
        SequenceVariant::CisPhased(cis) => cis,
        other => panic!("{other} is not a cis allele"),
    }
}

fn g_to_n(description: &str, transcript_ac: &str) -> NVariant {
    let provider = provider();
    VariantMapper::new(&provider)
        .g_to_n(&genomic(description), transcript_ac)
        .unwrap()
}

/// `result` is the refusal of a `c.` description on `NR_X.1`, naming `g_to_n`.
fn assert_no_coding_description<T: std::fmt::Debug>(result: Result<T, HgvsError>) {
    match result {
        Err(HgvsError::UnsupportedOperation(message)) => {
            assert!(
                message.contains("NR_X.1 has no CDS") && message.contains("use g_to_n"),
                "{message}"
            );
        }
        other => panic!("expected NR_X.1 refused as having no CDS, got {other:?}"),
    }
}

#[test]
fn g_to_c_refuses_a_transcript_with_no_cds() {
    let provider = provider();
    assert_no_coding_description(
        VariantMapper::new(&provider).g_to_c(&genomic("NC_X.1:g.31del"), "NR_X.1"),
    );
}

#[test]
fn g_to_c_refuses_a_cis_allele_on_a_transcript_with_no_cds() {
    let provider = provider();
    assert_no_coding_description(
        VariantMapper::new(&provider).g_to_c_cis(&cis("NC_X.1:g.[31del;35C>T]"), "NR_X.1"),
    );
}

#[test]
fn g_to_c_all_lists_the_coding_transcripts_alone() {
    let provider = provider();
    let all = VariantMapper::new(&provider)
        .g_to_c_all(&genomic("NC_X.1:g.31del"), &provider)
        .unwrap();
    assert_eq!(
        all.iter().map(ToString::to_string).collect::<Vec<_>>(),
        ["NM_X.1:c.8del"]
    );
}

#[test]
fn g_to_c_all_with_no_coding_transcript_in_the_region_names_g_to_n() {
    let provider = noncoding_only();
    let result = VariantMapper::new(&provider).g_to_c_all(&genomic("NC_X.1:g.31del"), &provider);
    match result {
        Err(HgvsError::ValidationError(message)) => {
            assert!(
                message.contains("NR_X.1 has no CDS") && message.contains("use g_to_n"),
                "{message}"
            );
        }
        other => panic!("expected every projection refused, got {other:?}"),
    }
}

#[test]
fn g_to_n_numbers_a_noncoding_transcript_from_its_first_base() {
    assert_eq!(
        g_to_n("NC_X.1:g.31del", "NR_X.1").to_string(),
        "NR_X.1:n.11del"
    );
}

#[test]
fn g_to_n_numbers_a_coding_transcript_from_its_first_base() {
    // The base is c.8, eleven bases into the record.
    assert_eq!(
        g_to_n("NC_X.1:g.31del", "NM_X.1").to_string(),
        "NM_X.1:n.11del"
    );
}

#[test]
fn g_to_n_counts_an_intronic_position_from_the_exon_border() {
    assert_eq!(
        g_to_n("NC_X.1:g.21del", "NR_X.1").to_string(),
        "NR_X.1:n.10+1del"
    );
}

#[test]
fn g_to_n_states_the_bases_of_a_substitution() {
    assert_eq!(
        g_to_n("NC_X.1:g.31T>A", "NR_X.1").to_string(),
        "NR_X.1:n.11T>A"
    );
}

#[test]
fn n_to_g_projects_back_what_g_to_n_writes() {
    let provider = provider();
    let mapper = VariantMapper::new(&provider);
    let n = mapper.g_to_n(&genomic("NC_X.1:g.31T>A"), "NR_X.1").unwrap();
    assert_eq!(
        mapper.n_to_g(&n, None).unwrap().to_string(),
        "NC_X.1:g.31T>A"
    );
}

#[test]
fn g_to_n_projects_a_cis_allele_member_by_member() {
    let provider = provider();
    let allele = VariantMapper::new(&provider)
        .g_to_n_cis(&cis("NC_X.1:g.[31del;35C>T]"), "NR_X.1")
        .unwrap();
    assert_eq!(allele.to_string(), "NR_X.1:n.[11del;15C>T]");
}
