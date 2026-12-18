//! A projection between a transcript and a genome goes through the
//! transcript's placement on that genome: the one a `g.` description is
//! written on, or the one the caller names. A provider that answers with a
//! placement on another sequence is refused with a `DataProviderError`, so
//! no position of one sequence is written on another. Each test names one
//! operation.

mod support;

use hgvs_weaver::data::Strand;
use hgvs_weaver::error::HgvsError;
use hgvs_weaver::mapper::VariantMapper;
use hgvs_weaver::{parse_hgvs_variant, CVariant, CisPhasedVariant, GVariant, SequenceVariant};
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

/// `NM_X.1` is placed on `NC_X.1` alone. `NT_X.1` is a scaffold with the
/// same sixty bases, so a position read on it by mistake finds the base it
/// expects. The provider answers with the one placement it holds whichever
/// genome it is asked for.
fn provider() -> Provider {
    Provider::new()
        .sequence("NC_X.1", &genome())
        .sequence("NT_X.1", &genome())
        .sequence("NM_X.1", RECORD)
        .transcript(transcript(
            "NM_X.1",
            "NC_X.1",
            Strand::Plus,
            Some((3, 17)),
            vec![
                exon((0, 10), (10, 19), Strand::Plus),
                exon((10, 20), (30, 39), Strand::Plus),
            ],
        ))
}

fn genomic(s: &str) -> GVariant {
    match parse_hgvs_variant(s).unwrap() {
        SequenceVariant::Genomic(g) => g,
        other => panic!("{other} is not g."),
    }
}

fn coding(s: &str) -> CVariant {
    match parse_hgvs_variant(s).unwrap() {
        SequenceVariant::Coding(c) => c,
        other => panic!("{other} is not c."),
    }
}

fn cis(s: &str) -> CisPhasedVariant {
    match parse_hgvs_variant(s).unwrap() {
        SequenceVariant::CisPhased(cis) => cis,
        other => panic!("{other} is not a cis allele"),
    }
}

/// `result` is the refusal of `NM_X.1`'s placement on `NC_X.1` where the one
/// on `NT_X.1` was asked for.
fn assert_placed_elsewhere<T: std::fmt::Debug>(result: Result<T, HgvsError>) {
    match result {
        Err(HgvsError::DataProviderError(message)) => {
            assert!(
                message.contains("NM_X.1")
                    && message.contains("on NT_X.1")
                    && message.contains("on NC_X.1"),
                "{message}"
            );
        }
        other => panic!("expected the placement on NC_X.1 refused, got {other:?}"),
    }
}

#[test]
fn g_to_c_projects_a_description_on_the_genome_the_transcript_is_placed_on() {
    let provider = provider();
    assert_eq!(
        VariantMapper::new(&provider)
            .g_to_c(&genomic("NC_X.1:g.31del"), "NM_X.1")
            .unwrap()
            .to_string(),
        "NM_X.1:c.8del"
    );
}

#[test]
fn g_to_c_refuses_a_description_on_a_scaffold_the_transcript_is_not_placed_on() {
    let provider = provider();
    assert_placed_elsewhere(
        VariantMapper::new(&provider).g_to_c(&genomic("NT_X.1:g.31del"), "NM_X.1"),
    );
}

#[test]
fn g_to_n_refuses_a_description_on_a_scaffold_the_transcript_is_not_placed_on() {
    let provider = provider();
    assert_placed_elsewhere(
        VariantMapper::new(&provider).g_to_n(&genomic("NT_X.1:g.31del"), "NM_X.1"),
    );
}

#[test]
fn g_to_c_refuses_a_cis_allele_on_a_scaffold_the_transcript_is_not_placed_on() {
    let provider = provider();
    assert_placed_elsewhere(
        VariantMapper::new(&provider).g_to_c_cis(&cis("NT_X.1:g.[31del;35C>T]"), "NM_X.1"),
    );
}

#[test]
fn c_to_g_refuses_a_named_genome_the_transcript_is_not_placed_on() {
    let provider = provider();
    assert_placed_elsewhere(
        VariantMapper::new(&provider).c_to_g(&coding("NM_X.1:c.8del"), Some("NT_X.1")),
    );
}

#[test]
fn n_to_g_refuses_a_named_genome_the_transcript_is_not_placed_on() {
    let provider = provider();
    let SequenceVariant::NonCoding(n) = parse_hgvs_variant("NM_X.1:n.11del").unwrap() else {
        panic!("not n.");
    };
    assert_placed_elsewhere(VariantMapper::new(&provider).n_to_g(&n, Some("NT_X.1")));
}

#[test]
fn r_to_g_refuses_a_named_genome_the_transcript_is_not_placed_on() {
    let provider = provider();
    let SequenceVariant::Rna(r) = parse_hgvs_variant("NM_X.1:r.8del").unwrap() else {
        panic!("not r.");
    };
    assert_placed_elsewhere(VariantMapper::new(&provider).r_to_g(&r, Some("NT_X.1")));
}

#[test]
fn c_to_g_projects_onto_the_named_genome_the_transcript_is_placed_on() {
    let provider = provider();
    assert_eq!(
        VariantMapper::new(&provider)
            .c_to_g(&coding("NM_X.1:c.8del"), Some("NC_X.1"))
            .unwrap()
            .to_string(),
        "NC_X.1:g.31del"
    );
}

#[test]
fn c_to_g_refuses_another_name_of_the_genome_the_transcript_is_placed_on() {
    let provider = provider().sequence("NC_X", &genome());
    match VariantMapper::new(&provider).c_to_g(&coding("NM_X.1:c.8del"), Some("NC_X")) {
        Err(HgvsError::DataProviderError(message)) => {
            assert!(
                message.contains("on NC_X,") && message.contains("on NC_X.1"),
                "{message}"
            );
        }
        other => panic!("expected the placement on NC_X.1 refused, got {other:?}"),
    }
}
