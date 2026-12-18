//! A transcript model that contradicts itself is refused as malformed, by
//! whichever operation reads it first, rather than read as far as it goes:
//! a CDS that ends before it starts or past the record's last base, an exon
//! whose bounds run backwards or disagree with its alignment, exons out of
//! order. Each test names one contradiction.

mod support;

use hgvs_weaver::coords::{GenomicPos, TranscriptPos};
use hgvs_weaver::data::{ExonData, Strand, TranscriptData};
use hgvs_weaver::error::HgvsError;
use hgvs_weaver::mapper::VariantMapper;
use hgvs_weaver::{parse_hgvs_variant, CVariant, GVariant, SequenceVariant};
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

fn exons() -> Vec<ExonData> {
    vec![
        exon((0, 10), (10, 19), Strand::Plus),
        exon((10, 20), (30, 39), Strand::Plus),
    ]
}

/// `NM_X.1` as `model` states it, on the genome `NC_X.1`, encoding `NP_X.1`.
fn provider(model: TranscriptData) -> Provider {
    Provider::new()
        .sequence("NC_X.1", &genome())
        .sequence("NM_X.1", RECORD)
        .sequence("NP_X.1", "MKLA")
        .transcript(model)
        .protein_for("NM_X.1", "NP_X.1")
}

/// `NM_X.1` placed on the plus strand of `NC_X.1` with these exons.
fn placed(cds: Option<(i32, i32)>, exons: Vec<ExonData>) -> TranscriptData {
    transcript("NM_X.1", "NC_X.1", Strand::Plus, cds, exons)
}

fn coding(s: &str) -> CVariant {
    match parse_hgvs_variant(s).unwrap() {
        SequenceVariant::Coding(c) => c,
        other => panic!("{other} is not c."),
    }
}

fn c_to_g(model: TranscriptData, description: &str) -> Result<GVariant, HgvsError> {
    let provider = provider(model);
    VariantMapper::new(&provider).c_to_g(&coding(description), None)
}

/// `result` is the refusal of a malformed transcript model, for the reason `why`.
fn assert_malformed<T: std::fmt::Debug>(result: Result<T, HgvsError>, why: &str) {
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
fn the_well_formed_model_projects() {
    assert_eq!(
        c_to_g(placed(Some((3, 17)), exons()), "NM_X.1:c.8del")
            .unwrap()
            .to_string(),
        "NC_X.1:g.31del"
    );
}

#[test]
fn c_to_p_refuses_a_cds_that_ends_before_it_starts() {
    let provider = provider(placed(Some((9, 3)), exons()));
    assert_malformed(
        VariantMapper::new(&provider).c_to_p(&coding("NM_X.1:c.3dup"), None),
        "its CDS runs from the transcript index 9 to 3",
    );
}

#[test]
fn normalize_refuses_a_cds_that_ends_before_it_starts() {
    let provider = provider(placed(Some((9, 3)), exons()));
    assert_malformed(
        VariantMapper::new(&provider)
            .normalize_variant(parse_hgvs_variant("NM_X.1:c.3dup").unwrap()),
        "its CDS runs from the transcript index 9 to 3",
    );
}

#[test]
fn c_to_p_refuses_a_cds_that_ends_past_the_last_base_of_the_record() {
    // Index 20 is one past the record's last base.
    let provider = provider(placed(Some((3, 20)), exons()));
    assert_malformed(
        VariantMapper::new(&provider).c_to_p(&coding("NM_X.1:c.3dup"), None),
        "its CDS ends at the transcript index 20, and its sequence has 20 bases",
    );
}

#[test]
fn c_to_g_refuses_a_cds_with_a_start_and_no_end() {
    let mut model = placed(Some((3, 17)), exons());
    model.cds_end_index = None;
    assert_malformed(
        c_to_g(model, "NM_X.1:c.8del"),
        "its CDS has a start and no end",
    );
}

#[test]
fn c_to_g_refuses_an_exon_whose_genomic_span_runs_backwards() {
    let backwards = ExonData::new(
        TranscriptPos(10),
        TranscriptPos(20),
        GenomicPos(39),
        GenomicPos(30),
        Strand::Plus,
        "10M",
    );
    assert_malformed(
        c_to_g(
            placed(Some((3, 17)), vec![exons().remove(0), backwards]),
            "NM_X.1:c.8del",
        ),
        "an exon spans the genomic indices 39 to 30",
    );
}

#[test]
fn c_to_g_refuses_an_exon_on_the_other_strand_from_its_placement() {
    let other_strand = exon((10, 20), (30, 39), Strand::Minus);
    assert_malformed(
        c_to_g(
            placed(Some((3, 17)), vec![exons().remove(0), other_strand]),
            "NM_X.1:c.8del",
        ),
        "the exon at the genomic indices 30 to 39 is on the other strand",
    );
}

#[test]
fn c_to_g_refuses_exons_that_share_a_genome_base() {
    // Exon 2 starts on exon 1's last genome base, index 19.
    let overlapping = exon((10, 20), (19, 28), Strand::Plus);
    assert_malformed(
        c_to_g(
            placed(Some((3, 17)), vec![exons().remove(0), overlapping]),
            "NM_X.1:c.8del",
        ),
        "exons 1 and 2 share the genomic index 19",
    );
}

#[test]
fn c_to_g_refuses_exons_whose_transcript_order_is_not_their_genomic_order() {
    // The exon further along the plus strand is declared the first.
    let swapped = vec![
        exon((10, 20), (10, 19), Strand::Plus),
        exon((0, 10), (30, 39), Strand::Plus),
    ];
    assert_malformed(
        c_to_g(placed(Some((3, 17)), swapped), "NM_X.1:c.8del"),
        "exon 1 is declared over the transcript indices 10 to 20, and its alignment gives it \
         10 bases from index 0",
    );
}

#[test]
fn c_to_g_refuses_an_exon_declared_longer_than_its_alignment() {
    // Ten genome bases, declared as eleven transcript bases.
    let long = ExonData::new(
        TranscriptPos(10),
        TranscriptPos(21),
        GenomicPos(30),
        GenomicPos(39),
        Strand::Plus,
        "10M",
    );
    assert_malformed(
        c_to_g(
            placed(Some((3, 17)), vec![exons().remove(0), long]),
            "NM_X.1:c.8del",
        ),
        "exon 2 is declared over the transcript indices 10 to 21, and its alignment gives it \
         10 bases from index 10",
    );
}

#[test]
fn g_to_c_refuses_a_placement_with_no_exon() {
    let provider = provider(placed(Some((3, 17)), vec![]));
    let SequenceVariant::Genomic(g) = parse_hgvs_variant("NC_X.1:g.31del").unwrap() else {
        panic!("not g.");
    };
    assert_malformed(
        VariantMapper::new(&provider).g_to_c(&g, "NM_X.1"),
        "its placement has no exon",
    );
}
