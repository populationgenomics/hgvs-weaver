//! The consequence terms of a change on a transcript: what it does to the
//! transcript and its protein, in the Sequence Ontology terms Ensembl's
//! Variant Effect Predictor reports, most severe first.
//!
//! A term comes from one of two readings. Where the change lies, in an exon,
//! an intron or a UTR, beside an exon border or beyond the transcript, is
//! read from the positions the description writes. What it does to the
//! protein is read from the codons of the edited transcript, as its protein
//! consequence is, so every spelling of one coding change has one set of
//! protein terms. A change neither reading settles is refused with a
//! [`Refusal`]; no term stands in for one that is not known.

use std::collections::BTreeSet;
use std::fmt;
use std::str::FromStr;

use crate::cigar::Cigar;
use crate::coords::SequenceVariant;
use crate::data::{CdsStart, IdentifierType, Strand};
use crate::edits::{NaEdit, ResolvedEdit};
use crate::error::HgvsError;
use crate::mapper::{cds_bounds, has_intronic_offset, place_on_coding, Placement, ReadAs};
use crate::protein::{CodingChange, Reading};
use crate::structs::{
    BaseOffsetInterval, BaseOffsetPosition, GenomicPos, TranscriptPos, TranscriptVariant, Variant,
};
use crate::transcript_mapper::TranscriptMapper;
use crate::VariantMapper;

/// How far from a transcript a change is still upstream or downstream of it.
const FLANK: i64 = 5000;

/// A Sequence Ontology term for what a change does to a transcript, spelled
/// as Ensembl spells it. The order is Ensembl's order of severity, most
/// severe first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum ConsequenceTerm {
    SpliceAcceptorVariant,
    SpliceDonorVariant,
    StopGained,
    FrameshiftVariant,
    StopLost,
    StartLost,
    InframeInsertion,
    InframeDeletion,
    MissenseVariant,
    ProteinAlteringVariant,
    SpliceDonor5thBaseVariant,
    SpliceRegionVariant,
    SpliceDonorRegionVariant,
    SplicePolypyrimidineTractVariant,
    StopRetainedVariant,
    SynonymousVariant,
    FivePrimeUtrVariant,
    ThreePrimeUtrVariant,
    NonCodingTranscriptExonVariant,
    IntronVariant,
    NonCodingTranscriptVariant,
    UpstreamGeneVariant,
    DownstreamGeneVariant,
}

impl ConsequenceTerm {
    /// The term as the Sequence Ontology names it: `missense_variant`.
    pub fn as_str(self) -> &'static str {
        match self {
            ConsequenceTerm::SpliceAcceptorVariant => "splice_acceptor_variant",
            ConsequenceTerm::SpliceDonorVariant => "splice_donor_variant",
            ConsequenceTerm::StopGained => "stop_gained",
            ConsequenceTerm::FrameshiftVariant => "frameshift_variant",
            ConsequenceTerm::StopLost => "stop_lost",
            ConsequenceTerm::StartLost => "start_lost",
            ConsequenceTerm::InframeInsertion => "inframe_insertion",
            ConsequenceTerm::InframeDeletion => "inframe_deletion",
            ConsequenceTerm::MissenseVariant => "missense_variant",
            ConsequenceTerm::ProteinAlteringVariant => "protein_altering_variant",
            ConsequenceTerm::SpliceDonor5thBaseVariant => "splice_donor_5th_base_variant",
            ConsequenceTerm::SpliceRegionVariant => "splice_region_variant",
            ConsequenceTerm::SpliceDonorRegionVariant => "splice_donor_region_variant",
            ConsequenceTerm::SplicePolypyrimidineTractVariant => {
                "splice_polypyrimidine_tract_variant"
            }
            ConsequenceTerm::StopRetainedVariant => "stop_retained_variant",
            ConsequenceTerm::SynonymousVariant => "synonymous_variant",
            ConsequenceTerm::FivePrimeUtrVariant => "5_prime_UTR_variant",
            ConsequenceTerm::ThreePrimeUtrVariant => "3_prime_UTR_variant",
            ConsequenceTerm::NonCodingTranscriptExonVariant => "non_coding_transcript_exon_variant",
            ConsequenceTerm::IntronVariant => "intron_variant",
            ConsequenceTerm::NonCodingTranscriptVariant => "non_coding_transcript_variant",
            ConsequenceTerm::UpstreamGeneVariant => "upstream_gene_variant",
            ConsequenceTerm::DownstreamGeneVariant => "downstream_gene_variant",
        }
    }
}

impl fmt::Display for ConsequenceTerm {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Why [`VariantMapper::consequence_terms`] states no terms for a change.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Refusal {
    /// The change covers bases on both sides of an exon border, or is an
    /// insertion written between an exon's border and the base beyond it or
    /// between two exons: what the transcript becomes depends on how it is
    /// then spliced. The transcript's first and last bases are borders too.
    AcrossExonBorder,
    /// The change removes every base of an exon, or replaces them all by
    /// another number of bases.
    WholeExon,
    /// The change is written from the 5'UTR into the coding sequence, leaves
    /// the start codon in place and changes a coding base, of which the
    /// protein consequence then says nothing; or it is written from the 5'UTR
    /// into a first codon at which translation does not start.
    AcrossStartCodon,
    /// The change loses the stop and also changes a residue before it; or it
    /// is an insertion or deletion at the stop codon that changes the protein
    /// and neither loses the stop nor only adds residues in frame before it.
    AcrossStopCodon,
    /// The change touches bases only one of the transcript record and the
    /// genome holds, so it is not one change on both; or such bases lie
    /// between it and an exon border, so it is beside the border on one
    /// sequence and not on the other.
    AlignmentGap,
    /// The reference protein reads through a stop codon that is not a
    /// selenocysteine `TGA`, and the protein reading does not read the edited
    /// sequence through it.
    ReadThroughStop,
    /// The coding sequence is open at an end: the record does not carry its
    /// start codon or its stop codon.
    OpenCds,
    /// The last codon of the coding sequence, as the transcript model
    /// declares it, is not a stop codon.
    NoStopCodon,
    /// The change lies more than 5,000 bases from the transcript.
    BeyondFlank,
    /// The description is a cis allele; its members are read one at a time.
    CisAllele,
}

impl fmt::Display for Refusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Refusal::AcrossExonBorder => {
                "lies across an exon border, where its consequence depends on how the \
                 transcript is then spliced"
            }
            Refusal::WholeExon => "removes or replaces every base of an exon",
            Refusal::AcrossStartCodon => {
                "is written across the start of the coding sequence, where its protein \
                 consequence is not known"
            }
            Refusal::AcrossStopCodon => {
                "reaches the stop codon and does more than lose it or add residues before it"
            }
            Refusal::AlignmentGap => {
                "touches bases only one of the transcript record and the genome holds, or has \
                 such bases between it and an exon border"
            }
            Refusal::ReadThroughStop => {
                "is on a coding sequence that reads through a stop codon other than a \
                 selenocysteine TGA, where its protein consequence is not predicted"
            }
            Refusal::OpenCds => {
                "is on a transcript whose coding sequence is open at an end, so the record \
                 lacks its start or its stop codon"
            }
            Refusal::NoStopCodon => {
                "is on a transcript whose coding sequence is not declared to end at a stop codon"
            }
            Refusal::BeyondFlank => "lies more than 5,000 bases from the transcript",
            Refusal::CisAllele => "is a cis allele, whose members are read one at a time",
        })
    }
}

/// What a change covers on a line of numbered bases: a run of them, first and
/// last, or the junction an insertion goes into, after the base named.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Extent {
    Bases(i64, i64),
    Junction(i64),
}

impl Extent {
    /// Whether the change lies in the window `first..=last`: a run when it
    /// covers one of the window's bases, a junction when both bases beside it
    /// are the window's.
    fn within(self, first: i64, last: i64) -> bool {
        match self {
            Extent::Bases(lo, hi) => lo <= last && hi >= first,
            Extent::Junction(after) => after >= first && after < last,
        }
    }

    /// As [`within`](Self::within), with a junction counted when either base
    /// beside it is the window's.
    fn touches(self, first: i64, last: i64) -> bool {
        match self {
            Extent::Bases(..) => self.within(first, last),
            Extent::Junction(after) => after + 1 >= first && after <= last,
        }
    }

    /// The extent counted from `origin` instead of from zero.
    fn from(self, origin: i64) -> Self {
        match self {
            Extent::Bases(lo, hi) => Extent::Bases(lo - origin, hi - origin),
            Extent::Junction(after) => Extent::Junction(after - origin),
        }
    }
}

/// One exon of a placed transcript.
struct Exon {
    /// Its transcript indices, half-open.
    indices: (i64, i64),
    /// Its first and last base on the genome, counted along the transcript's
    /// strand so that the count rises from 5' to 3'.
    along: (i64, i64),
    cigar: String,
}

impl Exon {
    /// Whether the exon's alignment holds a base only one sequence has.
    fn is_gapped(&self) -> bool {
        self.cigar.contains(['I', 'D'])
    }

    /// Whether `extent`, counted from the exon's first transcript base,
    /// pairs with the genome base for base: no base of it, and no base beside
    /// its junction, is one the genome lacks, and no base the transcript
    /// lacks lies inside it or at its junction.
    fn pairs_base_for_base(&self, extent: Extent) -> Result<bool, HgvsError> {
        if self.cigar.is_empty() {
            return Ok(true);
        }
        let mut at = 0i64;
        for op in &Cigar::from_str(&self.cigar)?.ops {
            let len = i64::from(op.len);
            match op.op {
                '=' | 'M' | 'X' => at += len,
                'I' => {
                    if extent.touches(at, at + len - 1) {
                        return Ok(false);
                    }
                    at += len;
                }
                'D' => {
                    let spans = match extent {
                        Extent::Bases(lo, hi) => lo < at && hi >= at,
                        Extent::Junction(after) => after == at - 1,
                    };
                    if spans {
                        return Ok(false);
                    }
                }
                other => {
                    return Err(HgvsError::CigarError(format!(
                        "exon cigar {} holds the op {other}, which an exon's alignment does not",
                        self.cigar
                    )))
                }
            }
        }
        Ok(true)
    }
}

/// The exons of a placed transcript, in transcript order.
struct Layout {
    exons: Vec<Exon>,
    minus: bool,
}

impl Layout {
    fn new(am: &TranscriptMapper) -> Result<Self, HgvsError> {
        let minus = am.transcript.placed()?.strand == Strand::Minus;
        let bounds = am.exon_bounds()?;
        let mut first = 0usize;
        let exons = am
            .exons()?
            .iter()
            .map(|exon| {
                let end = bounds.exon_end(first);
                let (lo, hi) = (
                    i64::from(exon.reference_start.0),
                    i64::from(exon.reference_end.0),
                );
                let placed = Exon {
                    indices: (first as i64, end as i64),
                    along: if minus { (-hi, -lo) } else { (lo, hi) },
                    cigar: exon.cigar.clone(),
                };
                first = end;
                placed
            })
            .collect();
        Ok(Layout { exons, minus })
    }

    /// A genome position counted along the transcript's strand.
    fn along(&self, g: GenomicPos) -> i64 {
        if self.minus {
            -i64::from(g.0)
        } else {
            i64::from(g.0)
        }
    }

    /// The exon holding the transcript index `n`.
    fn exon_of(&self, n: i64) -> Option<usize> {
        self.exons
            .iter()
            .position(|e| e.indices.0 <= n && n < e.indices.1)
    }

    /// Whether the base at `along` the genome is in an exon's span.
    fn in_an_exon(&self, along: i64) -> bool {
        self.exons
            .iter()
            .any(|e| e.along.0 <= along && along <= e.along.1)
    }

    /// The refusal of a run of genome bases `lo..=hi` that covers an exon's
    /// bases together with bases outside it; `None` for a run that covers
    /// none of any exon.
    fn across_a_border(&self, lo: i64, hi: i64) -> Option<Refusal> {
        let mut touched = self
            .exons
            .iter()
            .filter(|e| e.along.0 <= hi && e.along.1 >= lo)
            .peekable();
        touched.peek()?;
        Some(if touched.any(|e| lo <= e.along.0 && e.along.1 <= hi) {
            Refusal::WholeExon
        } else {
            Refusal::AcrossExonBorder
        })
    }
}

/// Whether `edit`, written over `length` bases, takes them out of the
/// sequence: a deletion, or a delins that writes another number of bases.
fn removes_its_range(edit: &NaEdit, length: i64) -> bool {
    match edit {
        NaEdit::Del { .. } => true,
        NaEdit::RefAlt {
            alt: Some(written), ..
        } => written.len() as i64 != length,
        _ => false,
    }
}

/// How many bases an edit that replaces `reference` by `written` writes back
/// as they were, at its 5' end and then at its 3' end; `None` for an edit that
/// changes nothing.
fn kept_ends(reference: &str, written: &str) -> Option<(usize, usize)> {
    let (r, a) = (reference.as_bytes(), written.as_bytes());
    let same = |(x, y): &(&u8, &u8)| x.eq_ignore_ascii_case(y);
    let prefix = r.iter().zip(a).take_while(same).count();
    let suffix = r[prefix..]
        .iter()
        .rev()
        .zip(a[prefix..].iter().rev())
        .take_while(same)
        .count();
    (prefix + suffix < r.len().max(a.len())).then_some((prefix, suffix))
}

/// The run of bases `first..=last` with `kept.0` taken off its 5' end and
/// `kept.1` off its 3' end: what is left of it, or the junction where it was
/// when nothing is.
fn changed_extent(first: i64, last: i64, kept: (usize, usize)) -> Extent {
    let (first, last) = (first + kept.0 as i64, last - kept.1 as i64);
    if last >= first {
        Extent::Bases(first, last)
    } else {
        Extent::Junction(first - 1)
    }
}

/// The terms for what a coding change does to the protein, from the core's
/// reading of it alone, so that every spelling of the change has them.
fn protein_terms(reading: &Reading) -> Result<Vec<ConsequenceTerm>, Refusal> {
    use ConsequenceTerm::*;
    if reading.changes_start() {
        return Ok(vec![StartLost]);
    }
    let (removed, added) = reading.bases_changed();
    let same_length = removed == added;
    let (from, to) = reading.changed_reference_bases();
    let stop_codon = reading.stop_codon_start();
    let in_frame_kind = if !reading.in_frame() {
        FrameshiftVariant
    } else if removed == 0 {
        InframeInsertion
    } else if added == 0 {
        InframeDeletion
    } else {
        ProteinAlteringVariant
    };
    if reading.unchanged() {
        // Bases of the stop codon are among those that differ, or an
        // insertion lies at it or inside it.
        let at_stop_codon = stop_codon.is_some_and(|stop| {
            if same_length {
                to > stop && from < stop + 3
            } else {
                to > stop || (from == to && from >= stop)
            }
        });
        return Ok(vec![if at_stop_codon {
            StopRetainedVariant
        } else if same_length {
            SynonymousVariant
        } else {
            in_frame_kind
        }]);
    }
    if same_length {
        if reading.makes_stop() {
            return Ok(vec![StopGained]);
        }
        if !reading.loses_stop() {
            return Ok(vec![MissenseVariant]);
        }
        return if reading.changes_before_stop() {
            Err(Refusal::AcrossStopCodon)
        } else {
            Ok(vec![StopLost])
        };
    }
    if !reading.changes_before_stop() {
        // The first residue to change is the stop: lost, or still read after
        // residues added in frame before it.
        return if reading.loses_stop() {
            Ok(vec![StopLost])
        } else if reading.in_frame() && removed == 0 {
            Ok(vec![InframeInsertion])
        } else {
            Err(Refusal::AcrossStopCodon)
        };
    }
    if stop_codon.is_some_and(|stop| to > stop) {
        return Err(Refusal::AcrossStopCodon);
    }
    let mut terms = vec![in_frame_kind];
    if reading.makes_stop() {
        terms.push(StopGained);
    }
    Ok(terms)
}

/// The terms of a change wholly inside the intron whose first and last bases
/// are `first` and `last`, by Ensembl's windows: the two bases of each splice
/// site, the fifth base, bases 3 to 6 and 3 to 8 after the donor, 3 to 8 and
/// 3 to 17 before the acceptor. An insertion lies in a window when both bases
/// beside it do, and in the polypyrimidine tract when either does; beside a
/// splice site's two bases it is in the region next to them.
fn intron_terms(extent: Extent, first: i64, last: i64) -> BTreeSet<ConsequenceTerm> {
    use ConsequenceTerm::*;
    let donor = extent.within(first, first + 1);
    let acceptor = extent.within(last - 1, last);
    let fifth = extent.within(first + 4, first + 4);
    let donor_region = !fifth && extent.within(first + 2, first + 5);
    let beside_a_site =
        matches!(extent, Extent::Junction(after) if after == first + 1 || after == last - 2);
    let region = !(donor || acceptor || fifth || donor_region)
        && (extent.within(first + 2, first + 7)
            || extent.within(last - 7, last - 2)
            || beside_a_site);
    [
        (donor, SpliceDonorVariant),
        (acceptor, SpliceAcceptorVariant),
        (fifth, SpliceDonor5thBaseVariant),
        (donor_region, SpliceDonorRegionVariant),
        (region, SpliceRegionVariant),
        (
            extent.touches(last - 16, last - 2),
            SplicePolypyrimidineTractVariant,
        ),
        (
            extent.within(first + 2, last - 2) || beside_a_site,
            IntronVariant,
        ),
    ]
    .into_iter()
    .filter_map(|(holds, term)| holds.then_some(term))
    .collect()
}

impl VariantMapper<'_> {
    /// The consequence terms of a `c.` or `n.` description on its transcript,
    /// most severe first by Ensembl's order: every term that holds, so a
    /// change beside an exon border carries a splice term with its coding
    /// term. Never empty.
    ///
    /// Where the change lies is read from the positions the description
    /// writes, a duplication as the insertion after its last base and a
    /// delins as the bases it changes. What it does to the protein is read
    /// from the edited transcript's codons, as [`c_to_p`](Self::c_to_p) reads
    /// it; `stop_retained_variant` alone joins the two, for a change written
    /// in the coding sequence that leaves the protein and its stop.
    ///
    /// # Errors
    ///
    /// [`HgvsError::NoConsequenceTerms`], with its [`Refusal`], for a change
    /// on a transcript whose terms are not stated.
    /// [`HgvsError::UnsupportedOperation`] for a description that is not one
    /// change of written bases at an exact position on a transcript: a `g.`,
    /// `m.`, `r.` or `p.` description, an identity, an uncertain position,
    /// bases known only by their count or written as `N`, a repeat, a copy
    /// number, a conversion. [`HgvsError::Unplaced`] for a transcript placed
    /// on no genome, whose exons are not known. What validation raises for a
    /// position the transcript does not have or a written base the reference
    /// does not hold.
    pub fn consequence_terms(
        &self,
        var: &SequenceVariant,
    ) -> Result<Vec<ConsequenceTerm>, HgvsError> {
        let terms = match var {
            SequenceVariant::Coding(v) => self.terms_on_transcript(v)?,
            SequenceVariant::NonCoding(v) => self.terms_on_transcript(v)?,
            SequenceVariant::CisPhased(cis) if matches!(cis.coordinate_type(), "c" | "n") => {
                return Err(HgvsError::NoConsequenceTerms {
                    description: var.to_string(),
                    refusal: Refusal::CisAllele,
                })
            }
            _ => {
                return Err(HgvsError::UnsupportedOperation(format!(
                    "{var} is not a c. or n. description, and consequence terms are read on a \
                     transcript"
                )))
            }
        };
        Ok(terms.into_iter().collect())
    }

    fn terms_on_transcript<V: TranscriptVariant>(
        &self,
        v: &V,
    ) -> Result<BTreeSet<ConsequenceTerm>, HgvsError> {
        let described = || format!("{}:{}.{}", v.ac(), v.coordinate_type(), v.posedit());
        let unread = |why: &str| {
            HgvsError::UnsupportedOperation(format!(
                "{} {why}, so it has no consequence terms",
                described()
            ))
        };
        let edit = &v.posedit().edit;
        let pos = match v.posedit().pos.as_ref() {
            Some(pos) if pos.is_exact() => pos,
            Some(_) => return Err(unread("has an uncertain position")),
            None => return Err(unread("names no position")),
        };
        match edit {
            _ if edit.is_identity() => return Err(unread("states its bases unchanged")),
            NaEdit::RefAlt {
                alt: Some(written), ..
            }
            | NaEdit::Ins {
                alt: Some(written), ..
            } if !written
                .bytes()
                .all(|base| b"ACGT".contains(&base.to_ascii_uppercase())) =>
            {
                return Err(unread("writes bases other than A, C, G and T"))
            }
            NaEdit::RefAlt { .. }
            | NaEdit::Del { .. }
            | NaEdit::Dup { .. }
            | NaEdit::Inv { .. }
            | NaEdit::Ins { alt: Some(_), .. } => {}
            _ => {
                return Err(unread(
                    "is not a substitution, deletion, insertion, duplication, inversion or \
                     delins of written bases",
                ))
            }
        }
        let am = TranscriptMapper::new(
            self.transcript((v.ac(), ReadAs::Description(v.coordinate_type())), None)?,
        )?;
        let layout = Layout::new(&am)?;
        let refuse = |refusal| HgvsError::NoConsequenceTerms {
            description: described(),
            refusal,
        };
        if am.transcript.cds_start == CdsStart::Open || am.transcript.cds_end_open {
            return Err(refuse(Refusal::OpenCds));
        }
        self.check_transcript_stated_on(v, &am)?;
        let terms = if has_intronic_offset(pos) {
            self.terms_off_the_record(&am, &layout, pos, edit, &described)
        } else {
            self.terms_on_the_record(v, &am, &layout, pos)
        };
        terms.map_err(|unstated| match unstated {
            Unstated::Refused(refusal) => refuse(refusal),
            Unstated::Error(e) => e,
        })
    }

    /// The terms of a change written with an intronic offset at either end:
    /// in an intron, or beyond the transcript's first or last base.
    fn terms_off_the_record(
        &self,
        am: &TranscriptMapper,
        layout: &Layout,
        pos: &BaseOffsetInterval,
        edit: &NaEdit,
        described: &dyn Fn() -> String,
    ) -> Result<BTreeSet<ConsequenceTerm>, Unstated> {
        use ConsequenceTerm::*;
        let along = |p: &BaseOffsetPosition| -> Result<i64, Unstated> {
            let (lo, hi) = am.position_footprint(p)?.range;
            if lo == hi {
                return Err(Refusal::AlignmentGap.into());
            }
            Ok(layout.along(lo))
        };
        let first = along(&pos.start)?;
        let last = pos.end.as_ref().map(along).transpose()?.unwrap_or(first);
        if last < first {
            return Err(HgvsError::ValidationError(format!(
                "{} runs backwards on the genome",
                described()
            ))
            .into());
        }
        let extent = match edit {
            NaEdit::Ins { .. } => {
                if last != first + 1 {
                    return Err(HgvsError::ValidationError(format!(
                        "{} inserts between two bases that are not neighbours on the genome",
                        described()
                    ))
                    .into());
                }
                Extent::Junction(first)
            }
            _ => {
                if let Some(refusal) = layout.across_a_border(first, last) {
                    let removes = removes_its_range(edit, last - first + 1);
                    return Err(match refusal {
                        Refusal::WholeExon if !removes => Refusal::AcrossExonBorder,
                        refusal => refusal,
                    }
                    .into());
                }
                match edit {
                    NaEdit::Dup { .. } => Extent::Junction(last),
                    NaEdit::RefAlt { alt: Some(_), .. } | NaEdit::Inv { .. } => {
                        let (lo, hi) = am.interval_to_g(pos)?;
                        let mut bases = self
                            .refs
                            .reference(
                                &am.transcript.placed()?.reference_accession,
                                IdentifierType::GenomicAccession,
                            )
                            .slice(lo.0 as usize, hi.0 as usize)?;
                        if layout.minus {
                            bases = crate::utils::reverse_complement(&bases);
                        }
                        let written = match edit {
                            NaEdit::RefAlt {
                                alt: Some(written), ..
                            } => written.clone(),
                            _ => crate::utils::reverse_complement(&bases),
                        };
                        let Some(kept) = kept_ends(&bases, &written) else {
                            return Err(HgvsError::UnsupportedOperation(format!(
                                "{} changes no base, so it has no consequence terms",
                                described()
                            ))
                            .into());
                        };
                        changed_extent(first, last, kept)
                    }
                    _ => Extent::Bases(first, last),
                }
            }
        };
        if let Extent::Junction(after) = extent {
            if layout.in_an_exon(after) || layout.in_an_exon(after + 1) {
                return Err(Refusal::AcrossExonBorder.into());
            }
        }
        let five_prime = match extent {
            Extent::Bases(lo, _) | Extent::Junction(lo) => lo,
        };
        let before = layout
            .exons
            .iter()
            .take_while(|e| e.along.1 < five_prime)
            .count();
        let within = |distance: i64, term| {
            if distance <= FLANK {
                Ok(BTreeSet::from([term]))
            } else {
                Err(Unstated::Refused(Refusal::BeyondFlank))
            }
        };
        // In a flank, a run is as far from the transcript as its nearest
        // base, and an insertion as the base on its far side.
        let Some(following) = layout.exons.get(before) else {
            let nearest = match extent {
                Extent::Bases(lo, _) => lo,
                Extent::Junction(after) => after + 1,
            };
            let end = layout.exons.last().map_or(nearest, |e| e.along.1);
            return within(nearest - end, DownstreamGeneVariant);
        };
        if before == 0 {
            let nearest = match extent {
                Extent::Bases(_, hi) | Extent::Junction(hi) => hi,
            };
            return within(following.along.0 - nearest, UpstreamGeneVariant);
        }
        let mut terms = intron_terms(
            extent,
            layout.exons[before - 1].along.1 + 1,
            following.along.0 - 1,
        );
        if am.transcript.cds_start_index.is_none() {
            terms.insert(NonCodingTranscriptVariant);
        }
        Ok(terms)
    }

    /// The terms of a change written on the transcript record's own bases.
    fn terms_on_the_record<V: TranscriptVariant>(
        &self,
        v: &V,
        am: &TranscriptMapper,
        layout: &Layout,
        pos: &BaseOffsetInterval,
    ) -> Result<BTreeSet<ConsequenceTerm>, Unstated> {
        use ConsequenceTerm::*;
        let edit = &v.posedit().edit;
        let (start, end) = am.interval_to_n(pos)?;
        let (start, end) = (i64::from(start.0), i64::from(end.0));
        let insertion = matches!(edit, NaEdit::Ins { .. });
        let (Some(x), Some(last)) = (layout.exon_of(start), layout.exon_of(end - 1)) else {
            return Err(HgvsError::ValidationError(format!(
                "{} has no bases at transcript indices {start}..{end}",
                v.ac()
            ))
            .into());
        };
        if insertion && end - start != 2 {
            // A projection from the genome writes an insertion beside bases
            // the genome lacks over the whole run of them.
            let exon = &layout.exons[x];
            let over_a_gap = x == last
                && !exon.pairs_base_for_base(Extent::Bases(start, end - 1).from(exon.indices.0))?;
            return Err(if over_a_gap {
                Refusal::AlignmentGap.into()
            } else {
                HgvsError::ValidationError(format!(
                    "{}:{}.{} inserts between two bases that are not neighbours",
                    v.ac(),
                    v.coordinate_type(),
                    v.posedit()
                ))
                .into()
            });
        }
        if x != last {
            let whole = removes_its_range(edit, end - start)
                && layout.exons[x..=last]
                    .iter()
                    .any(|e| start <= e.indices.0 && e.indices.1 <= end);
            return Err(if whole {
                Refusal::WholeExon
            } else {
                Refusal::AcrossExonBorder
            }
            .into());
        }
        let record = self
            .refs
            .reference(v.ac(), IdentifierType::TranscriptAccession);
        let resolved = edit.resolve(&record, start as usize, end as usize)?;
        let Some(kept) = kept_ends(&resolved.ref_, &resolved.alt) else {
            return Err(HgvsError::UnsupportedOperation(format!(
                "{}:{}.{} changes no base, so it has no consequence terms",
                v.ac(),
                v.coordinate_type(),
                v.posedit()
            ))
            .into());
        };
        let extent = changed_extent(resolved.start as i64, resolved.end as i64 - 1, kept);
        let exon = &layout.exons[x];
        let (exon_first, exon_last) = (exon.indices.0, exon.indices.1 - 1);
        if extent == Extent::Bases(exon_first, exon_last)
            && resolved.alt.len() != resolved.ref_.len()
        {
            return Err(Refusal::WholeExon.into());
        }
        // Beyond the transcript's first or last base no intron's splice site
        // says which side of the border an inserted base is on.
        if (x == 0 && extent == Extent::Junction(exon_first - 1))
            || (x + 1 == layout.exons.len() && extent == Extent::Junction(exon_last))
        {
            return Err(Refusal::AcrossExonBorder.into());
        }
        if !exon.pairs_base_for_base(extent.from(exon_first))? {
            return Err(Refusal::AlignmentGap.into());
        }

        let mut terms = BTreeSet::new();
        // Whether `extent` lies in the three bases at an end of the exon
        // `first..=last` that an intron follows, or is the junction there.
        let beside_an_intron = |extent: Extent, (first, last): (i64, i64)| {
            (x > 0 && (extent.within(first, first + 2) || extent == Extent::Junction(first - 1)))
                || (x + 1 < layout.exons.len()
                    && (extent.within(last - 2, last) || extent == Extent::Junction(last)))
        };
        let splice_region = beside_an_intron(extent, (exon_first, exon_last));
        if exon.is_gapped() {
            let along = |n: i64| -> Result<i64, HgvsError> {
                Ok(layout.along(am.n_to_g_range(TranscriptPos(n as i32))?.0))
            };
            let on_genome = match extent {
                Extent::Bases(lo, hi) => Extent::Bases(along(lo)?, along(hi)?),
                Extent::Junction(after) if after >= exon_first => Extent::Junction(along(after)?),
                Extent::Junction(after) => Extent::Junction(along(after + 1)? - 1),
            };
            // A gap between the change and the exon's border puts it beside
            // the border on one sequence and not on the other.
            if beside_an_intron(on_genome, exon.along) != splice_region {
                return Err(Refusal::AlignmentGap.into());
            }
        }
        if splice_region {
            terms.insert(SpliceRegionVariant);
        }
        if am.transcript.cds_start_index.is_none() {
            terms.insert(NonCodingTranscriptExonVariant);
            return Ok(terms);
        }

        let sequence = record.whole()?;
        let (cds_start, cds_end) = cds_bounds(&am.transcript, sequence.len())?;
        let (cds_first, cds_last) = (cds_start as i64, cds_end as i64);
        let ends_at_a_stop = (cds_end + 1 - cds_start).is_multiple_of(3)
            && [&b"TAA"[..], b"TAG", b"TGA"]
                .iter()
                .any(|stop| sequence.as_bytes()[cds_end - 2..=cds_end].eq_ignore_ascii_case(stop));
        if !ends_at_a_stop {
            return Err(Refusal::NoStopCodon.into());
        }
        // An insertion beside the coding sequence is in the UTR it adds to.
        let (in_5_utr, in_3_utr, reaches_cds, past_cds) = match extent {
            Extent::Bases(lo, hi) => (
                lo < cds_first,
                hi > cds_last,
                hi >= cds_first,
                lo > cds_last,
            ),
            Extent::Junction(after) => (
                after < cds_first,
                after >= cds_last,
                after >= cds_first,
                after >= cds_last,
            ),
        };
        if in_5_utr {
            terms.insert(FivePrimeUtrVariant);
        }
        if in_3_utr {
            terms.insert(ThreePrimeUtrVariant);
        }
        if past_cds {
            return Ok(terms);
        }
        let initiates = am.transcript.cds_start == CdsStart::Initiator;
        // Written into the coding sequence, the change leaves it alone when
        // the edited record still ends with all of it.
        let leaves_cds = !reaches_cds || {
            let edited = format!(
                "{}{}{}",
                &sequence[..resolved.start],
                resolved.alt,
                &sequence[resolved.end..]
            );
            let coding = &sequence.as_bytes()[cds_start..];
            edited.len() >= coding.len()
                && edited.as_bytes()[edited.len() - coding.len()..].eq_ignore_ascii_case(coding)
        };
        let placed = match place_on_coding(&sequence, resolved, cds_start, initiates) {
            Placement::FivePrimeUtr if !leaves_cds => return Err(Refusal::AcrossStartCodon.into()),
            Placement::FivePrimeUtr => return Ok(terms),
            Placement::AcrossStart if initiates => {
                terms.insert(StartLost);
                return Ok(terms);
            }
            Placement::AcrossStart => return Err(Refusal::AcrossStartCodon.into()),
            Placement::Cds(placed) => placed,
        };
        let in_cds = |index: usize| {
            index.checked_sub(cds_start).ok_or_else(|| {
                HgvsError::ValidationError(format!("Position {index} before the CDS start"))
            })
        };
        let reading = Reading::new(CodingChange {
            coding: sequence[cds_start..].to_string(),
            cds_len: cds_end + 1 - cds_start,
            end_open: false,
            edit: ResolvedEdit {
                start: in_cds(placed.start)?,
                end: in_cds(placed.end)?,
                ref_: placed.ref_,
                alt: placed.alt,
            },
            protein_ac: String::new(),
            initiates,
        })?;
        if reading.reads_through_another_stop() {
            return Err(Refusal::ReadThroughStop.into());
        }
        terms.extend(protein_terms(&reading)?);
        Ok(terms)
    }
}

/// Why a description's terms are not stated: a refusal of the change, or an
/// error reading it.
enum Unstated {
    Refused(Refusal),
    Error(HgvsError),
}

impl From<Refusal> for Unstated {
    fn from(refusal: Refusal) -> Self {
        Unstated::Refused(refusal)
    }
}

impl From<HgvsError> for Unstated {
    fn from(e: HgvsError) -> Self {
        Unstated::Error(e)
    }
}
