//! The consequence terms of a change on a transcript: what it does to the
//! transcript and its protein, in the Sequence Ontology terms Ensembl's
//! Variant Effect Predictor reports, most severe first.
//!
//! The terms are read from the change, not from its spelling: the bases that
//! differ between the reference and the edited sequence, once the bases a
//! delins writes back are taken off, at every position where the change could
//! equally be written. Where it lies, in an exon, an intron or a UTR, beside
//! an exon border or beyond the transcript, follows from those positions.
//! What it does to the protein is read from the codons of the edited
//! transcript, as its protein consequence is. A change these do not settle is
//! refused with a [`Refusal`]; no term stands in for one that is not known.

use std::collections::BTreeSet;
use std::fmt;
use std::str::FromStr;

use crate::cigar::Cigar;
use crate::coords::SequenceVariant;
use crate::data::{CdsStart, IdentifierType, Strand};
use crate::edits::{NaEdit, ResolvedEdit};
use crate::error::HgvsError;
use crate::mapper::{has_intronic_offset, place_on_coding, Placement, ReadAs};
use crate::protein::{CodingChange, Reading};
use crate::reference::Reference;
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

/// The longest intron Ensembl does not read as one: it takes an intron of
/// thirteen bases or fewer for an artefact of the placement.
const SHORT_INTRON: i64 = 13;

/// The most bases a change is shifted through, or copied, to find where it
/// could equally be written.
const MAX_SHIFT: usize = 100_000;

/// Declares [`Refusal`] and [`Refusal::ALL`] from one list, so that the list
/// of every refusal cannot lack one.
macro_rules! refusals {
    ($($(#[$doc:meta])* $name:ident,)+) => {
        /// Why [`VariantMapper::consequence_terms`] states no terms for a change.
        #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
        #[non_exhaustive]
        pub enum Refusal {
            $($(#[$doc])* $name,)+
        }

        impl Refusal {
            /// Every refusal.
            pub const ALL: &'static [Refusal] = &[$(Refusal::$name),+];
        }
    };
}

refusals! {
    /// The change covers bases on both sides of an exon border, or can be
    /// written on either side of one, or is an insertion at one: what the
    /// transcript becomes depends on how it is then spliced. The transcript's
    /// first and last bases are borders too.
    AcrossExonBorder,
    /// The change removes every base of an exon.
    WholeExon,
    /// The change is in an intron of thirteen bases or fewer, or in the three
    /// exon bases beside one: Ensembl does not read such an intron as one, so
    /// its terms there have no agreed meaning.
    ShortIntron,
    /// The change lies in a repeat inside an intron or a flank, and the
    /// positions at which it could equally be written do not have the same
    /// terms.
    PositionsDiffer,
    /// The change alters the 5'UTR and the coding sequence together and
    /// leaves the first codon in place, so the protein consequence says
    /// nothing of the coding bases it changes; or it reaches from before the
    /// coding sequence into a first codon at which translation does not
    /// start.
    AcrossStartCodon,
    /// The change alters the stop codon so that the stop is lost, and also
    /// changes a residue before it; or it changes the protein at the stop
    /// codon and neither loses the stop nor only adds residues in frame
    /// before it.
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
    /// The terms depend on a codon the coding sequence lacks: it is open at
    /// an end, so the record does not carry its start codon or its stop
    /// codon, or it is numbered from a codon at which translation does not
    /// start and the change lies before that codon.
    OpenCds,
    /// The terms depend on where the coding sequence ends, and the last codon
    /// the transcript model declares is not a stop codon.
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
                "lies across an exon border, or can be written on either side of one, where its \
                 consequence depends on how the transcript is then spliced"
            }
            Refusal::WholeExon => "removes every base of an exon",
            Refusal::ShortIntron => {
                "lies in or beside an intron of thirteen bases or fewer, which Ensembl does not \
                 read as an intron"
            }
            Refusal::PositionsDiffer => {
                "lies in a repeat, and the positions at which it could equally be written do not \
                 have the same terms"
            }
            Refusal::AcrossStartCodon => {
                "changes the coding sequence together with the bases before it, where its \
                 protein consequence is not known"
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
                "has terms that depend on a start or stop codon the transcript's coding \
                 sequence does not carry"
            }
            Refusal::NoStopCodon => {
                "has terms that depend on where the coding sequence ends, and it is not declared \
                 to end at a stop codon"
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

    /// The bases of the run, or the two beside the junction.
    fn ends(self) -> (i64, i64) {
        match self {
            Extent::Bases(lo, hi) => (lo, hi),
            Extent::Junction(after) => (after, after + 1),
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

    /// Whether `extent`, in transcript indices counted from the exon's first,
    /// pairs with the genome base for base: no base of it, and no base beside
    /// its junction, is one the genome lacks, and no base the transcript
    /// lacks lies inside it or at its junction.
    fn pairs_base_for_base(&self, extent: Extent) -> Result<bool, HgvsError> {
        if !self.is_gapped() {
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

/// Where a base lies: in an exon, or among the bases with so many exons
/// before them, which are a flank when none or all are and an intron
/// otherwise.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Zone {
    Exon(usize),
    Between(usize),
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

    fn zone_of(&self, along: i64) -> Zone {
        match self
            .exons
            .iter()
            .position(|e| e.along.0 <= along && along <= e.along.1)
        {
            Some(exon) => Zone::Exon(exon),
            None => Zone::Between(self.exons.iter().take_while(|e| e.along.1 < along).count()),
        }
    }

    /// The zone `extent` lies in; `None` when it lies across an exon border.
    fn zone(&self, extent: Extent) -> Option<Zone> {
        let (five_prime, three_prime) = extent.ends();
        let zone = self.zone_of(five_prime);
        (self.zone_of(three_prime) == zone).then_some(zone)
    }

    /// How many bases the intron before exon `exon` has.
    fn intron_before(&self, exon: usize) -> i64 {
        self.exons[exon].along.0 - self.exons[exon - 1].along.1 - 1
    }
}

/// The transcript and the genome around it as one line of bases on the
/// transcript's strand: the record's bases in an exon, the genome's outside.
struct Line<'m, 's, 'a> {
    am: &'m TranscriptMapper,
    layout: &'m Layout,
    record: &'m str,
    genome: Reference<'s, 'a>,
}

impl Line<'_, '_, '_> {
    fn genomic(&self, along: i64) -> GenomicPos {
        GenomicPos(if self.layout.minus { -along } else { along } as i32)
    }

    /// The transcript index of the base at `along` in `exon`; `None` for a
    /// base the transcript lacks.
    fn index(&self, exon: &Exon, along: i64) -> Option<i64> {
        if !exon.is_gapped() {
            return Some(exon.indices.0 + along - exon.along.0);
        }
        // A genome base at the edge of the alignment has no index either.
        let footprint = self.am.g_to_n_footprint(self.genomic(along)).ok()?;
        (footprint.range.0 != footprint.range.1).then_some(i64::from(footprint.range.0 .0))
    }

    /// Where the transcript index `n` of `exon` lies along the genome.
    fn along_of(&self, exon: &Exon, n: i64) -> Result<i64, HgvsError> {
        if !exon.is_gapped() {
            return Ok(exon.along.0 + n - exon.indices.0);
        }
        Ok(self
            .layout
            .along(self.am.n_to_g_range(TranscriptPos(n as i32))?.0))
    }

    /// The base at `along`, in upper case; `None` where the line has none: a
    /// base the transcript lacks inside an exon, or past an end of the genome.
    fn base(&self, along: i64) -> Result<Option<u8>, HgvsError> {
        if let Zone::Exon(exon) = self.layout.zone_of(along) {
            return Ok(self
                .index(&self.layout.exons[exon], along)
                .and_then(|n| self.record.as_bytes().get(n as usize))
                .map(u8::to_ascii_uppercase));
        }
        let g = self.genomic(along).0;
        if g < 0 {
            return Ok(None);
        }
        let Some(base) = self.genome.base(g as usize)? else {
            return Ok(None);
        };
        Ok(Some(
            if self.layout.minus {
                crate::utils::complement_dna_char(base as char) as u8
            } else {
                base
            }
            .to_ascii_uppercase(),
        ))
    }

    /// Whether the bases at `along` and after it are neighbours on the line:
    /// in an exon aligned with gaps, on the record too.
    fn neighbours(&self, along: i64) -> bool {
        let layout = self.layout;
        match (layout.zone_of(along), layout.zone_of(along + 1)) {
            (Zone::Exon(a), Zone::Exon(b)) if a == b => {
                let exon = &layout.exons[a];
                match (self.index(exon, along), self.index(exon, along + 1)) {
                    (Some(n), Some(next)) => next == n + 1,
                    _ => false,
                }
            }
            (Zone::Exon(a), _) => {
                let exon = &layout.exons[a];
                self.index(exon, along) == Some(exon.indices.1 - 1)
            }
            (_, Zone::Exon(b)) => {
                let exon = &layout.exons[b];
                self.index(exon, along + 1) == Some(exon.indices.0)
            }
            _ => true,
        }
    }

    /// The bases `first..=last`; `None` where they are not one unbroken run.
    fn span(&self, first: i64, last: i64) -> Result<Option<Vec<u8>>, HgvsError> {
        let mut bases = Vec::new();
        for along in first..=last {
            let Some(base) = self.base(along)? else {
                return Ok(None);
            };
            if along < last && !self.neighbours(along) {
                return Ok(None);
            }
            bases.push(base);
        }
        Ok(Some(bases))
    }

    /// Every position at which a deletion of `lo..=hi` could equally be
    /// written, 5'-most first.
    fn deletions(&self, lo: i64, hi: i64) -> Result<Vec<Extent>, HgvsError> {
        let (mut left, mut right) = (0, 0);
        while self.neighbours(lo - left - 1)
            && self.base(lo - left - 1)?.is_some()
            && self.base(lo - left - 1)? == self.base(hi - left)?
        {
            left += 1;
            shift_within_bounds(left)?;
        }
        while self.neighbours(hi + right)
            && self.base(hi + right + 1)?.is_some()
            && self.base(hi + right + 1)? == self.base(lo + right)?
        {
            right += 1;
            shift_within_bounds(right)?;
        }
        Ok((-left..=right)
            .map(|shift| Extent::Bases(lo + shift, hi + shift))
            .collect())
    }

    /// Every position at which an insertion of `bases` after `after` could
    /// equally be written, 5'-most first.
    fn insertions(&self, after: i64, bases: &[u8]) -> Result<Vec<Extent>, HgvsError> {
        let n = bases.len() as i64;
        let cyclic = |i: i64| bases[i.rem_euclid(n) as usize];
        let (mut left, mut right) = (0, 0);
        while self.neighbours(after - left - 1)
            && self.base(after - left)? == Some(cyclic(-left - 1))
        {
            left += 1;
            shift_within_bounds(left)?;
        }
        while self.neighbours(after + right + 1)
            && self.base(after + right + 1)? == Some(cyclic(right))
        {
            right += 1;
            shift_within_bounds(right)?;
        }
        Ok((-left..=right)
            .map(|shift| Extent::Junction(after + shift))
            .collect())
    }
}

fn shift_within_bounds(shift: i64) -> Result<(), HgvsError> {
    if shift as usize > MAX_SHIFT {
        return Err(HgvsError::UnsupportedOperation(format!(
            "the change lies in a repeat of more than {MAX_SHIFT} bases, too long to find every \
             position it could be written at"
        )));
    }
    Ok(())
}

/// What a description does to the line of bases around its transcript.
enum Change {
    /// As many bases written as there were: each run of bases that differ,
    /// and what is written from the first of them to the last.
    Rewritten { runs: Vec<Extent>, written: Vec<u8> },
    /// Bases replaced by another number of bases, with no base in common at
    /// either end.
    Replaced { run: Extent, added: Vec<u8> },
    /// Bases removed, at each position the deletion could be written.
    Removed(Vec<Extent>),
    /// Bases added, at each position the insertion could be written; `added`
    /// is the bases as the 3'-most position inserts them.
    Added { at: Vec<Extent>, added: Vec<u8> },
}

impl Change {
    /// The change that puts `added` in place of the `removed` bases from
    /// `first` on, which have no base in common with it at either end;
    /// `None` when it changes nothing.
    fn of(
        line: &Line,
        first: i64,
        removed: i64,
        mut added: Vec<u8>,
    ) -> Result<Option<Self>, Unstated> {
        added.make_ascii_uppercase();
        let last = first + removed - 1;
        Ok(Some(if added.is_empty() {
            if removed == 0 {
                return Ok(None);
            }
            Change::Removed(line.deletions(first, last)?)
        } else if removed == 0 {
            let at = line.insertions(first - 1, &added)?;
            // Each position further 3' inserts the bases turned by one.
            let written_at = at.iter().position(|e| *e == Extent::Junction(first - 1));
            let turns = at.len() - 1 - written_at.unwrap_or(0);
            let n = added.len();
            added.rotate_left(turns % n);
            Change::Added { at, added }
        } else if removed == added.len() as i64 {
            let Some(reference) = line.span(first, last)? else {
                return Err(Refusal::AlignmentGap.into());
            };
            let mut runs: Vec<Extent> = Vec::new();
            for (at, (was, is)) in (first..).zip(reference.iter().zip(&added)) {
                if was == is {
                    continue;
                }
                match runs.last_mut() {
                    Some(Extent::Bases(_, last)) if *last + 1 == at => *last = at,
                    _ => runs.push(Extent::Bases(at, at)),
                }
            }
            Change::Rewritten {
                runs,
                written: added,
            }
        } else {
            Change::Replaced {
                run: Extent::Bases(first, last),
                added,
            }
        }))
    }

    /// The change of a description that writes `written` over the line's
    /// bases `first..=last`, read from either end no further than it writes.
    fn written_over(
        line: &Line,
        first: i64,
        last: i64,
        written: &[u8],
    ) -> Result<Option<Self>, Unstated> {
        // A base past a break in the line is not one the description writes
        // back: the bases it is written over are the record's there.
        let (prefix, suffix) = written_back(
            (last - first + 1) as usize,
            written,
            |i| {
                let at = first + i as i64;
                Ok(if i > 0 && !line.neighbours(at - 1) {
                    None
                } else {
                    line.base(at)?
                })
            },
            |i| {
                let at = last - i as i64;
                Ok(if i > 0 && !line.neighbours(at) {
                    None
                } else {
                    line.base(at)?
                })
            },
        )?;
        Change::of(
            line,
            first + prefix as i64,
            last - first + 1 - (prefix + suffix) as i64,
            written[prefix..written.len() - suffix].to_vec(),
        )
    }

    /// Every extent the change has: its runs, or each position it could be
    /// written at.
    fn extents(&self) -> &[Extent] {
        match self {
            Change::Rewritten { runs, .. } => runs,
            Change::Replaced { run, .. } => std::slice::from_ref(run),
            Change::Removed(at) | Change::Added { at, .. } => at,
        }
    }

    /// The extents the change is read at inside an exon: its runs, or the
    /// 3'-most position it could be written at.
    fn read_at(&self) -> &[Extent] {
        match self {
            Change::Removed(at) | Change::Added { at, .. } => &at[at.len() - 1..],
            other => other.extents(),
        }
    }

    /// Whether the change takes bases out, or puts another number in their
    /// place.
    fn removes(&self) -> bool {
        matches!(self, Change::Replaced { .. } | Change::Removed(_))
    }

    /// Whether the change could be written at more than one position.
    fn shifts(&self) -> bool {
        matches!(self, Change::Removed(_) | Change::Added { .. })
    }
}

/// How many bases `written` gives back of the `length` reference bases it is
/// written over: at its start, then at its end among those that remain.
/// `head(i)` and `tail(i)` are the reference's base `i` from its first and
/// from its last, `None` where it has none to give back.
fn written_back(
    length: usize,
    written: &[u8],
    head: impl Fn(usize) -> Result<Option<u8>, HgvsError>,
    tail: impl Fn(usize) -> Result<Option<u8>, HgvsError>,
) -> Result<(usize, usize), HgvsError> {
    let most = length.min(written.len());
    let same = |was: Option<u8>, is: u8| was.is_some_and(|was| was.eq_ignore_ascii_case(&is));
    let mut prefix = 0;
    while prefix < most && same(head(prefix)?, written[prefix]) {
        prefix += 1;
    }
    let mut suffix = 0;
    while prefix + suffix < most && same(tail(suffix)?, written[written.len() - 1 - suffix]) {
        suffix += 1;
    }
    Ok((prefix, suffix))
}

/// The terms for what a coding change does to the protein, from the core's
/// reading of it alone, so that every spelling of the change has them.
/// `differs_in_stop_codon` says, for a change of as many bases as it
/// replaces, whether a base of the stop codon is among those that differ.
fn protein_terms(
    reading: &Reading,
    differs_in_stop_codon: bool,
) -> Result<Vec<ConsequenceTerm>, Refusal> {
    use ConsequenceTerm::*;
    if reading.changes_start() {
        return Ok(vec![StartLost]);
    }
    let (removed, added) = reading.bases_changed();
    let same_length = removed == added;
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
        let (from, to) = reading.changed_reference_bases();
        let at_stop_codon = if same_length {
            differs_in_stop_codon
        } else {
            reading
                .stop_codon_start()
                .is_some_and(|stop| to > stop || (from == to && from >= stop))
        };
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
    // With the stop lost, the bases added or removed past the last residue
    // count for nothing in the frame.
    let (_, to) = reading.changed_reference_bases();
    let reaches_the_stop_codon = reading.stop_codon_start().is_some_and(|stop| to > stop);
    if reading.loses_stop() && (reading.in_frame() || reaches_the_stop_codon) {
        return Err(Refusal::AcrossStopCodon);
    }
    let mut terms = vec![in_frame_kind];
    if reading.makes_stop() {
        terms.push(StopGained);
    }
    Ok(terms)
}

/// The terms of a change whose `extents` lie inside the intron with first
/// and last bases `first` and `last`, by Ensembl's windows: the two bases of
/// each splice site, the fifth base, bases 3 to 6 and 3 to 8 after the donor,
/// 3 to 8 and 3 to 17 before the acceptor. An insertion lies in a window when
/// both bases beside it do, and in the polypyrimidine tract when either does;
/// beside a splice site's two bases it is in the region next to them.
fn intron_terms(extents: &[Extent], first: i64, last: i64) -> BTreeSet<ConsequenceTerm> {
    use ConsequenceTerm::*;
    let any = |holds: &dyn Fn(Extent) -> bool| extents.iter().any(|e| holds(*e));
    let donor = any(&|e| e.within(first, first + 1));
    let acceptor = any(&|e| e.within(last - 1, last));
    let fifth = any(&|e| e.within(first + 4, first + 4));
    let donor_region = !fifth && any(&|e| e.within(first + 2, first + 5));
    let beside_a_site =
        |e| matches!(e, Extent::Junction(after) if after == first + 1 || after == last - 2);
    let region = !(donor || acceptor || fifth || donor_region)
        && any(&|e| {
            e.within(first + 2, first + 7) || e.within(last - 7, last - 2) || beside_a_site(e)
        });
    [
        (donor, SpliceDonorVariant),
        (acceptor, SpliceAcceptorVariant),
        (fifth, SpliceDonor5thBaseVariant),
        (donor_region, SpliceDonorRegionVariant),
        (region, SpliceRegionVariant),
        (
            any(&|e| e.touches(last - 16, last - 2)),
            SplicePolypyrimidineTractVariant,
        ),
        (
            any(&|e| e.within(first + 2, last - 2) || beside_a_site(e)),
            IntronVariant,
        ),
    ]
    .into_iter()
    .filter_map(|(holds, term)| holds.then_some(term))
    .collect()
}

/// The one answer every position of a change in a repeat has; a refusal
/// where they do not agree.
fn the_same_at_each<T: PartialEq>(
    extents: &[Extent],
    answer: impl Fn(Extent) -> T,
) -> Result<T, Unstated> {
    let mut answers = extents.iter().map(|e| answer(*e));
    let first = answers
        .next()
        .ok_or_else(|| HgvsError::ValidationError("a change with no position".into()))?;
    if answers.all(|other| other == first) {
        Ok(first)
    } else {
        Err(Refusal::PositionsDiffer.into())
    }
}

impl VariantMapper<'_> {
    /// The consequence terms of a `c.` or `n.` description on its transcript,
    /// most severe first by Ensembl's order: every term that holds, so a
    /// change beside an exon border carries a splice term with its coding
    /// term. Never empty.
    ///
    /// The terms are those of the change, whichever way it is spelled: of the
    /// bases that differ, once the bases a delins writes back are taken off,
    /// and, for an insertion or deletion in a repeat, of the 3'-most position
    /// in its exon, or of every position alike in an intron. What it does to
    /// the protein is read from the edited transcript's codons, as
    /// [`c_to_p`](Self::c_to_p) reads it.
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
    /// does not hold, and a [`HgvsError::ValidationError`] for a transcript
    /// model whose coding sequence does not lie in its record.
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
            NaEdit::RefAlt { alt: Some(_), .. }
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
        // A position numbered from a codon the record lacks is nowhere.
        if std::iter::once(&pos.start)
            .chain(&pos.end)
            .any(|p| am.check_anchor(p.anchor).is_err())
        {
            return Err(refuse(Refusal::OpenCds));
        }
        self.check_transcript_stated_on(v, &am)?;
        let record = self
            .refs
            .reference(v.ac(), IdentifierType::TranscriptAccession)
            .whole()?;
        let line = Line {
            am: &am,
            layout: &layout,
            record: &record,
            genome: self.refs.reference(
                &am.transcript.placed()?.reference_accession,
                IdentifierType::GenomicAccession,
            ),
        };
        let unstated = |unstated| match unstated {
            Unstated::Refused(refusal) => refuse(refusal),
            Unstated::Error(e) => e,
        };
        let change = if has_intronic_offset(pos) {
            Self::change_off_the_record(&line, pos, edit, &described)
        } else {
            self.change_on_the_record(v, &line, pos, &described)
        }
        .map_err(unstated)?
        .ok_or_else(|| unread("changes no base"))?;
        Self::terms_of(&line, &change).map_err(unstated)
    }

    /// The change of a description written on the transcript record's own
    /// bases.
    fn change_on_the_record<V: TranscriptVariant>(
        &self,
        v: &V,
        line: &Line,
        pos: &BaseOffsetInterval,
        described: &dyn Fn() -> String,
    ) -> Result<Option<Change>, Unstated> {
        let (layout, edit) = (line.layout, &v.posedit().edit);
        let (start, end) = line.am.interval_to_n(pos)?;
        let (start, end) = (i64::from(start.0), i64::from(end.0));
        let (Some(x), Some(last)) = (layout.exon_of(start), layout.exon_of(end - 1)) else {
            return Err(HgvsError::ValidationError(format!(
                "{} has no bases at transcript indices {start}..{end}",
                v.ac()
            ))
            .into());
        };
        let exon = &layout.exons[x];
        let insertion = matches!(edit, NaEdit::Ins { .. });
        if x != last {
            // An insertion between two exons names no one place on the
            // genome; any other range covers the introns between its ends.
            if insertion {
                return Err(Refusal::AcrossExonBorder.into());
            }
            let last_exon = &layout.exons[last];
            if !(exon.pairs_base_for_base(Extent::Bases(
                start - exon.indices.0,
                start - exon.indices.0,
            ))? && last_exon.pairs_base_for_base(Extent::Bases(
                end - 1 - last_exon.indices.0,
                end - 1 - last_exon.indices.0,
            ))?) {
                return Err(Refusal::AlignmentGap.into());
            }
            return Self::change_on_the_line(
                line,
                line.along_of(exon, start)?,
                line.along_of(last_exon, end - 1)?,
                edit,
                described,
            );
        }
        if insertion && end - start != 2 {
            // A projection from the genome writes an insertion beside bases
            // the genome lacks over the whole run of them.
            let over_a_gap = !exon.pairs_base_for_base(Extent::Bases(
                start - exon.indices.0,
                end - 1 - exon.indices.0,
            ))?;
            return Err(if over_a_gap {
                Refusal::AlignmentGap.into()
            } else {
                HgvsError::ValidationError(format!(
                    "{} inserts between two bases that are not neighbours",
                    described()
                ))
                .into()
            });
        }
        let resolved = edit.resolve(
            &self
                .refs
                .reference(v.ac(), IdentifierType::TranscriptAccession),
            start as usize,
            end as usize,
        )?;
        let (reference, written) = (resolved.ref_.as_bytes(), resolved.alt.as_bytes());
        let (prefix, suffix) = written_back(
            reference.len(),
            written,
            |i| Ok(Some(reference[i])),
            |i| Ok(Some(reference[reference.len() - 1 - i])),
        )?;
        // What is left once the bases written back are taken off, in
        // transcript indices: `removed` bases from `from` on.
        let from = (resolved.start + prefix) as i64;
        let removed = (reference.len() - prefix - suffix) as i64;
        let added = &written[prefix..written.len() - suffix];
        if removed == 0 && added.is_empty() {
            return Ok(None);
        }
        let left = if removed == 0 {
            Extent::Junction(from - 1 - exon.indices.0)
        } else {
            Extent::Bases(from - exon.indices.0, from + removed - 1 - exon.indices.0)
        };
        if !exon.pairs_base_for_base(left)? {
            return Err(Refusal::AlignmentGap.into());
        }
        let first = if removed > 0 {
            line.along_of(exon, from)?
        } else if from == exon.indices.0 {
            exon.along.0
        } else {
            line.along_of(exon, from - 1)? + 1
        };
        Change::of(line, first, removed, added.to_vec())
    }

    /// The change of a description written with an intronic offset at either
    /// end.
    fn change_off_the_record(
        line: &Line,
        pos: &BaseOffsetInterval,
        edit: &NaEdit,
        described: &dyn Fn() -> String,
    ) -> Result<Option<Change>, Unstated> {
        let along = |p: &BaseOffsetPosition| -> Result<i64, Unstated> {
            let (lo, hi) = line.am.position_footprint(p)?.range;
            if lo == hi {
                return Err(Refusal::AlignmentGap.into());
            }
            Ok(line.layout.along(lo))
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
        if let NaEdit::Ins { alt, .. } = edit {
            if last != first + 1 {
                return Err(HgvsError::ValidationError(format!(
                    "{} inserts between two bases that are not neighbours on the genome",
                    described()
                ))
                .into());
            }
            let added = alt.as_deref().unwrap_or_default().as_bytes();
            return Change::of(line, last, 0, added.to_vec());
        }
        Self::change_on_the_line(line, first, last, edit, described)
    }

    /// The change of a deletion, duplication, inversion or delins written
    /// over the line's bases `first..=last`.
    fn change_on_the_line(
        line: &Line,
        first: i64,
        last: i64,
        edit: &NaEdit,
        described: &dyn Fn() -> String,
    ) -> Result<Option<Change>, Unstated> {
        let length = last - first + 1;
        match edit {
            NaEdit::Del { .. } => return Change::of(line, first, length, Vec::new()),
            NaEdit::RefAlt {
                alt: Some(written), ..
            } => return Change::written_over(line, first, last, written.as_bytes()),
            // A copy of bases on both sides of an exon border can be written
            // in at the border, wherever its range is shifted to.
            NaEdit::Dup { .. } if line.layout.zone(Extent::Bases(first, last)).is_none() => {
                return Err(Refusal::AcrossExonBorder.into())
            }
            NaEdit::Dup { .. } | NaEdit::Inv { .. } => {}
            other => {
                return Err(HgvsError::UnsupportedOperation(format!(
                    "{} has an edit, {other:?}, with no consequence terms",
                    described()
                ))
                .into())
            }
        }
        if length as usize > MAX_SHIFT {
            return Err(HgvsError::UnsupportedOperation(format!(
                "{} copies or turns more than {MAX_SHIFT} bases, too many to read for its \
                 consequence terms",
                described()
            ))
            .into());
        }
        let Some(reference) = line.span(first, last)? else {
            return Err(Refusal::AlignmentGap.into());
        };
        if matches!(edit, NaEdit::Dup { .. }) {
            return Change::of(line, last + 1, 0, reference);
        }
        let turned: Vec<u8> = reference
            .iter()
            .rev()
            .map(|base| crate::utils::complement_dna_char(*base as char) as u8)
            .collect();
        Change::written_over(line, first, last, &turned)
    }

    /// The terms of `change`, by the zone it lies in.
    fn terms_of(line: &Line, change: &Change) -> Result<BTreeSet<ConsequenceTerm>, Unstated> {
        use ConsequenceTerm::*;
        let layout = line.layout;
        let extents = change.extents();
        let zones: Vec<Option<Zone>> = extents.iter().map(|e| layout.zone(*e)).collect();
        let zone = match zones.first() {
            Some(Some(zone)) if zones.iter().all(|other| *other == Some(*zone)) => *zone,
            _ => {
                // It covers an exon border, or can be written on either side.
                let whole = change.removes()
                    && extents.iter().any(|extent| {
                        let (lo, hi) = extent.ends();
                        matches!(extent, Extent::Bases(..))
                            && layout
                                .exons
                                .iter()
                                .any(|e| lo <= e.along.0 && e.along.1 <= hi)
                    });
                return Err(if whole {
                    Refusal::WholeExon
                } else {
                    Refusal::AcrossExonBorder
                }
                .into());
            }
        };
        let exons = layout.exons.len();
        let within_the_flank = |distance: i64| distance <= FLANK;
        match zone {
            Zone::Exon(x) => Self::terms_in_exon(line, x, change),
            // In a flank, a run is as far from the transcript as its nearest
            // base, and an insertion as the base on its far side.
            Zone::Between(0) => {
                let start = layout.exons[0].along.0;
                let near = |e: Extent| match e {
                    Extent::Bases(_, hi) | Extent::Junction(hi) => within_the_flank(start - hi),
                };
                Self::flank_term(change, near, UpstreamGeneVariant)
            }
            Zone::Between(before) if before == exons => {
                let end = layout.exons[exons - 1].along.1;
                let near = |e: Extent| match e {
                    Extent::Bases(lo, _) => within_the_flank(lo - end),
                    Extent::Junction(after) => within_the_flank(after + 1 - end),
                };
                Self::flank_term(change, near, DownstreamGeneVariant)
            }
            Zone::Between(before) => {
                let (first, last) = (
                    layout.exons[before - 1].along.1 + 1,
                    layout.exons[before].along.0 - 1,
                );
                if last - first < SHORT_INTRON {
                    return Err(Refusal::ShortIntron.into());
                }
                let mut terms = if change.shifts() {
                    the_same_at_each(extents, |e| intron_terms(&[e], first, last))?
                } else {
                    intron_terms(extents, first, last)
                };
                if line.am.transcript.cds_start_index.is_none() {
                    terms.insert(NonCodingTranscriptVariant);
                }
                Ok(terms)
            }
        }
    }

    /// `term` for a change in a flank that is `near` enough to the
    /// transcript at every position it could be written at.
    fn flank_term(
        change: &Change,
        near: impl Fn(Extent) -> bool,
        term: ConsequenceTerm,
    ) -> Result<BTreeSet<ConsequenceTerm>, Unstated> {
        let is_near = if change.shifts() {
            the_same_at_each(change.extents(), near)?
        } else {
            change.extents().iter().any(|e| near(*e))
        };
        if is_near {
            Ok(BTreeSet::from([term]))
        } else {
            Err(Refusal::BeyondFlank.into())
        }
    }

    /// The terms of a change inside exon `x`: read, for an insertion or
    /// deletion in a repeat, at the 3'-most position it could be written at.
    fn terms_in_exon(
        line: &Line,
        x: usize,
        change: &Change,
    ) -> Result<BTreeSet<ConsequenceTerm>, Unstated> {
        use ConsequenceTerm::*;
        let (layout, transcript) = (line.layout, &line.am.transcript);
        let exon = &layout.exons[x];
        let (exon_first, exon_last) = (exon.indices.0, exon.indices.1 - 1);
        let on_genome = change.read_at();
        // A genome base the transcript lacks has no index on the record.
        let index = |along: i64| line.index(exon, along).ok_or(Refusal::AlignmentGap);
        let on_record = on_genome
            .iter()
            .map(|extent| {
                Ok(match extent {
                    Extent::Bases(lo, hi) => Extent::Bases(index(*lo)?, index(*hi)?),
                    Extent::Junction(after) => Extent::Junction(index(*after)?),
                })
            })
            .collect::<Result<Vec<_>, Refusal>>()?;
        for extent in &on_record {
            let in_exon = match *extent {
                Extent::Bases(lo, hi) => Extent::Bases(lo - exon_first, hi - exon_first),
                Extent::Junction(after) => Extent::Junction(after - exon_first),
            };
            if !exon.pairs_base_for_base(in_exon)? {
                return Err(Refusal::AlignmentGap.into());
            }
        }
        if change.removes() && on_record == [Extent::Bases(exon_first, exon_last)] {
            return Err(Refusal::WholeExon.into());
        }

        let mut terms = BTreeSet::new();
        // Whether an extent lies in the three bases at the start, or at the
        // end, of the exon `first..=last`, where an intron is beside them.
        let at_the_start = |extents: &[Extent], first: i64| {
            x > 0 && extents.iter().any(|e| e.within(first, first + 2))
        };
        let at_the_end = |extents: &[Extent], last: i64| {
            x + 1 < layout.exons.len() && extents.iter().any(|e| e.within(last - 2, last))
        };
        let (starts, ends) = (
            at_the_start(&on_record, exon_first),
            at_the_end(&on_record, exon_last),
        );
        // A gap between the change and the exon's border puts it beside the
        // border on one sequence and not on the other.
        if exon.is_gapped()
            && (
                at_the_start(on_genome, exon.along.0),
                at_the_end(on_genome, exon.along.1),
            ) != (starts, ends)
        {
            return Err(Refusal::AlignmentGap.into());
        }
        if (starts && layout.intron_before(x) <= SHORT_INTRON)
            || (ends && layout.intron_before(x + 1) <= SHORT_INTRON)
        {
            return Err(Refusal::ShortIntron.into());
        }
        if starts || ends {
            terms.insert(SpliceRegionVariant);
        }
        let (Some(cds_start), Some(cds_end)) =
            (transcript.cds_start_index, transcript.cds_end_index)
        else {
            terms.insert(NonCodingTranscriptExonVariant);
            return Ok(terms);
        };
        let record = line.record;
        let (cds_start, cds_end) = match (usize::try_from(cds_start.0), usize::try_from(cds_end.0))
        {
            (Ok(start), Ok(end)) if start <= end && end < record.len() => (start, end),
            _ => {
                return Err(HgvsError::ValidationError(format!(
                "{}: its CDS, transcript indices {} to {}, does not lie in its record of {} bases",
                transcript.ac,
                cds_start.0,
                cds_end.0,
                record.len()
            ))
                .into())
            }
        };

        let ends_at_a_stop = (cds_end + 1 - cds_start).is_multiple_of(3)
            && [&b"TAA"[..], b"TAG", b"TGA"]
                .iter()
                .any(|stop| record.as_bytes()[cds_end - 2..=cds_end].eq_ignore_ascii_case(stop));
        let end_is_known = || {
            if transcript.cds_end_open {
                Err(Refusal::OpenCds)
            } else if !ends_at_a_stop {
                Err(Refusal::NoStopCodon)
            } else {
                Ok(())
            }
        };

        // The change as one edit of the record: the bases from the first
        // that differs to the last, and what stands in their place.
        let (from, to) = (
            on_record[0].ends().0 as usize,
            on_record[on_record.len() - 1].ends().1 as usize,
        );
        let edit = match change {
            Change::Rewritten { written: added, .. } | Change::Replaced { added, .. } => {
                ResolvedEdit {
                    start: from,
                    end: to + 1,
                    ref_: record[from..=to].to_string(),
                    alt: String::from_utf8_lossy(added).into_owned(),
                }
            }
            Change::Removed(_) => ResolvedEdit {
                start: from,
                end: to + 1,
                ref_: record[from..=to].to_string(),
                alt: String::new(),
            },
            Change::Added { added, .. } => ResolvedEdit {
                start: to,
                end: to,
                ref_: String::new(),
                alt: String::from_utf8_lossy(added).into_owned(),
            },
        };
        let edited = format!(
            "{}{}{}",
            &record[..edit.start],
            edit.alt,
            &record[edit.end..]
        );
        let (edited, reference) = (edited.as_bytes(), record.as_bytes());
        let (through_the_stop, from_the_start) = (&reference[..=cds_end], &reference[cds_start..]);
        // The change does not lie past the first codon, and the record still
        // ends with its coding sequence and what follows: the change is
        // before the coding sequence, however it is written. One that lies
        // past the first codon leaves translation starting where it did, and
        // is read by its codons.
        if edit.start < cds_start + 3
            && edited.len() >= from_the_start.len()
            && edited[edited.len() - from_the_start.len()..].eq_ignore_ascii_case(from_the_start)
        {
            if transcript.cds_start != CdsStart::Initiator {
                return Err(Refusal::OpenCds.into());
            }
            terms.insert(FivePrimeUtrVariant);
            return Ok(terms);
        }
        // It still begins with everything through the stop codon: the change
        // is after the coding sequence.
        if edited.len() >= through_the_stop.len()
            && edited[..through_the_stop.len()].eq_ignore_ascii_case(through_the_stop)
        {
            end_is_known()?;
            terms.insert(ThreePrimeUtrVariant);
            return Ok(terms);
        }
        if transcript.cds_start == CdsStart::Open {
            return Err(Refusal::OpenCds.into());
        }
        end_is_known()?;
        let initiates = transcript.cds_start == CdsStart::Initiator;
        if edit.start < cds_start && initiates {
            terms.insert(FivePrimeUtrVariant);
        }
        if edit.end > cds_end + 1 {
            terms.insert(ThreePrimeUtrVariant);
        }
        let placed = match place_on_coding(record, edit, cds_start, initiates) {
            Placement::Cds(placed) => placed,
            Placement::AcrossStart if initiates => {
                terms.insert(StartLost);
                return Ok(terms);
            }
            Placement::AcrossStart | Placement::FivePrimeUtr => {
                return Err(Refusal::AcrossStartCodon.into())
            }
        };
        let in_cds = |index: usize| {
            index.checked_sub(cds_start).ok_or_else(|| {
                HgvsError::ValidationError(format!("Position {index} before the CDS start"))
            })
        };
        let reading = Reading::new(CodingChange {
            coding: record[cds_start..].to_string(),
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
        let differs_in_stop_codon = reading.stop_codon_start().is_some_and(|stop| {
            let first = (cds_start + stop) as i64;
            matches!(change, Change::Rewritten { .. })
                && on_record.iter().any(|e| e.within(first, first + 2))
        });
        terms.extend(protein_terms(&reading, differs_in_stop_codon)?);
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
