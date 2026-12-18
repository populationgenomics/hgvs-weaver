use crate::cigar::Projected;
use crate::data::{malformed, ExonData, Placement, Strand, TranscriptData};
use crate::error::HgvsError;
use crate::normalize::ExonBounds;
use crate::structs::{
    Anchor, BaseOffsetInterval, BaseOffsetPosition, GenomicPos, IntronicOffset, TranscriptPos,
};

/// What a transcript index occupies on the genome.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct Footprint {
    /// The half-open genomic range: one base, or none for a base the genome
    /// lacks, whose empty range `[at, at)` sits between genome bases `at - 1`
    /// and `at`.
    pub range: (GenomicPos, GenomicPos),
    /// For a base the genome lacks, the whole run of such bases it belongs
    /// to, as half-open transcript indices. No position inside the run exists
    /// on the genome, so the run is the unit the genome can describe.
    pub gap_run: Option<(TranscriptPos, TranscriptPos)>,
}

/// What a genomic position occupies on the transcript.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct GenomicFootprint {
    /// The half-open transcript index range: one base, or none for a base the
    /// transcript lacks, whose empty range `[at, at)` sits between transcript
    /// indices `at - 1` and `at`. An intronic position has the exon base its
    /// offset counts from.
    pub range: (TranscriptPos, TranscriptPos),
    /// For a base the transcript lacks, the whole run of such genome bases it
    /// belongs to, as a half-open genomic range, low to high. No index inside
    /// the run exists on the transcript, so the run is the unit the transcript
    /// can describe.
    pub gap_run: Option<(GenomicPos, GenomicPos)>,
    /// Zero in an exon; otherwise the signed intronic offset from `range`'s base.
    pub offset: IntronicOffset,
}

/// Projects positions between a single transcript and the genome.
#[non_exhaustive]
pub struct TranscriptMapper {
    /// The transcript model providing exon and CDS information.
    pub transcript: TranscriptData,
    /// The exons aligned to the genome, for a placed transcript.
    aligned: Option<Aligned>,
}

/// A placed transcript's exons, in transcript order, each with the mapper of
/// its alignment where that is not a plain match.
struct Aligned {
    exons: Vec<ExonData>,
    cigar_mappers: Vec<Option<crate::cigar::CigarMapper>>,
}

impl Aligned {
    /// The exons of `placement`, the placement of the transcript `ac`, once
    /// they are found to lie on the placement's strand, each over a genomic span
    /// that runs forwards and that its alignment covers, in one order along
    /// the genome and the transcript, with no base of the genome in two of
    /// them.
    fn new(ac: &str, placement: &Placement) -> Result<Self, HgvsError> {
        if placement.exons.is_empty() {
            return Err(malformed(ac, "its placement has no exon"));
        }
        for exon in &placement.exons {
            let (start, end) = (exon.reference_start.0, exon.reference_end.0);
            // The half-open end of the span, `end + 1`, is a position too.
            if start < 0 || end < start || end == i32::MAX {
                return Err(malformed(
                    ac,
                    format_args!("an exon spans the genomic indices {start} to {end}"),
                ));
            }
            if exon.alt_strand != placement.strand {
                return Err(malformed(
                    ac,
                    format_args!(
                        "the exon at the genomic indices {start} to {end} is on the other \
                         strand from its placement"
                    ),
                ));
            }
        }
        let mut exons = placement.exons.to_vec();
        if placement.strand == Strand::Plus {
            exons.sort_by_key(|e| e.reference_start.0);
        } else {
            exons.sort_by_key(|e| std::cmp::Reverse(e.reference_start.0));
        }
        let mut cigar_mappers = Vec::with_capacity(exons.len());
        for exon in &exons {
            let span = exon.reference_end.0 - exon.reference_start.0 + 1;
            if exon.cigar.is_empty()
                || exon.cigar == format!("{span}M")
                || exon.cigar == format!("{span}=")
            {
                cigar_mappers.push(None);
                continue;
            }
            let cm = crate::cigar::CigarMapper::new(&exon.cigar).map_err(|e| match e {
                HgvsError::CigarError(why) => {
                    HgvsError::CigarError(format!("{ac}: the exon alignment {why}"))
                }
                other => other,
            })?;
            if cm.ref_len() != span {
                return Err(malformed(
                    ac,
                    format_args!(
                        "the exon at the genomic indices {} to {} holds {span} genome bases, \
                         and its alignment {} covers {}",
                        exon.reference_start.0,
                        exon.reference_end.0,
                        exon.cigar,
                        cm.ref_len()
                    ),
                ));
            }
            cigar_mappers.push(Some(cm));
        }
        let aligned = Aligned {
            exons,
            cigar_mappers,
        };
        aligned.check_order(ac)?;
        Ok(aligned)
    }

    /// Refuses exons that share a genome base, and an exon whose transcript
    /// indices are not the ones its alignment and the exons before it give.
    fn check_order(&self, ac: &str) -> Result<(), HgvsError> {
        let mut first = 0i32;
        for (i, exon) in self.exons.iter().enumerate() {
            if let Some(before) = i.checked_sub(1).map(|b| &self.exons[b]) {
                let (lower, upper) = if exon.reference_start.0 > before.reference_start.0 {
                    (before, exon)
                } else {
                    (exon, before)
                };
                if lower.reference_end.0 >= upper.reference_start.0 {
                    return Err(malformed(
                        ac,
                        format_args!(
                            "exons {i} and {} share the genomic index {}",
                            i + 1,
                            upper.reference_start.0
                        ),
                    ));
                }
            }
            let len = self.tx_len(i);
            let end = first.checked_add(len).filter(|_| len > 0);
            if end != Some(exon.transcript_end.0) || exon.transcript_start.0 != first {
                return Err(malformed(
                    ac,
                    format_args!(
                        "exon {} is declared over the transcript indices {} to {}, and its \
                         alignment gives it {len} bases from index {first}",
                        i + 1,
                        exon.transcript_start.0,
                        exon.transcript_end.0
                    ),
                ));
            }
            first = exon.transcript_end.0;
        }
        Ok(())
    }

    /// How many transcript bases the exons carry.
    fn length(&self) -> i32 {
        self.exons.last().map_or(0, |e| e.transcript_end.0)
    }

    /// How many transcript bases exon `i` (transcript order) carries.
    fn tx_len(&self, i: usize) -> i32 {
        let exon = &self.exons[i];
        self.cigar_mappers[i]
            .as_ref()
            .map_or(exon.reference_end.0 - exon.reference_start.0 + 1, |cm| {
                cm.tgt_len()
            })
    }
}

impl TranscriptMapper {
    /// Creates a new `TranscriptMapper` for the given transcript.
    ///
    /// # Errors
    ///
    /// A [`HgvsError::ValidationError`] for a model that contradicts itself:
    /// a CDS with one end, or one that ends before it starts; a placement
    /// with no exon; an exon whose genomic span runs backwards, that is on
    /// the other strand from its placement, that shares a genome base with
    /// another, whose alignment covers more or fewer genome bases than its
    /// span, or whose transcript indices are not the ones its alignment and
    /// the exons before it give. A [`HgvsError::CigarError`] for an exon
    /// alignment that is not a CIGAR string
    /// ([`Cigar::from_str`](crate::cigar::Cigar)).
    pub fn new(transcript: TranscriptData) -> Result<Self, HgvsError> {
        transcript.cds()?;
        let aligned = transcript
            .placement
            .as_ref()
            .map(|placement| Aligned::new(&transcript.ac, placement))
            .transpose()?;
        Ok(TranscriptMapper {
            transcript,
            aligned,
        })
    }

    /// The transcript's exons in transcript order, for an operation that
    /// needs the genome.
    pub fn exons(&self) -> Result<&[ExonData], HgvsError> {
        Ok(&self.aligned()?.exons)
    }

    fn aligned(&self) -> Result<&Aligned, HgvsError> {
        self.aligned.as_ref().ok_or_else(|| HgvsError::Unplaced {
            accession: self.transcript.ac.clone(),
        })
    }

    /// The transcript's exons, as transcript indices; one stretch for a
    /// transcript placed on no genome (see choices.md).
    pub fn exon_bounds(&self) -> Result<ExonBounds, HgvsError> {
        let Some(aligned) = &self.aligned else {
            return Ok(ExonBounds::unspliced());
        };
        let lengths = (0..aligned.exons.len())
            .map(|i| {
                let len = aligned.tx_len(i);
                usize::try_from(len).map_err(|_| {
                    HgvsError::ValidationError(format!(
                        "{}: exon {} carries {len} transcript bases",
                        self.transcript.ac,
                        i + 1
                    ))
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(ExonBounds::from_lengths(lengths))
    }

    /// Projects a 0-based genomic position to a 0-based transcript position and intronic offset.
    /// An exonic base the transcript lacks has no index and is an error; see
    /// [`Self::g_to_n_footprint`].
    pub fn g_to_n(&self, g_pos: GenomicPos) -> Result<(TranscriptPos, IntronicOffset), HgvsError> {
        let GenomicFootprint {
            range: (lo, hi),
            offset,
            ..
        } = self.g_to_n_footprint(g_pos)?;
        if lo == hi {
            return Err(HgvsError::ValidationError(format!(
                "{}:g.{} is a base {} lacks; it has no transcript index",
                self.transcript.placed()?.reference_accession,
                g_pos.0 + 1,
                self.transcript.ac,
            )));
        }
        Ok((lo, offset))
    }

    /// What a 0-based genomic position occupies on the transcript: one index
    /// for a base aligned to the transcript, none for a base the transcript
    /// lacks (a `D` in its exon's cigar), together with the run of such bases
    /// it belongs to; an intronic position is its nearest exon base and offset.
    ///
    /// A base the transcript lacks is placed only between two flanking
    /// transcript bases of its own exon. One at either end of the exon's
    /// alignment has no such pair and is an error.
    pub fn g_to_n_footprint(&self, g_pos: GenomicPos) -> Result<GenomicFootprint, HgvsError> {
        let aligned = self.aligned()?;
        let mut n_pos = 0;
        for (i, exon) in aligned.exons.iter().enumerate() {
            let (e_start, e_end) = (exon.reference_start.0, exon.reference_end.0);
            // e_start and e_end are 0-based inclusive
            if g_pos.0 < e_start || g_pos.0 > e_end {
                n_pos += aligned.tx_len(i);
                continue;
            }
            let minus = exon.alt_strand == Strand::Minus;
            let g_offset = if minus {
                e_end - g_pos.0
            } else {
                g_pos.0 - e_start
            };
            let exonic = |lo: i32, hi: i32, gap_run| GenomicFootprint {
                range: (TranscriptPos(n_pos + lo), TranscriptPos(n_pos + hi)),
                gap_run,
                offset: IntronicOffset(0),
            };
            let Some(cm) = &aligned.cigar_mappers[i] else {
                return Ok(exonic(g_offset, g_offset + 1, None));
            };
            return match cm.map_ref_to_tgt(g_offset, true)? {
                Projected::Base(t) => Ok(exonic(t, t + 1, None)),
                Projected::Gap { at, run } if at > 0 && at < cm.tgt_len() => {
                    // The run is in alignment offsets; as genome positions it
                    // runs the other way on the minus strand.
                    let run = if minus {
                        (GenomicPos(e_end + 1 - run.1), GenomicPos(e_end + 1 - run.0))
                    } else {
                        (GenomicPos(e_start + run.0), GenomicPos(e_start + run.1))
                    };
                    Ok(exonic(at, at, Some(run)))
                }
                Projected::Gap { .. } => Err(HgvsError::ValidationError(format!(
                    "{}:g.{} is a base {} lacks at the edge of an exon's alignment; \
                     nothing places it on the transcript",
                    self.transcript.placed()?.reference_accession,
                    g_pos.0 + 1,
                    self.transcript.ac,
                ))),
                Projected::Intronic { .. } => Err(HgvsError::CigarError(format!(
                    "exon cigar {} puts genome position {} in an N op",
                    exon.cigar, g_pos.0
                ))),
            };
        }

        // Handle intronic positions by finding the nearest exon
        // Distances are differences of two positions, which a position's
        // own type does not always hold.
        let g = i64::from(g_pos.0);
        let mut best_n = TranscriptPos(0);
        let mut best_dist = i64::MAX;
        let mut best_offset = 0;
        let mut curr_n = 0;
        for (i, exon) in aligned.exons.iter().enumerate() {
            let e_start = i64::from(exon.reference_start.0);
            let e_end = i64::from(exon.reference_end.0);
            let d = (g - e_start).abs().min((g - e_end).abs());
            if d < best_dist {
                best_dist = d;
                let minus = exon.alt_strand == crate::data::Strand::Minus;
                let below = g < e_start;
                // The offset is signed in transcript direction: negative before
                // the exon's first base, positive after its last. On the minus
                // strand the genome runs the other way, so a position below
                // the exon's genomic start lies after its last transcript base.
                best_offset = match (below, minus) {
                    (true, false) => g - e_start,
                    (true, true) => e_start - g,
                    (false, false) => g - e_end,
                    (false, true) => e_end - g,
                };
                let before_first_base = below != minus;
                best_n = if before_first_base {
                    TranscriptPos(curr_n)
                } else {
                    TranscriptPos(curr_n + aligned.tx_len(i) - 1)
                };
            }
            curr_n += aligned.tx_len(i);
        }
        let offset = i32::try_from(best_offset).map_err(|_| {
            HgvsError::ValidationError(format!(
                "{}: genomic index {} is further from every exon than an intronic offset counts",
                self.transcript.ac, g_pos.0
            ))
        })?;
        Ok(GenomicFootprint {
            range: (best_n, TranscriptPos(best_n.0 + 1)),
            gap_run: None,
            offset: IntronicOffset(offset),
        })
    }

    /// Resolves a c./n. position to a 0-based transcript index.
    ///
    /// The anchor (transcript start, CDS start, CDS end) is applied here, so callers
    /// never do CDS arithmetic themselves. An intronic offset is rejected: an
    /// intronic base has no transcript index.
    pub fn position_to_n(&self, pos: &BaseOffsetPosition) -> Result<TranscriptPos, HgvsError> {
        if pos.offset.is_some_and(|o| o.0 != 0) {
            return Err(HgvsError::UnsupportedOperation(
                "Intronic position has no transcript index".into(),
            ));
        }
        self.c_to_n(pos.base.to_index(), pos.anchor)
    }

    /// Resolves a c./n. position, including any intronic offset, to a 0-based
    /// genomic position on the transcript's reference. Strand is handled here.
    /// A base the genome lacks has no position and is an error; see
    /// [`Self::position_to_g_range`].
    pub fn position_to_g(&self, pos: &BaseOffsetPosition) -> Result<GenomicPos, HgvsError> {
        let n = self.c_to_n(pos.base.to_index(), pos.anchor)?;
        self.offset_to_g(n, pos.offset.unwrap_or(IntronicOffset(0)), &|| {
            written_position(pos)
        })
    }

    /// Resolves a c./n. position, including any intronic offset, to the
    /// half-open 0-based genomic range it occupies: one base, or none for an
    /// exonic base the genome lacks (see [`Self::n_to_g_range`]).
    pub fn position_to_g_range(
        &self,
        pos: &BaseOffsetPosition,
    ) -> Result<(GenomicPos, GenomicPos), HgvsError> {
        Ok(self.position_footprint(pos)?.range)
    }

    /// What a c./n. position, including any intronic offset, occupies on the
    /// genome. An intronic base is always one genome base.
    pub fn position_footprint(&self, pos: &BaseOffsetPosition) -> Result<Footprint, HgvsError> {
        let n = self.c_to_n(pos.base.to_index(), pos.anchor)?;
        match pos.offset {
            Some(offset) if offset.0 != 0 => {
                let g = self.offset_to_g(n, offset, &|| written_position(pos))?;
                let end = g.0.checked_add(1).ok_or_else(|| {
                    HgvsError::ValidationError("Genomic end position overflow".into())
                })?;
                Ok(Footprint {
                    range: (g, GenomicPos(end)),
                    gap_run: None,
                })
            }
            _ => self.n_to_g_footprint(n),
        }
    }

    /// Resolves a c./n. interval to a half-open 0-based transcript index range
    /// `[start, end)`. A single position yields a range of length one.
    pub fn interval_to_n(
        &self,
        interval: &BaseOffsetInterval,
    ) -> Result<(TranscriptPos, TranscriptPos), HgvsError> {
        let start = self.position_to_n(&interval.start)?;
        let last = match &interval.end {
            Some(e) => self.position_to_n(e)?,
            None => start,
        };
        if last.0 < start.0 {
            return Err(HgvsError::ValidationError(format!(
                "Transcript range runs backwards: {} is after {}",
                interval.start,
                interval.end.as_ref().unwrap_or(&interval.start)
            )));
        }
        let end = last
            .0
            .checked_add(1)
            .ok_or_else(|| HgvsError::ValidationError("Transcript end position overflow".into()))?;
        Ok((start, TranscriptPos(end)))
    }

    /// Refuses an intronic offset, at either end of `interval`, counted from a
    /// base that is not the exon border its sign needs
    /// ([`HgvsError::NotAnExonBorder`]). An uncertain interval is checked too,
    /// though it names no one range to project.
    pub fn check_borders(&self, interval: &BaseOffsetInterval) -> Result<(), HgvsError> {
        for pos in std::iter::once(&interval.start).chain(&interval.end) {
            if pos.offset.is_some_and(|o| o.0 != 0) {
                self.position_to_g(pos)?;
            }
        }
        Ok(())
    }

    /// Resolves a c./n. interval to a half-open 0-based genomic range `[start, end)`
    /// on the transcript's reference, ordered low-to-high regardless of strand.
    /// The range holds the genome bases the interval's bases align to; it is
    /// empty when every base in the interval is one the genome lacks.
    pub fn interval_to_g(
        &self,
        interval: &BaseOffsetInterval,
    ) -> Result<(GenomicPos, GenomicPos), HgvsError> {
        let (a_lo, a_hi) = self.position_to_g_range(&interval.start)?;
        let (b_lo, b_hi) = match &interval.end {
            Some(e) => self.position_to_g_range(e)?,
            None => (a_lo, a_hi),
        };
        Ok((
            GenomicPos(a_lo.0.min(b_lo.0)),
            GenomicPos(a_hi.0.max(b_hi.0)),
        ))
    }

    /// Refuses an anchor the transcript's CDS does not provide: a position
    /// numbered from a start or stop codon the record does not carry.
    pub fn check_anchor(&self, anchor: Anchor) -> Result<(), HgvsError> {
        let open = match anchor {
            Anchor::CdsStart if self.transcript.cds_start == crate::data::CdsStart::Open => "5'",
            Anchor::CdsEnd if self.transcript.cds_end_open => "3'",
            _ => return Ok(()),
        };
        let codon = if open == "5'" { "start" } else { "stop" };
        Err(HgvsError::ValidationError(format!(
            "{}: its CDS is open at the {open} end, so the record carries no {codon} codon to number a position from",
            self.transcript.ac
        )))
    }

    /// Numbers a 0-based transcript position as a 0-based coding position and anchor.
    /// A position that would be numbered from an open CDS end is an error.
    pub fn n_to_c(
        &self,
        n_pos: TranscriptPos,
    ) -> Result<(TranscriptPos, IntronicOffset, Anchor), HgvsError> {
        let (c, anchor) = match (
            self.transcript.cds_start_index,
            self.transcript.cds_end_index,
        ) {
            (Some(cds_start), Some(cds_end)) => {
                if n_pos > cds_end {
                    (TranscriptPos(n_pos.0 - cds_end.0 - 1), Anchor::CdsEnd)
                } else {
                    let c = n_pos.0.checked_sub(cds_start.0).ok_or_else(|| {
                        HgvsError::ValidationError(format!(
                            "{}: transcript index {} is before any position its CDS numbers",
                            self.transcript.ac, n_pos.0
                        ))
                    })?;
                    (TranscriptPos(c), Anchor::CdsStart)
                }
            }
            _ => (n_pos, Anchor::TranscriptStart),
        };
        self.check_anchor(anchor)?;
        Ok((c, IntronicOffset(0), anchor))
    }

    /// Projects a coding position and anchor to a 0-based transcript position.
    /// An anchor on an open CDS end is an error, and so is a position whose
    /// transcript index is past 32 bits
    /// ([`HgvsError::PositionPastAnySequence`]).
    pub fn c_to_n(&self, c_pos: TranscriptPos, anchor: Anchor) -> Result<TranscriptPos, HgvsError> {
        self.check_anchor(anchor)?;
        let index = match anchor {
            Anchor::TranscriptStart => Some(c_pos.0),
            Anchor::CdsStart => {
                let cds_start = self
                    .transcript
                    .cds_start_index
                    .ok_or_else(|| HgvsError::ValidationError("Missing CDS start".into()))?;
                cds_start.0.checked_add(c_pos.0)
            }
            Anchor::CdsEnd => {
                let cds_end = self
                    .transcript
                    .cds_end_index
                    .ok_or_else(|| HgvsError::ValidationError("Missing CDS end".into()))?;
                (cds_end.0 + 1).checked_add(c_pos.0)
            }
        };
        // The sum leaves the range only upwards, from a base numbered above 0.
        index
            .map(TranscriptPos)
            .ok_or_else(|| HgvsError::PositionPastAnySequence {
                accession: self.transcript.ac.clone(),
                position: format!(
                    "c.{}{}",
                    if anchor == Anchor::CdsEnd { "*" } else { "" },
                    i64::from(c_pos.0) + 1
                ),
            })
    }

    /// The half-open 0-based genomic range a transcript index occupies on the
    /// genome: one base for a base aligned to the genome, none for a base
    /// the genome lacks (an `I` in its exon's cigar), whose range `[at, at)`
    /// sits between genome bases `at - 1` and `at`.
    ///
    /// A base the genome lacks is placed only between two flanking genome
    /// bases of its own exon. One at either end of the exon's alignment (a
    /// soft-clipped end, supplied as a leading or trailing `I`) has no such
    /// pair and is an error.
    pub fn n_to_g_range(
        &self,
        n_pos: TranscriptPos,
    ) -> Result<(GenomicPos, GenomicPos), HgvsError> {
        Ok(self.n_to_g_footprint(n_pos)?.range)
    }

    /// What a transcript index occupies on the genome: its range, and for a
    /// base the genome lacks the run it belongs to. See [`Self::n_to_g_range`].
    pub fn n_to_g_footprint(&self, n_pos: TranscriptPos) -> Result<Footprint, HgvsError> {
        let (_, _, footprint) = self.place(n_pos)?;
        Ok(footprint)
    }

    /// Projects a 0-based transcript position and offset to a 0-based genomic position.
    /// An exonic base the genome lacks has none and is an error, as is a
    /// nonzero offset from a base that is not the exon border its sign
    /// needs ([`HgvsError::NotAnExonBorder`]) and one that counts to a
    /// genomic index past 32 bits ([`HgvsError::PositionPastAnySequence`]).
    pub fn n_to_g(
        &self,
        n_pos: TranscriptPos,
        offset: IntronicOffset,
    ) -> Result<GenomicPos, HgvsError> {
        self.offset_to_g(n_pos, offset, &|| {
            format!("n.{}{:+}", i64::from(n_pos.0) + 1, offset.0)
        })
    }

    /// [`n_to_g`](Self::n_to_g), naming the position as `written` gives it
    /// when it is not one the transcript has.
    fn offset_to_g(
        &self,
        n_pos: TranscriptPos,
        offset: IntronicOffset,
        written: &dyn Fn() -> String,
    ) -> Result<GenomicPos, HgvsError> {
        if offset.0 == 0 {
            let (
                _,
                _,
                Footprint {
                    range: (lo, hi), ..
                },
            ) = self.place(n_pos)?;
            if lo == hi {
                return Err(HgvsError::ValidationError(format!(
                    "{}:n.{} is a base {} lacks; it has no genomic position",
                    self.transcript.ac,
                    n_pos.0 + 1,
                    self.transcript.placed()?.reference_accession,
                )));
            }
            return Ok(lo);
        }
        let aligned = self.aligned()?;
        let mut first = 0;
        let (index, exon, len) = aligned
            .exons
            .iter()
            .enumerate()
            .find_map(|(i, exon)| {
                let len = aligned.tx_len(i);
                if n_pos.0 < first + len {
                    return (n_pos.0 >= first).then_some((i, exon, len));
                }
                first += len;
                None
            })
            .ok_or_else(|| self.outside_the_transcript(aligned, n_pos, &written()))?;
        let border = if offset.0 > 0 { first + len - 1 } else { first };
        if n_pos.0 != border {
            return Err(HgvsError::NotAnExonBorder {
                accession: self.transcript.ac.clone(),
                position: written(),
            });
        }
        let neighbour = if offset.0 > 0 {
            aligned.exons.get(index + 1)
        } else {
            index.checked_sub(1).and_then(|i| aligned.exons.get(i))
        };
        if let Some(neighbour) = neighbour {
            // The genome bases strictly between the two exons' spans.
            let intron = if exon.reference_start.0 > neighbour.reference_end.0 {
                exon.reference_start.0 - neighbour.reference_end.0 - 1
            } else {
                neighbour.reference_start.0 - exon.reference_end.0 - 1
            };
            if i64::from(offset.0).abs() > i64::from(intron) {
                return Err(HgvsError::OffsetPastIntron {
                    accession: self.transcript.ac.clone(),
                    position: written(),
                    intron_length: usize::try_from(intron).unwrap_or(0),
                });
            }
        }
        // Counted from the exon's end on the genome, which an edge gap in its
        // alignment leaves short of, or past, the border base.
        let (start, end) = (exon.reference_start.0, exon.reference_end.0);
        let g = match (exon.alt_strand, offset.0 > 0) {
            (Strand::Plus, true) => end.checked_add(offset.0),
            (Strand::Plus, false) => start.checked_add(offset.0),
            (Strand::Minus, true) => start.checked_sub(offset.0),
            (Strand::Minus, false) => end.checked_sub(offset.0),
        };
        g.map(GenomicPos)
            .ok_or_else(|| HgvsError::PositionPastAnySequence {
                accession: self.transcript.ac.clone(),
                position: written(),
            })
    }

    /// The refusal of an intronic offset from `n_pos`, a base the transcript
    /// does not have, as that base itself is refused: past its last base,
    /// [`HgvsError::PositionOutsideSequence`]; before its first, a
    /// `ValidationError`.
    fn outside_the_transcript(
        &self,
        aligned: &Aligned,
        n_pos: TranscriptPos,
        written: &str,
    ) -> HgvsError {
        self.past_the_end(aligned, n_pos).unwrap_or_else(|| {
            HgvsError::ValidationError(format!(
                "{}:{written} counts from a base before the transcript's first",
                self.transcript.ac
            ))
        })
    }

    /// The refusal of `n_pos`, a transcript index past the last base, as
    /// [`HgvsError::PositionOutsideSequence`]; `None` for one before the
    /// first, which that error, counting from 0, cannot name.
    fn past_the_end(&self, aligned: &Aligned, n_pos: TranscriptPos) -> Option<HgvsError> {
        match (usize::try_from(n_pos.0), usize::try_from(aligned.length())) {
            (Ok(start), Ok(length)) => Some(HgvsError::PositionOutsideSequence {
                accession: self.transcript.ac.clone(),
                start,
                end: start + 1,
                length,
            }),
            _ => None,
        }
    }

    /// The index (transcript order) of the exon holding a transcript index,
    /// the exon, and what the index occupies on the genome.
    fn place(&self, n_pos: TranscriptPos) -> Result<(usize, &ExonData, Footprint), HgvsError> {
        let aligned = self.aligned()?;
        let mut curr_n = 0;
        for (i, exon) in aligned.exons.iter().enumerate() {
            let (e_start, e_end) = (exon.reference_start.0, exon.reference_end.0);
            let cm = aligned.cigar_mappers[i].as_ref();
            let e_tgt_len = aligned.tx_len(i);
            if n_pos.0 < curr_n || n_pos.0 >= curr_n + e_tgt_len {
                curr_n += e_tgt_len;
                continue;
            }
            let tgt_offset = n_pos.0 - curr_n;
            // Half-open, as offsets along the exon's alignment.
            let mut gap_run = None;
            let (a, b) = match cm {
                None => (tgt_offset, tgt_offset + 1),
                Some(cm) => match cm.map_tgt_to_ref(tgt_offset, true)? {
                    Projected::Base(r) => (r, r + 1),
                    Projected::Gap { at, run } if at > 0 && at < cm.ref_len() => {
                        gap_run =
                            Some((TranscriptPos(curr_n + run.0), TranscriptPos(curr_n + run.1)));
                        (at, at)
                    }
                    Projected::Gap { .. } => {
                        return Err(HgvsError::ValidationError(format!(
                            "{}:n.{} is a base {} lacks at the edge of an exon's alignment; \
                             nothing places it on the genome",
                            self.transcript.ac,
                            n_pos.0 + 1,
                            self.transcript.placed()?.reference_accession,
                        )))
                    }
                    Projected::Intronic { .. } => {
                        return Err(HgvsError::CigarError(format!(
                            "exon cigar {} puts transcript index {} in an N op",
                            exon.cigar, n_pos.0
                        )))
                    }
                },
            };
            let range = match exon.alt_strand {
                Strand::Plus => (GenomicPos(e_start + a), GenomicPos(e_start + b)),
                Strand::Minus => (GenomicPos(e_end + 1 - b), GenomicPos(e_end + 1 - a)),
            };
            return Ok((i, exon, Footprint { range, gap_run }));
        }
        Err(self.past_the_end(aligned, n_pos).unwrap_or_else(|| {
            HgvsError::ValidationError(format!(
                "{} has no base at transcript index {}: it is before the first",
                self.transcript.ac, n_pos.0
            ))
        }))
    }
}

/// A c. or n. position as written: `n.` when numbered from the transcript
/// start, `c.` when numbered from the CDS.
fn written_position(pos: &BaseOffsetPosition) -> String {
    let prefix = if pos.anchor == Anchor::TranscriptStart {
        "n"
    } else {
        "c"
    };
    format!("{prefix}.{pos}")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data::{ExonData, TranscriptData};

    fn create_mock_transcript(strand: crate::data::Strand, exons: Vec<ExonData>) -> TranscriptData {
        TranscriptData {
            ac: "NM_0001.1".to_string(),
            gene: "TEST".to_string(),
            cds_start_index: None,
            cds_end_index: None,
            cds_start: crate::data::CdsStart::Initiator,
            cds_end_open: false,
            placement: Some(Placement::new("NC_000001.1", strand, exons)),
        }
    }

    #[test]
    fn test_g_to_n_minus_strand_order() {
        // Exons in genomic ascending order: [1000, 1100], [2000, 2100]
        // For minus strand, transcript order should be [2000, 2100] then [1000, 1100]
        let exons = vec![
            ExonData {
                transcript_start: TranscriptPos(101),
                transcript_end: TranscriptPos(202),
                reference_start: GenomicPos(1000),
                reference_end: GenomicPos(1100),
                alt_strand: crate::data::Strand::Minus,
                cigar: "101M".to_string(),
            },
            ExonData {
                transcript_start: TranscriptPos(0),
                transcript_end: TranscriptPos(101),
                reference_start: GenomicPos(2000),
                reference_end: GenomicPos(2100),
                alt_strand: crate::data::Strand::Minus,
                cigar: "101M".to_string(),
            },
        ];
        let tx = create_mock_transcript(crate::data::Strand::Minus, exons);
        let mapper = TranscriptMapper::new(tx).unwrap();

        // Genomic 2100 should be n.0
        let (n_pos, offset) = mapper.g_to_n(GenomicPos(2100)).unwrap();
        // CURRENT BEHAVIOR (BUGGY):
        // It visits [1000, 1100] first, n_pos starts at 0.
        // Then it visits [2000, 2100], n_pos = 101.
        // offset_in_exon = 2100 - 2100 = 0 (for alt_strand = -1)
        // Result: n.101.
        // EXPECTED: n.0
        assert_eq!(n_pos.0, 0, "Minus strand genomic 2100 should be n.0");
        assert_eq!(offset.0, 0);
    }

    #[test]
    fn test_g_to_n_intronic_offset() {
        let exons = vec![ExonData {
            transcript_start: TranscriptPos(0),
            transcript_end: TranscriptPos(11),
            reference_start: GenomicPos(1000),
            reference_end: GenomicPos(1010),
            alt_strand: crate::data::Strand::Plus,
            cigar: "11M".to_string(),
        }];
        let tx = create_mock_transcript(crate::data::Strand::Plus, exons);
        let mapper = TranscriptMapper::new(tx).unwrap();

        // Genomic 999 is 1bp upstream of exon start (1000)
        let (n_pos, offset) = mapper.g_to_n(GenomicPos(999)).unwrap();
        assert_eq!(n_pos.0, 0);
        assert_eq!(offset.0, -1);

        // Genomic 1011 is 1bp downstream of exon end (1010)
        let (n_pos, offset) = mapper.g_to_n(GenomicPos(1011)).unwrap();
        assert_eq!(n_pos.0, 10);
        assert_eq!(offset.0, 1);
    }

    #[test]
    fn test_g_to_n_cigar() {
        // Exon: Genomic [1000, 1010] (11bp)
        // CIGAR: 5=1D5= (Ref 11bp -> Tgt 10bp)
        // Ref index: 0 1 2 3 4 5 6 7 8 9 10
        // Tgt index: 0 1 2 3 4 _ 5 6 7 8 9
        let exons = vec![ExonData {
            transcript_start: TranscriptPos(0),
            transcript_end: TranscriptPos(10),
            reference_start: GenomicPos(1000),
            reference_end: GenomicPos(1010),
            alt_strand: crate::data::Strand::Plus,
            cigar: "5=1D5=".to_string(),
        }];
        let tx = create_mock_transcript(crate::data::Strand::Plus, exons);
        let mapper = TranscriptMapper::new(tx).unwrap();

        // g.1000 -> n.0
        assert_eq!(mapper.g_to_n(GenomicPos(1000)).unwrap().0 .0, 0);
        // g.1004 -> n.4
        assert_eq!(mapper.g_to_n(GenomicPos(1004)).unwrap().0 .0, 4);
        // g.1005 is a base the transcript lacks (the 1D): no index, an empty
        // range between n.4 and n.5, and a run of one genome base.
        let err = mapper.g_to_n(GenomicPos(1005)).unwrap_err();
        assert!(
            err.to_string().contains("g.1006 is a base NM_0001.1 lacks"),
            "{err}"
        );
        assert_eq!(
            mapper.g_to_n_footprint(GenomicPos(1005)).unwrap(),
            GenomicFootprint {
                range: (TranscriptPos(5), TranscriptPos(5)),
                gap_run: Some((GenomicPos(1005), GenomicPos(1006))),
                offset: IntronicOffset(0),
            }
        );
        // g.1006 -> n.5
        assert_eq!(mapper.g_to_n(GenomicPos(1006)).unwrap().0 .0, 5);
    }

    /// One exon on genome 10..=39 with a transcript base the genome lacks
    /// after transcript index 14: `15=1I15=`.
    fn inserted_base_exon(strand: crate::data::Strand) -> TranscriptData {
        create_mock_transcript(
            strand,
            vec![ExonData {
                transcript_start: TranscriptPos(0),
                transcript_end: TranscriptPos(31),
                reference_start: GenomicPos(10),
                reference_end: GenomicPos(39),
                alt_strand: strand,
                cigar: "15=1I15=".to_string(),
            }],
        )
    }

    #[test]
    fn a_base_the_genome_lacks_occupies_an_empty_range_between_its_neighbours() {
        let mapper = TranscriptMapper::new(inserted_base_exon(crate::data::Strand::Plus)).unwrap();
        let range = |n: i32| mapper.n_to_g_range(TranscriptPos(n)).unwrap();
        assert_eq!(range(14), (GenomicPos(24), GenomicPos(25)));
        assert_eq!(range(15), (GenomicPos(25), GenomicPos(25)));
        assert_eq!(range(16), (GenomicPos(25), GenomicPos(26)));
        assert_eq!(range(30), (GenomicPos(39), GenomicPos(40)));
        // The base belongs to a run of one; an aligned base to none.
        let run = |n: i32| mapper.n_to_g_footprint(TranscriptPos(n)).unwrap().gap_run;
        assert_eq!(run(14), None);
        assert_eq!(run(15), Some((TranscriptPos(15), TranscriptPos(16))));
        // A single position is not enough for it.
        assert_eq!(
            mapper.n_to_g(TranscriptPos(14), IntronicOffset(0)).unwrap(),
            GenomicPos(24)
        );
        let err = mapper
            .n_to_g(TranscriptPos(15), IntronicOffset(0))
            .unwrap_err();
        assert!(
            err.to_string().contains("n.16 is a base NC_000001.1 lacks"),
            "{err}"
        );
        assert_eq!(
            mapper.n_to_g(TranscriptPos(16), IntronicOffset(0)).unwrap(),
            GenomicPos(25)
        );
    }

    #[test]
    fn a_base_the_genome_lacks_on_the_minus_strand() {
        let mapper = TranscriptMapper::new(inserted_base_exon(crate::data::Strand::Minus)).unwrap();
        let range = |n: i32| mapper.n_to_g_range(TranscriptPos(n)).unwrap();
        // Transcript index 0 is genome 39; index 14 is genome 25; the gap is
        // between genome 24 and 25; index 16 is genome 24.
        assert_eq!(range(0), (GenomicPos(39), GenomicPos(40)));
        assert_eq!(range(14), (GenomicPos(25), GenomicPos(26)));
        assert_eq!(range(15), (GenomicPos(25), GenomicPos(25)));
        assert_eq!(range(16), (GenomicPos(24), GenomicPos(25)));
        assert_eq!(range(30), (GenomicPos(10), GenomicPos(11)));
    }

    #[test]
    fn a_base_the_genome_lacks_at_the_edge_of_an_exon_is_an_error() {
        // A soft-clipped start, supplied as a leading I, and a clipped end.
        for (cigar, clipped, aligned) in [("5I20=", [0, 4], 5), ("20=5I", [20, 24], 19)] {
            let tx = create_mock_transcript(
                crate::data::Strand::Plus,
                vec![ExonData {
                    transcript_start: TranscriptPos(0),
                    transcript_end: TranscriptPos(25),
                    reference_start: GenomicPos(30),
                    reference_end: GenomicPos(49),
                    alt_strand: crate::data::Strand::Plus,
                    cigar: cigar.to_string(),
                }],
            );
            let mapper = TranscriptMapper::new(tx).unwrap();
            for n in clipped {
                let err = mapper.n_to_g_range(TranscriptPos(n)).unwrap_err();
                assert!(
                    err.to_string().contains("edge of an exon"),
                    "{cigar} n index {n}: {err}"
                );
            }
            assert!(mapper.n_to_g_range(TranscriptPos(aligned)).is_ok());
        }
    }
}
