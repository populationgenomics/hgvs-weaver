use ::hgvs_weaver::consequence::Refusal;
use ::hgvs_weaver::error::{ReferenceUse, ResidueToken};
use ::hgvs_weaver::{
    DataProvider, HgvsError, IdentifierKind, SequenceVariant, TranscriptData, TranscriptSearch,
    Variant as VariantTrait, VariantMapper,
};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use pyo3::{Bound, PyErr};

/// The base of every error weaver raises.
#[pyclass(
    extends = pyo3::exceptions::PyException,
    subclass,
    weakref,
    module = "weaver._weaver"
)]
pub struct HGVSError;

#[pymethods]
impl HGVSError {
    #[new]
    #[pyo3(signature = (*args))]
    fn new(args: &Bound<'_, pyo3::types::PyTuple>) -> Self {
        // BaseException keeps the arguments as args, as for any exception.
        let _ = args;
        HGVSError
    }
}

/// A description that does not parse.
#[pyclass(extends = HGVSError, subclass, weakref, module = "weaver._weaver")]
pub struct ParseError;

#[pymethods]
impl ParseError {
    #[new]
    #[pyo3(signature = (*args))]
    fn new(args: &Bound<'_, pyo3::types::PyTuple>) -> PyClassInitializer<Self> {
        // BaseException keeps the arguments as args, as for any exception.
        let _ = args;
        PyClassInitializer::from(HGVSError).add_subclass(ParseError)
    }
}

/// A residue token as Python sees it: `(text, start, end)`.
type Token = (String, usize, usize);

#[doc = "A p. description that writes residues in both the one- and three-letter amino acid codes.\n\none_letter and three_letter hold every residue or run written in each, as (text, start, end) with text == description[start:end], in the order written: a run the grammar reads as one sequence, the DPA of insDPA, is one token, and *, Xaa and X, which stand in either code, are in neither, as is a run of nothing else; one inside a run is part of that run's token."]
#[pyclass(extends = ParseError, weakref, module = "weaver._weaver")]
pub struct MixedResidueCodesError {
    message: String,
    #[pyo3(get)]
    description: String,
    #[pyo3(get)]
    one_letter: Vec<Token>,
    #[pyo3(get)]
    three_letter: Vec<Token>,
}

#[pymethods]
impl MixedResidueCodesError {
    #[new]
    fn new(
        message: String,
        description: String,
        one_letter: Vec<Token>,
        three_letter: Vec<Token>,
    ) -> PyClassInitializer<Self> {
        PyClassInitializer::from(HGVSError)
            .add_subclass(ParseError)
            .add_subclass(MixedResidueCodesError {
                message,
                description,
                one_letter,
                three_letter,
            })
    }

    fn __str__(&self) -> &str {
        &self.message
    }
}

#[doc = "An X in a p. description, in either amino acid code, where a stop and any residue could both stand.\n\nThe new residue of a substitution at a residue that is not a stop, or one an insertion or deletion-insertion names. ambiguous holds each such X as (text, start, end) with text == description[start:end], one per X, in the order written. Writing * or Xaa at each, or parsing with x_treatment set to XTreatment.Stop or XTreatment.Unknown, reads the description."]
#[pyclass(extends = ParseError, weakref, module = "weaver._weaver")]
pub struct AmbiguousResidueError {
    message: String,
    #[pyo3(get)]
    description: String,
    #[pyo3(get)]
    ambiguous: Vec<Token>,
}

#[pymethods]
impl AmbiguousResidueError {
    #[new]
    fn new(
        message: String,
        description: String,
        ambiguous: Vec<Token>,
    ) -> PyClassInitializer<Self> {
        PyClassInitializer::from(HGVSError)
            .add_subclass(ParseError)
            .add_subclass(AmbiguousResidueError {
                message,
                description,
                ambiguous,
            })
    }

    fn __str__(&self) -> &str {
        &self.message
    }
}

#[doc = "A description with several readings that make different sequences or state different bases.\n\nweaver does not pick one: readings holds each, as a Variant with one reading, of description. A transcript allele with an intronic member is read on the genome, and its readings are written in g."]
#[pyclass(extends = HGVSError, weakref, module = "weaver._weaver")]
pub struct AmbiguousDescriptionError {
    message: String,
    #[pyo3(get)]
    description: String,
    #[pyo3(get)]
    readings: Vec<Py<PyVariant>>,
}

#[pymethods]
impl AmbiguousDescriptionError {
    #[new]
    fn new(
        message: String,
        description: String,
        readings: Vec<Py<PyVariant>>,
    ) -> PyClassInitializer<Self> {
        PyClassInitializer::from(HGVSError).add_subclass(AmbiguousDescriptionError {
            message,
            description,
            readings,
        })
    }

    fn __str__(&self) -> &str {
        &self.message
    }
}

/// A transcript model that breaks what the mapper relies on, or a description that cannot be read as written.
#[pyclass(extends = HGVSError, subclass, weakref, module = "weaver._weaver")]
pub struct ValidationError;

#[pymethods]
impl ValidationError {
    #[new]
    #[pyo3(signature = (*args))]
    fn new(args: &Bound<'_, pyo3::types::PyTuple>) -> PyClassInitializer<Self> {
        // BaseException keeps the arguments as args, as for any exception.
        let _ = args;
        PyClassInitializer::from(HGVSError).add_subclass(ValidationError)
    }
}

#[doc = "An accession read as one kind of sequence that its provider says is another.\n\nA p. description on a transcript, a c. one on a protein, a genome given as the protein to predict on: read_as is what accession was read as, kind what the provider classifies it as."]
#[pyclass(extends = ValidationError, weakref, module = "weaver._weaver")]
pub struct WrongReferenceKindError {
    message: String,
    #[pyo3(get)]
    accession: String,
    #[pyo3(get)]
    read_as: Py<PyReferenceUse>,
    #[pyo3(get)]
    kind: PyIdentifierType,
}

#[pymethods]
impl WrongReferenceKindError {
    #[new]
    fn new(
        message: String,
        accession: String,
        read_as: Py<PyReferenceUse>,
        kind: PyIdentifierType,
    ) -> PyClassInitializer<Self> {
        PyClassInitializer::from(HGVSError)
            .add_subclass(ValidationError)
            .add_subclass(WrongReferenceKindError {
                message,
                accession,
                read_as,
                kind,
            })
    }

    fn __str__(&self) -> &str {
        &self.message
    }
}

#[doc = "What an accession was read as, for a WrongReferenceKindError.\n\nDescription is the accession a description of coordinate_type (\"c\", \"p\") is written on; Protein and Nucleotide are a sequence an operation was given, named as its caller knows it."]
#[pyclass(
    name = "ReferenceUse",
    module = "weaver._weaver",
    eq,
    hash,
    frozen,
    skip_from_py_object
)]
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum PyReferenceUse {
    Description { coordinate_type: String },
    Protein { name: String },
    Nucleotide { name: String },
}

#[pymethods]
impl PyReferenceUse {
    fn __reduce__<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, pyo3::types::PyTuple>> {
        let field = match slf.get() {
            PyReferenceUse::Description { coordinate_type } => coordinate_type.clone(),
            PyReferenceUse::Protein { name } | PyReferenceUse::Nucleotide { name } => name.clone(),
        };
        (slf.as_any().get_type(), (field,)).into_pyobject(slf.py())
    }

    fn __repr__(&self) -> String {
        match self {
            PyReferenceUse::Description { coordinate_type } => {
                format!("ReferenceUse.Description(coordinate_type={coordinate_type:?})")
            }
            PyReferenceUse::Protein { name } => format!("ReferenceUse.Protein(name={name:?})"),
            PyReferenceUse::Nucleotide { name } => {
                format!("ReferenceUse.Nucleotide(name={name:?})")
            }
        }
    }
}

/// `read_as` as Python sees it; `None` for a use added to the core without a
/// counterpart here.
fn reference_use(read_as: &ReferenceUse) -> Option<PyReferenceUse> {
    match read_as {
        ReferenceUse::Description(ct) => Some(PyReferenceUse::Description {
            coordinate_type: ct.clone(),
        }),
        ReferenceUse::Protein(name) => Some(PyReferenceUse::Protein { name: name.clone() }),
        ReferenceUse::Nucleotide(name) => Some(PyReferenceUse::Nucleotide { name: name.clone() }),
        _ => None,
    }
}

/// An operation weaver does not perform, on this input or at all.
#[pyclass(extends = HGVSError, subclass, weakref, module = "weaver._weaver")]
pub struct UnsupportedOperationError;

#[pymethods]
impl UnsupportedOperationError {
    #[new]
    #[pyo3(signature = (*args))]
    fn new(args: &Bound<'_, pyo3::types::PyTuple>) -> PyClassInitializer<Self> {
        // BaseException keeps the arguments as args, as for any exception.
        let _ = args;
        PyClassInitializer::from(HGVSError).add_subclass(UnsupportedOperationError)
    }
}

#[doc = "An operation that needs the genome, asked of a transcript record its provider places on no genome.\n\naccession is the record: a GenBank mRNA read on its own sequence. A projection, an intronic position and a genomic form all need a placement."]
#[pyclass(extends = UnsupportedOperationError, weakref, module = "weaver._weaver")]
pub struct UnplacedError {
    message: String,
    #[pyo3(get)]
    accession: String,
}

#[pymethods]
impl UnplacedError {
    #[new]
    fn new(message: String, accession: String) -> PyClassInitializer<Self> {
        PyClassInitializer::from(HGVSError)
            .add_subclass(UnsupportedOperationError)
            .add_subclass(UnplacedError { message, accession })
    }

    fn __str__(&self) -> &str {
        &self.message
    }
}

pyo3::create_exception!(weaver._weaver, DataProviderError, HGVSError);
pyo3::create_exception!(weaver._weaver, CigarError, HGVSError);

#[doc = "A base or residue a description writes is not what its reference holds.\n\nThe reference is the transcript record for an exonic c., n. or r. base, the genome (on the transcript's strand) for an intronic one, the genome for g. and m., the protein for p. expected is the written bases, found the reference's over the 0-based half-open [start, end) of accession, read on the strand the description is written on. Raised by every operation that reads the written bases; Variant.validate answers False instead."]
#[pyclass(extends = HGVSError, subclass, weakref, module = "weaver._weaver")]
pub struct ReferenceMismatchError {
    message: String,
    #[pyo3(get)]
    accession: String,
    #[pyo3(get)]
    expected: String,
    #[pyo3(get)]
    found: String,
    #[pyo3(get)]
    start: usize,
    #[pyo3(get)]
    end: usize,
}

#[pymethods]
impl ReferenceMismatchError {
    #[new]
    fn new(
        message: String,
        accession: String,
        expected: String,
        found: String,
        start: usize,
        end: usize,
    ) -> PyClassInitializer<Self> {
        PyClassInitializer::from(HGVSError).add_subclass(ReferenceMismatchError {
            message,
            accession,
            expected,
            found,
            start,
            end,
        })
    }

    fn __str__(&self) -> &str {
        &self.message
    }
}

#[doc = "A description names a position its reference, accession, does not have.\n\nThe reference ends at the end of the genome for g. and m., of the transcript record for an exonic c., n. or r. position, of the protein for p., where a protein served without its stop has the stop one past its last residue. An insertion needs both its flanking bases, so one after the last base is outside too. An intronic offset counted from a base that is not the exon border its sign needs (+k from the last base of an exon, -k from the first), or one counting past the end of its intron, names no position of the transcript either. Each case is a subclass. Raised by every operation that reads the positions; Variant.validate answers False instead."]
#[pyclass(extends = HGVSError, subclass, weakref, module = "weaver._weaver")]
pub struct PositionOutsideSequenceError {
    message: String,
    #[pyo3(get)]
    accession: String,
}

#[pymethods]
impl PositionOutsideSequenceError {
    #[new]
    fn new(message: String, accession: String) -> PyClassInitializer<Self> {
        PyClassInitializer::from(HGVSError)
            .add_subclass(PositionOutsideSequenceError { message, accession })
    }

    fn __str__(&self) -> &str {
        &self.message
    }
}

/// The initializer of a `PositionOutsideSequenceError` subclass, up to the
/// subclass itself.
fn position_outside(
    message: String,
    accession: String,
) -> PyClassInitializer<PositionOutsideSequenceError> {
    PyClassInitializer::from(HGVSError)
        .add_subclass(PositionOutsideSequenceError { message, accession })
}

#[doc = "A range that runs past the end of its reference.\n\nThe 0-based half-open [start, end) runs past the end of accession's length bases or residues."]
#[pyclass(extends = PositionOutsideSequenceError, weakref, module = "weaver._weaver")]
pub struct PositionPastEndError {
    #[pyo3(get)]
    start: usize,
    #[pyo3(get)]
    end: usize,
    #[pyo3(get)]
    length: usize,
}

#[pymethods]
impl PositionPastEndError {
    #[new]
    fn new(
        message: String,
        accession: String,
        start: usize,
        end: usize,
        length: usize,
    ) -> PyClassInitializer<Self> {
        position_outside(message, accession).add_subclass(PositionPastEndError {
            start,
            end,
            length,
        })
    }
}

#[doc = "An intronic offset counted from a base that is not the exon border its sign needs.\n\n+k counts from the last base of an exon, -k from the first, and the transcript's first and last bases count outward. position is the position as written (\"c.9-1\")."]
#[pyclass(extends = PositionOutsideSequenceError, weakref, module = "weaver._weaver")]
pub struct NotAnExonBorderError {
    #[pyo3(get)]
    position: String,
}

#[pymethods]
impl NotAnExonBorderError {
    #[new]
    fn new(message: String, accession: String, position: String) -> PyClassInitializer<Self> {
        position_outside(message, accession).add_subclass(NotAnExonBorderError { position })
    }
}

#[doc = "An intronic offset that counts past the end of its intron, into the next exon.\n\nposition is the position as written (\"c.17+11\"); its intron has intron_length bases. An offset from the transcript's first or last base has no intron to stay inside."]
#[pyclass(extends = PositionOutsideSequenceError, weakref, module = "weaver._weaver")]
pub struct OffsetPastIntronError {
    #[pyo3(get)]
    position: String,
    #[pyo3(get)]
    intron_length: usize,
}

#[pymethods]
impl OffsetPastIntronError {
    #[new]
    fn new(
        message: String,
        accession: String,
        position: String,
        intron_length: usize,
    ) -> PyClassInitializer<Self> {
        position_outside(message, accession).add_subclass(OffsetPastIntronError {
            position,
            intron_length,
        })
    }
}

#[doc = "A member of a cis allele failed, so the allele did.\n\nsource is the member's own error, for the member written member, the index-th (from 0) of allele. The message names the member and ends with source's."]
#[pyclass(extends = HGVSError, weakref, module = "weaver._weaver")]
pub struct CisMemberError {
    message: String,
    #[pyo3(get)]
    allele: String,
    #[pyo3(get)]
    index: usize,
    #[pyo3(get)]
    member: String,
    #[pyo3(get)]
    source: Py<HGVSError>,
}

#[pymethods]
impl CisMemberError {
    #[new]
    fn new(
        message: String,
        allele: String,
        index: usize,
        member: String,
        source: Py<HGVSError>,
    ) -> PyClassInitializer<Self> {
        PyClassInitializer::from(HGVSError).add_subclass(CisMemberError {
            message,
            allele,
            index,
            member,
            source,
        })
    }

    fn __str__(&self) -> &str {
        &self.message
    }
}

/// Declares the Python enum of refusals and how each of the core's is read as
/// one, from one list of names, so that a member and its arm cannot differ.
macro_rules! consequence_refusals {
    ($(#[$attribute:meta])* $($name:ident),+ $(,)?) => {
        $(#[$attribute])*
        pub enum PyConsequenceRefusal {
            $($name),+
        }

        /// `refusal` as Python sees it; `None` for one the core has and this
        /// list does not, which the count below rules out.
        fn consequence_refusal(refusal: Refusal) -> Option<PyConsequenceRefusal> {
            match refusal {
                $(Refusal::$name => Some(PyConsequenceRefusal::$name),)+
                _ => None,
            }
        }

        // One arm per name, each a refusal of the core's, and as many names
        // as the core has refusals: every refusal has its member.
        const _: () = assert!(Refusal::ALL.len() == [$(stringify!($name)),+].len());
    };
}

consequence_refusals! {
    #[pyclass(name = "ConsequenceRefusal", module = "weaver._weaver", from_py_object)]
    #[doc = "Why VariantMapper.consequence_terms states no terms for a change.\n\nAcrossExonBorder: the change covers bases on both sides of an exon border, can be written on either side of\none, is an insertion at one, or removes every base of an exon; the transcript's first and last bases are\nborders too. ShortIntron: it lies in an intron of thirteen bases or fewer, or in the three exon bases beside\none, which Ensembl does not read as an intron. PositionsDiffer: it lies in a repeat inside an intron or a\nflank, and the positions it could equally be written at do not have the same terms. AcrossStartCodon: it adds\nor removes bases and touches the start codon, or can be written so that it touches or abuts it; or it writes\nmore than one base as another, one of them in the start codon; or it changes bases on both sides of the coding\nsequence's first base. AcrossStopCodon: it adds or removes bases and touches the stop codon, can be written so\nthat it touches or abuts it, or lies in the coding sequence and leaves every residue before the stop as it was;\nor it writes more than one base as another, one of them in the stop codon. AlignmentGap: it lies in an exon\nwhose alignment to the genome has a gap, or is an insertion or deletion in an intron that reaches the border of\none. ReadThroughStop: it lies in a coding sequence that reads through a stop codon other than a selenocysteine\nTGA. OpenCds: its transcript's coding sequence is open at an end, or is numbered from a codon at which\ntranslation does not start; every change on such a transcript is refused. NoStopCodon: its transcript's coding\nsequence is not declared to end at a stop codon; every change on such a transcript is refused.\nMitochondrialTranscript: its transcript is placed on a sequence named as the human mitochondrial genome is,\nwhose genetic code the protein reading does not use. BeyondFlank: it lies more than 5,000 bases from the\ntranscript. CisAllele: the description is a cis allele, whose members are read one at a time."]
    #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
    AcrossExonBorder,
    ShortIntron,
    PositionsDiffer,
    AcrossStartCodon,
    AcrossStopCodon,
    AlignmentGap,
    ReadThroughStop,
    OpenCds,
    NoStopCodon,
    MitochondrialTranscript,
    BeyondFlank,
    CisAllele,
}

#[pymethods]
impl PyConsequenceRefusal {
    fn __reduce__<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, pyo3::types::PyTuple>> {
        let getattr = slf.py().import("builtins")?.getattr("getattr")?;
        let name = format!("{:?}", *slf.borrow());
        (getattr, (slf.as_any().get_type(), name)).into_pyobject(slf.py())
    }
    fn __repr__(&self) -> String {
        format!("ConsequenceRefusal.{:?}", self)
    }
    fn __eq__(&self, other: &Self) -> bool {
        self == other
    }
    fn __hash__(&self) -> u64 {
        let mut s = std::collections::hash_map::DefaultHasher::new();
        std::hash::Hash::hash(self, &mut s);
        std::hash::Hasher::finish(&s)
    }
}

#[doc = "A change on a transcript whose consequence terms are not stated.\n\nrefusal is why, for the change written description. No term is given in their place."]
#[pyclass(extends = HGVSError, weakref, module = "weaver._weaver")]
pub struct NoConsequenceTermsError {
    message: String,
    #[pyo3(get)]
    description: String,
    #[pyo3(get)]
    refusal: PyConsequenceRefusal,
}

#[pymethods]
impl NoConsequenceTermsError {
    #[new]
    fn new(
        message: String,
        description: String,
        refusal: PyConsequenceRefusal,
    ) -> PyClassInitializer<Self> {
        PyClassInitializer::from(HGVSError).add_subclass(NoConsequenceTermsError {
            message,
            description,
            refusal,
        })
    }

    fn __str__(&self) -> &str {
        &self.message
    }
}

pyo3::create_exception!(
    weaver._weaver,
    NoProteinStatementError,
    HGVSError,
    "A description makes no statement about the protein.\n\nAn identity that covers no whole codon states bases rather than residues. HGVS has no p. form for it: p.(=) would claim the whole protein, and p.? an effect."
);

fn map_hgvs_error(e: HgvsError) -> PyErr {
    py_error(&e, String::new())
}

/// The Python exception for `e`, its message after `context`: the class
/// that mirrors `e`'s variant, carrying its fields.
fn py_error(e: &HgvsError, context: String) -> PyErr {
    match e {
        HgvsError::PestError(msg) => PyErr::new::<ParseError, _>(context + msg),
        HgvsError::MixedResidueCodes {
            description,
            one_letter,
            three_letter,
        } => PyErr::new::<MixedResidueCodesError, _>((
            context + &e.to_string(),
            description.clone(),
            token_tuples(one_letter),
            token_tuples(three_letter),
        )),
        HgvsError::AmbiguousResidue {
            description,
            ambiguous,
        } => PyErr::new::<AmbiguousResidueError, _>((
            context + &e.to_string(),
            description.clone(),
            token_tuples(ambiguous),
        )),
        HgvsError::ValidationError(msg) => PyErr::new::<ValidationError, _>(context + msg),
        HgvsError::DataProviderError(msg) => DataProviderError::new_err(context + msg),
        HgvsError::UnsupportedOperation(msg) => {
            PyErr::new::<UnsupportedOperationError, _>(context + msg)
        }
        HgvsError::CigarError(msg) => CigarError::new_err(context + msg),
        HgvsError::ReferenceMismatch {
            accession,
            expected,
            found,
            start,
            end,
        } => PyErr::new::<ReferenceMismatchError, _>((
            format!("{context}expected {expected}, found {found} on {accession} at indices {start}..{end}"),
            accession.clone(),
            expected.clone(),
            found.clone(),
            *start,
            *end,
        )),
        HgvsError::PositionOutsideSequence {
            accession,
            start,
            end,
            length,
        } => PyErr::new::<PositionPastEndError, _>((
            format!("{context}{accession} has {length} positions, and the 0-based range [{start}, {end}) runs past its end"),
            accession.clone(),
            *start,
            *end,
            *length,
        )),
        HgvsError::NotAnExonBorder {
            accession,
            position,
        } => PyErr::new::<NotAnExonBorderError, _>((
            context + &e.to_string(),
            accession.clone(),
            position.clone(),
        )),
        HgvsError::OffsetPastIntron {
            accession,
            position,
            intron_length,
        } => PyErr::new::<OffsetPastIntronError, _>((
            context + &e.to_string(),
            accession.clone(),
            position.clone(),
            *intron_length,
        )),
        HgvsError::Unplaced { accession } => {
            PyErr::new::<UnplacedError, _>((context + &e.to_string(), accession.clone()))
        }
        HgvsError::WrongReferenceKind {
            accession,
            read_as,
            kind,
        } => match reference_use(read_as) {
            Some(read_as) => PyErr::new::<WrongReferenceKindError, _>((
                context + &e.to_string(),
                accession.clone(),
                read_as,
                PyIdentifierType::from(*kind),
            )),
            None => PyErr::new::<ValidationError, _>(context + &e.to_string()),
        },
        HgvsError::NoProteinStatement(msg) => NoProteinStatementError::new_err(context + msg),
        HgvsError::Other(msg) => PyErr::new::<HGVSError, _>(context + msg),
        HgvsError::Ambiguous {
            description,
            readings,
        } => ambiguity_error(context, description, readings),
        HgvsError::CisMember {
            allele,
            index,
            member,
            source,
        } => cis_member_error(context, allele, *index, member, source),
        HgvsError::NoConsequenceTerms {
            description,
            refusal,
        } => match consequence_refusal(*refusal) {
            Some(refusal) => PyErr::new::<NoConsequenceTermsError, _>((
                context + &e.to_string(),
                description.clone(),
                refusal,
            )),
            None => PyErr::new::<HGVSError, _>(context + &e.to_string()),
        },
        // HgvsError is non_exhaustive; a variant added without its own arm is
        // still raised, as the base class, with its message.
        other => PyErr::new::<HGVSError, _>(context + &other.to_string()),
    }
}

/// Residue tokens as Python sees them, `(text, start, end)`.
fn token_tuples(tokens: &[ResidueToken]) -> Vec<Token> {
    tokens
        .iter()
        .map(|t| (t.text.clone(), t.start, t.end))
        .collect()
}

/// An `AmbiguousDescriptionError` whose `readings` are the readings, as
/// variants.
fn ambiguity_error(context: String, description: &str, readings: &[SequenceVariant]) -> PyErr {
    let listed: Vec<String> = readings.iter().map(ToString::to_string).collect();
    let message = format!("{context}{description} reads as {}", listed.join(" | "));
    Python::attach(|py| {
        let variants = readings
            .iter()
            .map(|inner| {
                Py::new(
                    py,
                    PyVariant {
                        inner: inner.clone(),
                    },
                )
            })
            .collect::<PyResult<Vec<_>>>()?;
        Ok::<PyErr, PyErr>(PyErr::new::<AmbiguousDescriptionError, _>((
            message,
            description.to_owned(),
            variants,
        )))
    })
    .unwrap_or_else(|e| e)
}

/// A `CisMemberError` whose `source` is the member's own error, its message
/// the member's after the member's name.
fn cis_member_error(
    context: String,
    allele: &str,
    index: usize,
    member: &str,
    source: &HgvsError,
) -> PyErr {
    Python::attach(|py| {
        let source = py_error(source, String::new())
            .into_value(py)
            .into_bound(py)
            .cast_into::<HGVSError>()?;
        let message = format!(
            "{context}Member {} of {allele}, {member}: {}",
            index + 1,
            source.str()?
        );
        Ok::<PyErr, PyErr>(PyErr::new::<CisMemberError, _>((
            message,
            allele.to_owned(),
            index,
            member.to_owned(),
            source.unbind(),
        )))
    })
    .unwrap_or_else(|e| e)
}

/// The JSON object `json` encodes, as a dict.
fn json_object<'py>(py: Python<'py>, json: &str) -> PyResult<Bound<'py, PyDict>> {
    Ok(py
        .import("json")?
        .call_method1("loads", (json,))?
        .cast_into::<PyDict>()?)
}

/// A VRS object as given to from_vrs: its JSON text, or the dict to_vrs returns.
#[derive(FromPyObject)]
enum VrsObject<'py> {
    #[pyo3(annotation = "str")]
    Json(String),
    #[pyo3(annotation = "dict")]
    Object(Bound<'py, PyDict>),
}

#[pyclass(name = "IdentifierType", module = "weaver._weaver", from_py_object)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PyIdentifierType {
    GenomicAccession,
    TranscriptAccession,
    ProteinAccession,
    GeneSymbol,
    Unknown,
}

impl From<PyIdentifierType> for ::hgvs_weaver::data::IdentifierType {
    fn from(it: PyIdentifierType) -> Self {
        match it {
            PyIdentifierType::GenomicAccession => {
                ::hgvs_weaver::data::IdentifierType::GenomicAccession
            }
            PyIdentifierType::TranscriptAccession => {
                ::hgvs_weaver::data::IdentifierType::TranscriptAccession
            }
            PyIdentifierType::ProteinAccession => {
                ::hgvs_weaver::data::IdentifierType::ProteinAccession
            }
            PyIdentifierType::GeneSymbol => ::hgvs_weaver::data::IdentifierType::GeneSymbol,
            PyIdentifierType::Unknown => ::hgvs_weaver::data::IdentifierType::Unknown,
        }
    }
}

impl From<::hgvs_weaver::data::IdentifierType> for PyIdentifierType {
    fn from(it: ::hgvs_weaver::data::IdentifierType) -> Self {
        match it {
            ::hgvs_weaver::data::IdentifierType::GenomicAccession => {
                PyIdentifierType::GenomicAccession
            }
            ::hgvs_weaver::data::IdentifierType::TranscriptAccession => {
                PyIdentifierType::TranscriptAccession
            }
            ::hgvs_weaver::data::IdentifierType::ProteinAccession => {
                PyIdentifierType::ProteinAccession
            }
            ::hgvs_weaver::data::IdentifierType::GeneSymbol => PyIdentifierType::GeneSymbol,
            ::hgvs_weaver::data::IdentifierType::Unknown => PyIdentifierType::Unknown,
        }
    }
}

#[pymethods]
impl PyIdentifierType {
    fn __repr__(&self) -> String {
        format!("IdentifierType.{:?}", self)
    }
    fn __reduce__<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, pyo3::types::PyTuple>> {
        let getattr = slf.py().import("builtins")?.getattr("getattr")?;
        let name = format!("{:?}", *slf.borrow());
        (getattr, (slf.as_any().get_type(), name)).into_pyobject(slf.py())
    }
    fn __eq__(&self, other: &Self) -> bool {
        self == other
    }
    fn __hash__(&self) -> u64 {
        let mut s = std::collections::hash_map::DefaultHasher::new();
        std::hash::Hash::hash(self, &mut s);
        std::hash::Hasher::finish(&s)
    }
}

#[pyclass(
    name = "EquivalenceLevel",
    module = "weaver._weaver",
    skip_from_py_object
)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PyEquivalenceLevel {
    Identity,
    Analogous,
    Different,
    Unknown,
}

impl From<::hgvs_weaver::equivalence::EquivalenceLevel> for PyEquivalenceLevel {
    fn from(el: ::hgvs_weaver::equivalence::EquivalenceLevel) -> Self {
        match el {
            ::hgvs_weaver::equivalence::EquivalenceLevel::Identity => Self::Identity,
            ::hgvs_weaver::equivalence::EquivalenceLevel::Analogous => Self::Analogous,
            ::hgvs_weaver::equivalence::EquivalenceLevel::Different => Self::Different,
            ::hgvs_weaver::equivalence::EquivalenceLevel::Unknown => Self::Unknown,
        }
    }
}

#[pymethods]
impl PyEquivalenceLevel {
    fn __repr__(&self) -> String {
        format!("EquivalenceLevel.{:?}", self)
    }
    fn __eq__(&self, other: &Self) -> bool {
        self == other
    }
    fn __hash__(&self) -> u64 {
        let mut s = std::collections::hash_map::DefaultHasher::new();
        std::hash::Hash::hash(self, &mut s);
        std::hash::Hasher::finish(&s)
    }
}

#[pyclass(name = "XTreatment", module = "weaver._weaver", from_py_object)]
#[doc = "How parse reads an X in a p. description where a stop and any residue could both stand.\n\nError refuses the description as an AmbiguousResidueError; Stop reads the X as a\nstop, the convention before X meant any residue; Unknown reads it as any residue,\nXaa. An X with one possible reading is read as it whatever the treatment."]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PyXTreatment {
    Error,
    Stop,
    Unknown,
}

impl From<PyXTreatment> for ::hgvs_weaver::XTreatment {
    fn from(t: PyXTreatment) -> Self {
        match t {
            PyXTreatment::Error => ::hgvs_weaver::XTreatment::Error,
            PyXTreatment::Stop => ::hgvs_weaver::XTreatment::Stop,
            PyXTreatment::Unknown => ::hgvs_weaver::XTreatment::Unknown,
        }
    }
}

#[pymethods]
impl PyXTreatment {
    fn __reduce__<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, pyo3::types::PyTuple>> {
        let getattr = slf.py().import("builtins")?.getattr("getattr")?;
        let name = format!("{:?}", *slf.borrow());
        (getattr, (slf.as_any().get_type(), name)).into_pyobject(slf.py())
    }
    fn __repr__(&self) -> String {
        format!("XTreatment.{:?}", self)
    }
    fn __eq__(&self, other: &Self) -> bool {
        self == other
    }
    fn __hash__(&self) -> u64 {
        let mut s = std::collections::hash_map::DefaultHasher::new();
        std::hash::Hash::hash(self, &mut s);
        std::hash::Hasher::finish(&s)
    }
}

#[pyclass(name = "Variant", module = "weaver._weaver", skip_from_py_object)]
#[doc = "Represents a parsed HGVS description.\n\nProvides access to the description's accession, gene symbol, and coordinate type.\nVariants can be formatted back to HGVS strings or converted to JSON/dict representations.\n\nA cis allele, NM_004006.2:c.[145C>T;147C>G], is one Variant whose\nmembers are the plain descriptions written between the brackets."]
#[derive(Clone)]
pub struct PyVariant {
    pub inner: SequenceVariant,
}

#[pymethods]
impl PyVariant {
    #[getter]
    #[doc = "The primary accession of the description (e.g., 'NM_000051.3')."]
    fn ac(&self) -> String {
        self.inner.ac().to_string()
    }

    #[getter]
    #[doc = "The gene symbol associated with the description, if available."]
    fn gene(&self) -> Option<String> {
        self.inner.gene().map(|s| s.to_string())
    }

    #[getter]
    #[doc = "The coordinate type of the description ('g', 'c', 'p', etc.); for a cis allele, its members'."]
    fn coordinate_type(&self) -> String {
        self.inner.coordinate_type().to_string()
    }

    #[getter]
    #[doc = "The members of a cis allele, c.[145C>T;147C>G], as plain Variants in the\norder written; None for a plain description.\n\nThe projections between g., c., n. and r. take the whole allele and\nproject it member by member."]
    fn members(&self) -> Option<Vec<PyVariant>> {
        match &self.inner {
            SequenceVariant::CisPhased(cis) => Some(
                cis.members
                    .iter()
                    .map(|m| PyVariant { inner: m.clone() })
                    .collect(),
            ),
            _ => None,
        }
    }

    #[doc = "Formats the description back into a standard HGVS string."]
    fn format(&self) -> String {
        self.inner.to_string()
    }

    #[doc = "Returns a JSON string representation of the internal description structure."]
    fn to_json(&self) -> PyResult<String> {
        serde_json::to_string(&self.inner)
            .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))
    }

    #[doc = "Returns a dictionary representation of the internal description structure."]
    fn to_dict(&self, py: Python) -> PyResult<Py<PyAny>> {
        let json_str = self.to_json()?;
        let json_mod = py.import("json")?;
        let dict = json_mod.call_method1("loads", (json_str,))?;
        Ok(dict.unbind())
    }

    #[staticmethod]
    #[doc = "Constructs a Variant from a dictionary produced by to_dict.\n\nArgs:\n    d: A dict with the same structure as returned by to_dict.\n\nReturns:\n    A Variant object.\n\nRaises:\n    ValueError: If the dict cannot be deserialised into a valid description."]
    fn from_dict(py: Python, d: Py<PyAny>) -> PyResult<PyVariant> {
        let json_mod = py.import("json")?;
        let json_str: String = json_mod.call_method1("dumps", (d,))?.extract::<String>()?;
        let inner: SequenceVariant = serde_json::from_str(&json_str)
            .map_err(|e| pyo3::exceptions::PyValueError::new_err(e.to_string()))?;
        Ok(PyVariant { inner })
    }

    fn __str__(&self) -> String {
        self.format()
    }

    fn __repr__(&self) -> String {
        format!("<weaver.Variant {}>", self.format())
    }

    fn __reduce__(&self, py: Python) -> PyResult<Py<PyAny>> {
        let module = py.import("weaver._weaver")?;
        let parse_fn: pyo3::Bound<'_, pyo3::PyAny> = module.getattr("parse")?;
        let args: pyo3::Bound<'_, pyo3::PyAny> =
            pyo3::types::PyTuple::new(py, [self.format()])?.into_any();
        Ok(pyo3::types::PyTuple::new(py, [parse_fn, args])?
            .into_any()
            .unbind())
    }

    #[doc = "Validates the positions the description names, and the bases and residues it writes, against a DataProvider.\n\nAn exonic c., n. or r. base is read on the transcript record, an intronic one\non the genome (on the transcript's strand), a g. or m. base on the genome and a\np. residue on the protein. A cis allele of nucleotide members must also have\none reading: members that reach for the same base are read every way the\ndescription allows.\n\nArgs:\n    provider: The provider for sequence retrieval.\n\nReturns:\n    True if every position the description names and every written base is there,\n    False where an operation reading the description would raise\n    ReferenceMismatchError or PositionOutsideSequenceError. c.= names no bases\n    and is True once its transcript is found to have a CDS.\n\nRaises:\n    ValidationError: If the description names no position or a range that runs\n        backwards, or c.= is on a transcript without a CDS. An intronic c. or n. description\n        is projected to the genome to be read, so a projection's error is raised too.\n        A cis allele whose members leave it no reading is a ValidationError naming two.\n        So is a p. description on an accession the provider classifies as a transcript or\n        genomic sequence, or a g., m., c., n. or r. one on a protein.\n    AmbiguousDescriptionError: If a cis allele has several readings; its readings\n        are each of them.\n    UnsupportedOperationError: If a cis allele has readings weaver does not list.\n        Also if an intronic position is on a transcript placed on no genome.\n    DataProviderError: If sequence data cannot be retrieved."]
    fn validate(&self, _py: Python, provider: Py<PyAny>) -> PyResult<bool> {
        let bridge = PyDataProviderBridge { provider };
        VariantMapper::new(&bridge)
            .validate(&self.inner)
            .map_err(map_hgvs_error)
    }
}

#[pyfunction]
#[doc = "Parses an HGVS string into a Variant object.\n\nSupported descriptions include genomic (g.), coding (c.), non-coding (n.),\nmitochondrial (m.), RNA (r.) and protein (p.) ones, and cis alleles\nin any of them, c.[145C>T;147C>G]: several changes on one molecule, one\nVariant whose members are the changes. The trans form c.[145C>T];[147C>G]\ndescribes two molecules and is refused.\n\nArgs:\n    input: The HGVS string to parse.\n    x_treatment: How an X in a p. description is read where a stop and any\n        residue could both stand, p.R210X or p.Arg210X: refused (the default),\n        read as a stop, or read as Xaa. The result is that of the description\n        with * or Xaa written in the X's place.\n\nReturns:\n    A Variant object.\n\nRaises:\n    MixedResidueCodesError: If a p. description writes residues in both the\n        one- and three-letter amino acid codes, p.Ala2_Gly3insDPA; *, Xaa and X\n        are in either. A ParseError, carrying every residue written in each code.\n    AmbiguousResidueError: If a p. description writes X where a stop and any\n        residue could both stand and x_treatment is XTreatment.Error. A\n        ParseError, carrying each such X; writing * or Xaa at its offsets, or\n        parsing with another treatment, reads it.\n    ParseError: If the HGVS string is malformed or unsupported.\n    UnsupportedOperationError: If the string describes changes in trans."]
#[pyo3(signature = (input, x_treatment = PyXTreatment::Error))]
fn parse(input: &str, x_treatment: PyXTreatment) -> PyResult<PyVariant> {
    let options = ::hgvs_weaver::ParseOptions::default().with_x_treatment(x_treatment.into());
    match ::hgvs_weaver::parse_hgvs_variant_with(input, options) {
        Ok(inner) => Ok(PyVariant { inner }),
        Err(e) => Err(map_hgvs_error(e)),
    }
}

/// The typed descriptions a mapper method accepts, or the ValueError Python callers expect.
macro_rules! expect_variant {
    ($name:ident, $variant:ident, $ty:ty, $what:literal) => {
        fn $name(var: &SequenceVariant) -> PyResult<&$ty> {
            match var {
                SequenceVariant::$variant(v) => Ok(v),
                SequenceVariant::CisPhased(_) => Err(pyo3::exceptions::PyValueError::new_err(
                    concat!("Expected ", $what, ", not a cis allele"),
                )),
                _ => Err(pyo3::exceptions::PyValueError::new_err(concat!(
                    "Expected ",
                    $what
                ))),
            }
        }
    };
}

/// What a projection takes: a plain description, or a cis allele of members
/// in the same coordinate system, which projects member by member.
enum OneOrCis<'v, T> {
    One(&'v T),
    Cis(&'v ::hgvs_weaver::CisPhasedVariant),
}

/// The plain description or cis allele a projection accepts, or the ValueError
/// Python callers expect.
macro_rules! expect_one_or_cis {
    ($name:ident, $variant:ident, $ty:ty, $system:literal, $what:literal) => {
        fn $name(var: &SequenceVariant) -> PyResult<OneOrCis<'_, $ty>> {
            match var {
                SequenceVariant::$variant(v) => Ok(OneOrCis::One(v)),
                SequenceVariant::CisPhased(c) if c.coordinate_type() == $system => {
                    Ok(OneOrCis::Cis(c))
                }
                _ => Err(pyo3::exceptions::PyValueError::new_err(concat!(
                    "Expected ",
                    $what,
                    " or a cis allele of such descriptions"
                ))),
            }
        }
    };
}
expect_one_or_cis!(
    expect_genomic,
    Genomic,
    ::hgvs_weaver::GVariant,
    "g",
    "a genomic description (g.)"
);
expect_variant!(
    expect_coding,
    Coding,
    ::hgvs_weaver::CVariant,
    "a coding description (c.)"
);
expect_one_or_cis!(
    expect_noncoding,
    NonCoding,
    ::hgvs_weaver::structs::NVariant,
    "n",
    "a non-coding description (n.)"
);
expect_variant!(
    expect_protein,
    Protein,
    ::hgvs_weaver::PVariant,
    "a protein description (p.)"
);
expect_one_or_cis!(
    expect_rna,
    Rna,
    ::hgvs_weaver::RVariant,
    "r",
    "an RNA description (r.)"
);
expect_one_or_cis!(
    expect_coding_or_cis,
    Coding,
    ::hgvs_weaver::CVariant,
    "c",
    "a coding description (c.)"
);

// --- Mapper and DataProvider Bridge ---

pub struct PyDataProviderBridge {
    provider: Py<PyAny>,
}

/// A Python object with `get_refget_accession(ac)` and
/// `get_accession_for_refget(refget)`, each returning `str | None`.
pub struct PyRefgetBridge {
    refget: Py<PyAny>,
}

impl PyRefgetBridge {
    fn lookup(&self, method: &str, arg: &str) -> Result<Option<String>, HgvsError> {
        Python::attach(|py| {
            self.refget
                .bind(py)
                .call_method1(method, (arg,))
                .and_then(|r| r.extract::<Option<String>>())
                .map_err(|e: PyErr| HgvsError::DataProviderError(e.to_string()))
        })
    }
}

impl ::hgvs_weaver::refget::Refget for PyRefgetBridge {
    fn refget_accession(&self, ac: &str) -> Result<Option<String>, HgvsError> {
        self.lookup("get_refget_accession", ac)
    }

    fn accession_for_refget(&self, refget: &str) -> Result<Option<String>, HgvsError> {
        self.lookup("get_accession_for_refget", refget)
    }
}

/// The name the Python protocol gives an identifier kind.
fn kind_name(kind: IdentifierKind) -> Result<&'static str, HgvsError> {
    Ok(match kind {
        IdentifierKind::Genomic => "g",
        IdentifierKind::Transcript => "c",
        IdentifierKind::Protein => "p",
        IdentifierKind::Gene => "gene",
        other => {
            return Err(HgvsError::UnsupportedOperation(format!(
                "the provider protocol has no name for {other:?}"
            )))
        }
    })
}

impl DataProvider for PyDataProviderBridge {
    fn get_transcript(
        &self,
        transcript_ac: &str,
        reference_ac: Option<&str>,
    ) -> Result<TranscriptData, HgvsError> {
        Python::attach(|py| {
            let res = self
                .provider
                .bind(py)
                .call_method1("get_transcript", (transcript_ac, reference_ac))
                .map_err(|e| HgvsError::DataProviderError(e.to_string()))?;
            let dict = res.cast_into::<PyDict>().map_err(|e| {
                HgvsError::DataProviderError(format!("Failed to cast to PyDict: {}", e))
            })?;
            let json_mod = py
                .import("json")
                .map_err(|e| HgvsError::DataProviderError(e.to_string()))?;
            let json_str: String = json_mod
                .call_method1("dumps", (dict,))
                .map_err(|e| HgvsError::DataProviderError(e.to_string()))?
                .extract::<String>()
                .map_err(|e| HgvsError::DataProviderError(e.to_string()))?;
            let data: ::hgvs_weaver::data::TranscriptData = serde_json::from_str(&json_str)
                .map_err(|e| HgvsError::DataProviderError(e.to_string()))?;
            Ok(data)
        })
    }

    fn get_seq(
        &self,
        ac: &str,
        start: i32,
        end: Option<i32>,
        kind: ::hgvs_weaver::data::IdentifierType,
    ) -> Result<String, HgvsError> {
        Python::attach(|py| {
            let py_kind: PyIdentifierType = kind.into();
            let res = self
                .provider
                .bind(py)
                .call_method1("get_seq", (ac, start, end, py_kind))
                .map_err(|e: PyErr| HgvsError::DataProviderError(e.to_string()))?;
            res.extract::<String>()
                .map_err(|e: PyErr| HgvsError::DataProviderError(e.to_string()))
        })
    }

    fn get_symbol_accessions(
        &self,
        symbol: &str,
        source_kind: IdentifierKind,
        target_kind: IdentifierKind,
    ) -> Result<Vec<(::hgvs_weaver::data::IdentifierType, String)>, HgvsError> {
        Python::attach(|py| {
            let (sk, tk) = (kind_name(source_kind)?, kind_name(target_kind)?);
            let res = self
                .provider
                .bind(py)
                .call_method1("get_symbol_accessions", (symbol, sk, tk))
                .map_err(|e: PyErr| HgvsError::DataProviderError(e.to_string()))?;
            let raw_list: Vec<(Bound<'_, PyAny>, String)> = res
                .extract::<Vec<(Bound<'_, PyAny>, String)>>()
                .map_err(|e: PyErr| {
                    HgvsError::DataProviderError(format!(
                        "Failed to extract symbol accessions: {}",
                        e
                    ))
                })?;

            let mut result = Vec::new();
            for (type_any, ac) in raw_list {
                let it = if let Ok(s) = type_any.extract::<String>() {
                    match s.as_str() {
                        "genomic_accession" => {
                            ::hgvs_weaver::data::IdentifierType::GenomicAccession
                        }
                        "transcript_accession" => {
                            ::hgvs_weaver::data::IdentifierType::TranscriptAccession
                        }
                        "protein_accession" => {
                            ::hgvs_weaver::data::IdentifierType::ProteinAccession
                        }
                        "gene_symbol" => ::hgvs_weaver::data::IdentifierType::GeneSymbol,
                        _ => ::hgvs_weaver::data::IdentifierType::Unknown,
                    }
                } else if let Ok(py_it) = type_any.extract::<PyIdentifierType>() {
                    py_it.into()
                } else {
                    ::hgvs_weaver::data::IdentifierType::Unknown
                };
                result.push((it, ac));
            }
            Ok(result)
        })
    }

    fn get_identifier_type(
        &self,
        identifier: &str,
    ) -> Result<::hgvs_weaver::data::IdentifierType, HgvsError> {
        Python::attach(|py| {
            let res = self
                .provider
                .bind(py)
                .call_method1("get_identifier_type", (identifier,))
                .map_err(|e| HgvsError::DataProviderError(e.to_string()))?;

            // Try to extract as String first (for backward compatibility or simpler mocks)
            if let Ok(s) = res.extract::<String>() {
                return Ok(match s.as_str() {
                    "genomic_accession" => ::hgvs_weaver::data::IdentifierType::GenomicAccession,
                    "transcript_accession" => {
                        ::hgvs_weaver::data::IdentifierType::TranscriptAccession
                    }
                    "protein_accession" => ::hgvs_weaver::data::IdentifierType::ProteinAccession,
                    "gene_symbol" => ::hgvs_weaver::data::IdentifierType::GeneSymbol,
                    _ => ::hgvs_weaver::data::IdentifierType::Unknown,
                });
            }

            // Otherwise try to extract as the enum type
            let py_it: PyIdentifierType = res.extract::<PyIdentifierType>().map_err(|e| {
                HgvsError::DataProviderError(format!("Failed to extract IdentifierType: {}", e))
            })?;
            Ok(py_it.into())
        })
    }
}

pub struct PyTranscriptSearchBridge {
    searcher: Py<PyAny>,
}

impl TranscriptSearch for PyTranscriptSearchBridge {
    fn get_transcripts_for_region(
        &self,
        chrom: &str,
        start: i32,
        end: i32,
    ) -> Result<Vec<String>, HgvsError> {
        Python::attach(|py| {
            let res = self
                .searcher
                .bind(py)
                .call_method1("get_transcripts_for_region", (chrom, start, end))
                .map_err(|e| HgvsError::DataProviderError(e.to_string()))?;
            res.extract::<Vec<String>>()
                .map_err(|e| HgvsError::DataProviderError(e.to_string()))
        })
    }
}

#[pyclass(name = "AccessionStatus", module = "weaver._weaver", from_py_object)]
#[doc = "Whether an accession is the version its publisher's current release names."]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PyAccessionStatus {
    Current,
    Superseded,
    Suppressed,
}

impl From<PyAccessionStatus> for ::hgvs_weaver::data::AccessionStatus {
    fn from(s: PyAccessionStatus) -> Self {
        match s {
            PyAccessionStatus::Current => Self::Current,
            PyAccessionStatus::Superseded => Self::Superseded,
            PyAccessionStatus::Suppressed => Self::Suppressed,
        }
    }
}

impl From<::hgvs_weaver::data::AccessionStatus> for PyAccessionStatus {
    fn from(s: ::hgvs_weaver::data::AccessionStatus) -> Self {
        match s {
            ::hgvs_weaver::data::AccessionStatus::Current => Self::Current,
            ::hgvs_weaver::data::AccessionStatus::Superseded => Self::Superseded,
            ::hgvs_weaver::data::AccessionStatus::Suppressed => Self::Suppressed,
            _ => unreachable!("every AccessionStatus has a Python member"),
        }
    }
}

#[pymethods]
impl PyAccessionStatus {
    fn __repr__(&self) -> String {
        format!("AccessionStatus.{:?}", self)
    }
    fn __eq__(&self, other: &Self) -> bool {
        self == other
    }
    fn __hash__(&self) -> u64 {
        let mut s = std::collections::hash_map::DefaultHasher::new();
        std::hash::Hash::hash(self, &mut s);
        std::hash::Hasher::finish(&s)
    }
}

#[pyclass(name = "AccessionTag", module = "weaver._weaver", from_py_object)]
#[doc = "A designation a curated set gives an accession: MANE Select, MANE Plus Clinical,\nRefSeq Select or Ensembl canonical."]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PyAccessionTag {
    ManeSelect,
    ManePlusClinical,
    RefSeqSelect,
    EnsemblCanonical,
}

impl From<PyAccessionTag> for ::hgvs_weaver::data::AccessionTag {
    fn from(t: PyAccessionTag) -> Self {
        match t {
            PyAccessionTag::ManeSelect => Self::ManeSelect,
            PyAccessionTag::ManePlusClinical => Self::ManePlusClinical,
            PyAccessionTag::RefSeqSelect => Self::RefSeqSelect,
            PyAccessionTag::EnsemblCanonical => Self::EnsemblCanonical,
        }
    }
}

impl From<::hgvs_weaver::data::AccessionTag> for PyAccessionTag {
    fn from(t: ::hgvs_weaver::data::AccessionTag) -> Self {
        match t {
            ::hgvs_weaver::data::AccessionTag::ManeSelect => Self::ManeSelect,
            ::hgvs_weaver::data::AccessionTag::ManePlusClinical => Self::ManePlusClinical,
            ::hgvs_weaver::data::AccessionTag::RefSeqSelect => Self::RefSeqSelect,
            ::hgvs_weaver::data::AccessionTag::EnsemblCanonical => Self::EnsemblCanonical,
            _ => unreachable!("every AccessionTag has a Python member"),
        }
    }
}

#[pymethods]
impl PyAccessionTag {
    fn __repr__(&self) -> String {
        format!("AccessionTag.{:?}", self)
    }
    fn __eq__(&self, other: &Self) -> bool {
        self == other
    }
    fn __hash__(&self) -> u64 {
        let mut s = std::collections::hash_map::DefaultHasher::new();
        std::hash::Hash::hash(self, &mut s);
        std::hash::Hasher::finish(&s)
    }
}

#[pyclass(
    name = "ConsistentVariant",
    module = "weaver._weaver",
    skip_from_py_object
)]
#[doc = "A description on an accession the store holds as one sequence, consistent with that\nsequence."]
pub struct PyConsistentVariant {
    /// The description on one accession.
    #[pyo3(get)]
    variant: PyVariant,
    /// Whether the description writes bases or residues the sequence was found
    /// to hold. Without any, it is consistent with every sequence its positions
    /// lie on, which is no evidence for this one.
    #[pyo3(get)]
    states_bases: bool,
    /// The accession's status as the catalogue records it; None without a
    /// catalogue, or where it records nothing.
    #[pyo3(get)]
    status: Option<PyAccessionStatus>,
    /// The accession's tags as the catalogue records them; empty where it
    /// records none.
    #[pyo3(get)]
    tags: Vec<PyAccessionTag>,
}

#[pymethods]
impl PyConsistentVariant {
    fn __repr__(&self) -> String {
        format!(
            "ConsistentVariant({}, states_bases={}, status={:?}, tags={:?})",
            self.variant.inner, self.states_bases, self.status, self.tags
        )
    }
}

/// A Python object with `get_accession_versions(ac)` and
/// `get_accession_info(ac)`, as an [`AccessionCatalogue`](::hgvs_weaver::data::AccessionCatalogue).
pub struct PyAccessionCatalogueBridge {
    catalogue: Py<PyAny>,
}

impl ::hgvs_weaver::data::AccessionCatalogue for PyAccessionCatalogueBridge {
    fn get_accession_versions(&self, ac: &str) -> Result<Vec<String>, HgvsError> {
        Python::attach(|py| {
            self.catalogue
                .bind(py)
                .call_method1("get_accession_versions", (ac,))
                .and_then(|r| r.extract::<Vec<String>>())
                .map_err(|e: PyErr| HgvsError::DataProviderError(e.to_string()))
        })
    }

    fn get_accession_info(
        &self,
        ac: &str,
    ) -> Result<Option<::hgvs_weaver::data::AccessionInfo>, HgvsError> {
        let provider_error = |e: PyErr| HgvsError::DataProviderError(e.to_string());
        Python::attach(|py| {
            let info = self
                .catalogue
                .bind(py)
                .call_method1("get_accession_info", (ac,))
                .map_err(provider_error)?;
            if info.is_none() {
                return Ok(None);
            }
            let (status, tags): (Bound<'_, PyAny>, Vec<Bound<'_, PyAny>>) =
                info.extract().map_err(provider_error)?;
            Ok(Some(::hgvs_weaver::data::AccessionInfo {
                status: accession_status(ac, &status)?,
                tags: tags
                    .iter()
                    .map(|tag| accession_tag(ac, tag))
                    .collect::<Result<_, _>>()?,
            }))
        })
    }
}

/// A status a catalogue answered, as an `AccessionStatus` or its name.
fn accession_status(
    ac: &str,
    status: &Bound<'_, PyAny>,
) -> Result<::hgvs_weaver::data::AccessionStatus, HgvsError> {
    use ::hgvs_weaver::data::AccessionStatus as S;
    if let Ok(s) = status.extract::<PyAccessionStatus>() {
        return Ok(s.into());
    }
    match status.extract::<String>().as_deref() {
        Ok("current") => Ok(S::Current),
        Ok("superseded") => Ok(S::Superseded),
        Ok("suppressed") => Ok(S::Suppressed),
        _ => Err(HgvsError::DataProviderError(format!(
            "the catalogue gave {ac} the status {status}, which is not 'current', 'superseded' or 'suppressed'"
        ))),
    }
}

/// A tag a catalogue answered, as an `AccessionTag` or its name.
fn accession_tag(
    ac: &str,
    tag: &Bound<'_, PyAny>,
) -> Result<::hgvs_weaver::data::AccessionTag, HgvsError> {
    use ::hgvs_weaver::data::AccessionTag as T;
    if let Ok(t) = tag.extract::<PyAccessionTag>() {
        return Ok(t.into());
    }
    match tag.extract::<String>().as_deref() {
        Ok("mane_select") => Ok(T::ManeSelect),
        Ok("mane_plus_clinical") => Ok(T::ManePlusClinical),
        Ok("refseq_select") => Ok(T::RefSeqSelect),
        Ok("ensembl_canonical") => Ok(T::EnsemblCanonical),
        _ => Err(HgvsError::DataProviderError(format!(
            "the catalogue gave {ac} the tag {tag}, which is not 'mane_select', \
             'mane_plus_clinical', 'refseq_select' or 'ensembl_canonical'"
        ))),
    }
}

#[pyclass(name = "VariantMapper", module = "weaver._weaver")]
#[doc = "High-level projection engine.\n\nProjects descriptions between coordinate systems (e.g., g. to c.)\nand predicts the protein consequence of coding descriptions (c. to p.).\nRequires a DataProvider to retrieve transcript models and sequences."]
pub struct PyVariantMapper {
    pub bridge: PyDataProviderBridge,
    /// Sequence blocks and refget accessions, kept for the mapper's lifetime.
    cache: std::sync::Arc<::hgvs_weaver::reference::SequenceCache>,
    refget: Option<PyRefgetBridge>,
}

impl PyVariantMapper {
    /// A mapper over this object's provider, cache and refget lookup.
    fn mapper(&self) -> VariantMapper<'_> {
        let refget = self
            .refget
            .as_ref()
            .map(|r| r as &dyn ::hgvs_weaver::refget::Refget);
        VariantMapper::from_store(::hgvs_weaver::reference::ReferenceStore::shared(
            &self.bridge,
            std::sync::Arc::clone(&self.cache),
            refget,
        ))
    }
}

#[pymethods]
impl PyVariantMapper {
    #[new]
    #[pyo3(signature = (provider, refget=None))]
    #[doc = "Creates a new VariantMapper with the given DataProvider.\n\nThe mapper caches the sequence blocks, refget accessions and identifier\ntypes it fetches for as long as it lives, so keep one and reuse it.\n\nArgs:\n    provider: The DataProvider for transcripts and sequences.\n    refget: Optional Refget lookup: an object with get_refget_accession(ac)\n        and get_accession_for_refget(refget), each returning str | None (a\n        weaver.refget.RefgetProvider is one). Without it refget accessions\n        are computed from the whole sequence and from_vrs needs the\n        accession passed."]
    fn new(provider: Py<PyAny>, refget: Option<Py<PyAny>>) -> Self {
        PyVariantMapper {
            bridge: PyDataProviderBridge { provider },
            cache: std::sync::Arc::new(::hgvs_weaver::reference::SequenceCache::new()),
            refget: refget.map(|refget| PyRefgetBridge { refget }),
        }
    }
    #[pyo3(signature = (var_g, transcript_ac))]
    #[doc = "Projects a genomic description (g.) onto a specific transcript as a coding description (c.).\n\nThe edit is re-read against the transcript: a written base the genome has\nbut the record does not becomes the record's base, and a change the record\nalready carries is written =; no change on the genome (g.123=) is the record's\nbase becoming the genome's where the two differ, and a duplication or\ninversion carries the genome's bases. An intronic position has no transcript base and\nis carried as given. A range whose ends lie in two exons is written over\nthe c. range that numbers the same bases, intron included: g.19_31dup\nover c.4, c.5, the intron and c.6 is c.4_6dup. Where the record's bases\nthere differ from the genome's, only a statement projects, as the\nrecord's correction.\n\nA cis allele of g. members, g.[a;b], projects member by member to a\ncis allele on the transcript, its members written in reverse on a\nminus-strand transcript. A member that fails raises CisMemberError,\nnaming the member and holding its own error as source.\n\nArgs:\n    var_g: The genomic Variant to project.\n    transcript_ac: The accession of the target transcript.\n\nReturns:\n    A new Variant object in 'c.' coordinates.\n\nRaises:\n    ValueError: If var_g is not a genomic description or a cis allele of them.\n    UnsupportedOperationError: If a range whose ends lie in two exons\n        changes bases where the record differs from the genome, or ends\n        on bases only one of them holds.\n        Also if the transcript is placed on no genome.\n    ValidationError: If var_g is on an accession the provider classifies as a protein, or\n        transcript_ac names a protein.\n    HGVSError: If projection fails due to data or alignment issues."]
    fn g_to_c(&self, _py: Python, var_g: &PyVariant, transcript_ac: String) -> PyResult<PyVariant> {
        let mapper = self.mapper();
        let inner = match expect_genomic(&var_g.inner)? {
            OneOrCis::One(v) => mapper
                .g_to_c(v, &transcript_ac)
                .map(SequenceVariant::Coding),
            OneOrCis::Cis(c) => mapper
                .g_to_c_cis(c, &transcript_ac)
                .map(SequenceVariant::CisPhased),
        }
        .map_err(map_hgvs_error)?;
        Ok(PyVariant { inner })
    }

    #[pyo3(signature = (var_g, searcher))]
    #[doc = "Projects a genomic description (g.) onto every overlapping transcript the searcher finds.\n\nA cis allele of g. members gives a cis allele on each transcript\nevery member projects to, as g_to_c does.\n\nArgs:\n    var_g: The genomic Variant to project.\n    searcher: An object implementing the TranscriptSearch protocol.\n\nReturns:\n    A list of Variant objects in 'c.' coordinates.\n\nRaises:\n    ValueError: If var_g is not a genomic description or a cis allele of them.\n    UnsupportedOperationError: If the search names a transcript placed on no genome.\n    HGVSError: If projection fails due to data or alignment issues."]
    fn g_to_c_all(
        &self,
        _py: Python,
        var_g: &PyVariant,
        searcher: Py<PyAny>,
    ) -> PyResult<Vec<PyVariant>> {
        let mapper = self.mapper();
        let bridge_searcher = PyTranscriptSearchBridge { searcher };
        let res: Vec<SequenceVariant> = match expect_genomic(&var_g.inner)? {
            OneOrCis::One(v) => mapper
                .g_to_c_all(v, &bridge_searcher)
                .map(|all| all.into_iter().map(SequenceVariant::Coding).collect()),
            OneOrCis::Cis(c) => mapper
                .g_to_c_all_cis(c, &bridge_searcher)
                .map(|all| all.into_iter().map(SequenceVariant::CisPhased).collect()),
        }
        .map_err(map_hgvs_error)?;
        Ok(res.into_iter().map(|inner| PyVariant { inner }).collect())
    }

    #[pyo3(signature = (var, catalogue = None))]
    #[doc = "The consistent variants of a description: the description on each accession the\nstore holds as one sequence, consistent with that sequence as validate finds it.\n\nA gene symbol gives the description on each of the gene's accessions that can carry\nit: coding transcripts for c., any transcript for n., and for r. unless it counts\na position from the CDS, proteins for p., genomic sequences for g. An\nunversioned accession gives it on each version the catalogue lists, newest first,\nor on the accession itself where the catalogue lists that alone, for a record with\nno version of its own. A versioned accession gives the description itself.\nEach description returned gives itself alone. Choosing among them, such as the MANE\nSelect transcript where it is consistent, is the caller's.\n\nArgs:\n    var: The Variant, on a gene symbol, an unversioned accession or a versioned one.\n    catalogue: Optional AccessionCatalogue: lists the versions of an unversioned\n        accession, and gives each result its status and tags. Without it, an\n        unversioned accession is an error, and status is None.\n\nReturns:\n    A list of ConsistentVariant, empty when the store holds sequences under the\n    name and none is consistent with the description.\n\nRaises:\n    DataProviderError: If the store holds nothing under the name of the\n        description's kind, or the name is an unversioned accession and there is no\n        catalogue, or the catalogue lists something other than the name's versions, or the\n        provider or catalogue fails.\n    UnsupportedOperationError: If nothing is consistent and a transcript placed on no\n        genome, which cannot be read for a description that needs the genome, might have been.\n    HGVSError: If validate raises rather than answering for a candidate."]
    fn consistent_variants(
        &self,
        var: &PyVariant,
        catalogue: Option<Py<PyAny>>,
    ) -> PyResult<Vec<PyConsistentVariant>> {
        let mapper = self.mapper();
        let bridge = catalogue.map(|catalogue| PyAccessionCatalogueBridge { catalogue });
        let found = mapper
            .consistent_variants(
                &var.inner,
                bridge
                    .as_ref()
                    .map(|b| b as &dyn ::hgvs_weaver::data::AccessionCatalogue),
            )
            .map_err(map_hgvs_error)?;
        Ok(found
            .into_iter()
            .map(|c| PyConsistentVariant {
                variant: PyVariant { inner: c.variant },
                states_bases: c.states_bases,
                status: c.info.as_ref().map(|i| i.status.into()),
                tags: c
                    .info
                    .map(|i| i.tags.into_iter().map(Into::into).collect())
                    .unwrap_or_default(),
            })
            .collect())
    }

    #[pyo3(signature = (var_c, reference_ac = None))]
    #[doc = "Projects a coding description (c.) onto the genome (g.).\n\nA range across an exon junction is the genomic range it numbers, the\nintron included: c.4_6dup across the junction after c.5 duplicates\nc.4, c.5, the intron and c.6.\n\nThe edit is re-read against the genome: a written base the record has\nbut the genome does not becomes the genome's base, and a change the genome\nalready carries is written =; no change on the record (c.123=) is the genome's\nbase becoming the record's where the two differ, and a duplication or\ninversion carries the record's bases (c.123dup over a differing genomic base\nis g.…delinsCC, as VariantValidator writes it).\n\nA cis allele of c. members, c.[a;b], projects member by member to a\ncis allele on the genome, its members written in reverse from a\nminus-strand transcript. A member that fails raises CisMemberError,\nnaming the member and holding its own error as source.\n\nArgs:\n    var_c: The coding Variant to project.\n    reference_ac: Optional accession of the genome. If not provided, the genome the provider places the transcript on is used.\n\nReturns:\n    A new Variant object in 'g.' coordinates.\n\nRaises:\n    ValueError: If var_c is not a coding description or a cis allele of them.\n    ReferenceMismatchError: If a base the description writes is not the record's\n        (exonic) or the genome's on the transcript's strand (intronic).\n    PositionOutsideSequenceError: If a position lies past the transcript's last base, or an intronic\n        one lies past the end of the genome, counts its offset from a base that is not an exon\n        border, or lies past the end of its intron.\n    UnsupportedOperationError: If the description inserts at an exon\n        junction (c.5_6insT where c.5 and c.6 lie in different\n        exons), which is before or after the intron on the genome.\n        The message names the spelling at each end of the intron,\n        c.5_5+1insT and c.6-1_6insT, either of which projects.\n        Also if the transcript is placed on no genome.\n    ValidationError: If var_c is on an accession the provider classifies as a protein, or\n        reference_ac names a protein.\n    HGVSError: If projection fails due to data or alignment issues."]
    fn c_to_g(
        &self,
        _py: Python,
        var_c: &PyVariant,
        reference_ac: Option<String>,
    ) -> PyResult<PyVariant> {
        let mapper = self.mapper();
        let reference_ac = reference_ac.as_deref();
        let inner = match expect_coding_or_cis(&var_c.inner)? {
            OneOrCis::One(v) => mapper.c_to_g(v, reference_ac).map(SequenceVariant::Genomic),
            OneOrCis::Cis(c) => mapper
                .c_to_g_cis(c, reference_ac)
                .map(SequenceVariant::CisPhased),
        }
        .map_err(map_hgvs_error)?;
        Ok(PyVariant { inner })
    }

    #[pyo3(signature = (var_n, reference_ac = None))]
    #[doc = "Projects a non-coding description (n.) onto the genome (g.).\n\nA cis allele of n. members projects member by member, as c_to_g\nprojects one of c. members.\n\nArgs:\n    var_n: The non-coding Variant to project.\n    reference_ac: Optional accession of the genome.\n\nReturns:\n    A new Variant object in 'g.' coordinates.\n\nRaises:\n    ValueError: If var_n is not a non-coding description or a cis allele of them.\n    UnsupportedOperationError: If the description inserts at an exon\n        junction, as c_to_g refuses.\n        Also if the transcript is placed on no genome.\n    HGVSError: If projection fails due to data or alignment issues."]
    fn n_to_g(
        &self,
        _py: Python,
        var_n: &PyVariant,
        reference_ac: Option<String>,
    ) -> PyResult<PyVariant> {
        let mapper = self.mapper();
        let reference_ac = reference_ac.as_deref();
        let inner = match expect_noncoding(&var_n.inner)? {
            OneOrCis::One(v) => mapper.n_to_g(v, reference_ac).map(SequenceVariant::Genomic),
            OneOrCis::Cis(c) => mapper
                .n_to_g_cis(c, reference_ac)
                .map(SequenceVariant::CisPhased),
        }
        .map_err(map_hgvs_error)?;
        Ok(PyVariant { inner })
    }

    #[pyo3(signature = (var_c, protein_ac=None))]
    #[doc = "Projects a coding description (c.) or an RNA description (r.) to its protein consequence (p.).\n\nAn r. description is predicted from its c. spelling; a statement about the\ntranscript (r.0, r.spl, r.?, r.=) becomes the matching statement about the\nprotein (p.0?, p.?, p.(=)). c.=, the whole transcript unchanged, predicts\np.(=) on the protein the transcript encodes; a protein_ac naming another\nprotein is an error. Every form needs a transcript with a CDS. r.(?)\nsays the RNA follows a DNA change it does not carry, so it has no\nprotein consequence of its own and raises UnsupportedOperationError.\n\nA cis allele of c. members, c.[a;b], is predicted from the sequence\nits members make together, as one change: c.[4A>T;6A>T] predicts what\nc.4_6delinsTAT does. Changes apart are written as the members of a\npredicted protein allele, c.[4A>C;13T>G] as p.[(Lys2Gln;Tyr5Asp)], and\nresidues whose whole codon the allele states unchanged, and the\nchanges leave as they were, as members beside them, p.[(Ala4=;Tyr5Asp)].\n\nArgs:\n    var_c: The coding or RNA Variant to project, or a cis allele of\n        c. members.\n    protein_ac: Optional protein accession. If not provided, it will be retrieved from the DataProvider.\n\nReturns:\n    A new Variant object in 'p.' coordinates: a single description, or a\n    cis allele of p. members.\n\nRaises:\n    ValueError: If var_c is none of a coding description, an RNA description or a\n        cis allele of c. members.\n    UnsupportedOperationError: If var_c is r.(?), which has no protein consequence of its own,\n        or an allele with a member at an uncertain position or whose bases\n        are not written, or a member past the stop that shifts the frame of\n        the read-through.\n        Also if an intronic position is on a transcript placed on no genome.\n    NoProteinStatementError: If var_c is an identity that covers no whole codon,\n        which states bases and no residue, or an allele that changes\n        nothing and states no whole codon.\n    AmbiguousDescriptionError: If a cis allele has several readings.\n    ValidationError: If a cis allele has no reading, or the transcript's CDS is open at the\n        5' end. It is raised too where var_c is on an accession the provider classifies as a\n        protein, or protein_ac names a transcript or genomic sequence.\n    PositionOutsideSequenceError: If a position lies past the transcript's last base, or an intronic\n        one counts its offset from a base that is not an exon border, or lies past the end of its\n        intron.\n    HGVSError: If projection fails due to data retrieval or out-of-bounds coordinates."]
    fn c_to_p(
        &self,
        _py: Python,
        var_c: &PyVariant,
        protein_ac: Option<String>,
    ) -> PyResult<PyVariant> {
        let mapper = self.mapper();
        let protein_ac = protein_ac.as_deref();
        let inner = match &var_c.inner {
            SequenceVariant::Coding(v) => mapper.c_to_p(v, protein_ac).map(SequenceVariant::Protein),
            SequenceVariant::Rna(r) => mapper.r_to_p(r, protein_ac).map(SequenceVariant::Protein),
            SequenceVariant::CisPhased(c) if c.coordinate_type() == "c" => {
                mapper.c_to_p_cis(c, protein_ac)
            }
            _ => {
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "Expected a coding description (c.), an RNA description (r.) or a cis allele of c. members",
                ))
            }
        }
        .map_err(map_hgvs_error)?;
        Ok(PyVariant { inner })
    }

    #[pyo3(signature = (var))]
    #[doc = "States the consequence terms of a coding (c.) or non-coding (n.) description on its transcript.\n\nThe terms are the Sequence Ontology terms Ensembl's Variant Effect Predictor reports for a transcript,\nspelled as Ensembl spells them and most severe first by its order: every term that holds, so a change\nbeside an exon border carries a splice term with its coding term. They are the terms of the change,\nwhichever way it is spelled: of the bases that differ once the bases a delins writes back are taken off,\nand, for an insertion or deletion in a repeat, of the 3'-most position in its exon. What it does to the\nprotein is read from the edited transcript's codons, as c_to_p reads it. A change whose terms these do\nnot settle raises NoConsequenceTermsError; no term stands in for one that is not known. Outside an exon,\nand where a change reaches an exon's border, the bases are read from the genome the transcript is placed on.\n\nArgs:\n    var: The coding or non-coding Variant.\n\nReturns:\n    The terms, most severe first; never empty.\n\nRaises:\n    ValueError: If var is neither a c. nor an n. description, nor a cis allele of them.\n    NoConsequenceTermsError: If the terms are not stated: its refusal says why.\n    UnsupportedOperationError: If var is not one change of written bases at an exact position: an\n        identity or a delins that writes every base back, an uncertain position, bases known only by\n        their count or written as N, a repeat, a copy number or a conversion. Also if the change\n        copies or turns more than 100,000 bases, or lies in a repeat longer than that.\n    UnplacedError: If the transcript is placed on no genome, whose exons are then not known.\n    ReferenceMismatchError: If a base var writes is not what its reference holds.\n    PositionOutsideSequenceError: If a position lies past the transcript's last base, or an intronic\n        one counts its offset from a base that is not an exon border, or lies past the end of its\n        intron.\n    ValidationError: If a position lies before the transcript's first base or past an end of the\n        genome, a range runs backwards, an insertion is not written between two neighbouring bases,\n        or the transcript model declares one end of a coding sequence or a coding sequence that does\n        not lie in its record.\n    DataProviderError: If the provider does not give the transcript or one of the sequences."]
    fn consequence_terms(&self, _py: Python, var: &PyVariant) -> PyResult<Vec<&'static str>> {
        let on_a_transcript = match &var.inner {
            SequenceVariant::Coding(_) | SequenceVariant::NonCoding(_) => true,
            SequenceVariant::CisPhased(c) => matches!(c.coordinate_type(), "c" | "n"),
            _ => false,
        };
        if !on_a_transcript {
            return Err(pyo3::exceptions::PyValueError::new_err(
                "Expected a coding description (c.) or a non-coding description (n.)",
            ));
        }
        let terms = self
            .mapper()
            .consequence_terms(&var.inner)
            .map_err(map_hgvs_error)?;
        Ok(terms.into_iter().map(|term| term.as_str()).collect())
    }

    #[pyo3(signature = (var_c, protein_ac=None))]
    #[doc = "Returns the GA4GH VRS 2.0 Allele of a coding description's protein consequence, on the protein sequence.\n\nThe residues from the first change to the end of the protein become the\nresidues the edited transcript encodes, up to its new stop, then the allele\nis canonicalised. Unlike to_vrs on a p. description this covers frameshifts,\nextensions and stop losses. The predicted p. description is carried as an\nhgvs.p expression.\n\nArgs:\n    var_c: The coding Variant.\n    protein_ac: Optional protein accession; else the protein the provider names for the transcript.\n\nRaises:\n    ValueError: If var_c is not a coding description.\n    HGVSError: If the consequence is a statement (p.?, p.(Met1?)), or the translated CDS is not the protein the provider serves."]
    fn protein_vrs<'py>(
        &self,
        py: Python<'py>,
        var_c: &PyVariant,
        protein_ac: Option<String>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let v = expect_coding(&var_c.inner)?;
        let mapper = self.mapper();
        let json_str = mapper
            .protein_vrs(v, protein_ac.as_deref())
            .map_err(map_hgvs_error)?
            .to_json();
        json_object(py, &json_str)
    }

    #[pyo3(signature = (var_c, protein_ac=None))]
    #[doc = "Returns the SPDI of a coding description's protein consequence, on the protein sequence.\n\nSee protein_vrs for what the allele is.\n\nArgs:\n    var_c: The coding Variant.\n    protein_ac: Optional protein accession; else the protein the provider names for the transcript."]
    fn protein_spdi(
        &self,
        _py: Python,
        var_c: &PyVariant,
        protein_ac: Option<String>,
    ) -> PyResult<String> {
        let v = expect_coding(&var_c.inner)?;
        let mapper = self.mapper();
        Ok(mapper
            .protein_allele(v, protein_ac.as_deref())
            .map_err(map_hgvs_error)?
            .spdi())
    }

    #[pyo3(signature = (var_r, reference_ac = None))]
    #[doc = "Projects an RNA description (r.) onto the genome (g.).\n\nOnly a change within one exon has a genomic form; one spanning an exon\njunction describes the spliced RNA and raises UnsupportedOperationError.\n\nA cis allele of r. members projects member by member, as c_to_g\nprojects one of c. members: a member spanning an exon junction fails the\nallele, with a CisMemberError whose source is that UnsupportedOperationError.\n\nArgs:\n    var_r: The RNA Variant to project.\n    reference_ac: Optional accession of the genome.\n\nReturns:\n    A new Variant object in 'g.' coordinates.\n\nRaises:\n    ValueError: If var_r is not an RNA description or a cis allele of them.\n    UnsupportedOperationError: If the transcript is placed on no genome.\n    HGVSError: If projection fails."]
    fn r_to_g(
        &self,
        _py: Python,
        var_r: &PyVariant,
        reference_ac: Option<String>,
    ) -> PyResult<PyVariant> {
        let mapper = self.mapper();
        let reference_ac = reference_ac.as_deref();
        let inner = match expect_rna(&var_r.inner)? {
            OneOrCis::One(v) => mapper.r_to_g(v, reference_ac).map(SequenceVariant::Genomic),
            OneOrCis::Cis(c) => mapper
                .r_to_g_cis(c, reference_ac)
                .map(SequenceVariant::CisPhased),
        }
        .map_err(map_hgvs_error)?;
        Ok(PyVariant { inner })
    }

    #[pyo3(signature = (var_r))]
    #[doc = "Respells an RNA description (r.) as the coding description (c.) it is numbered from.\n\nr. positions on a coding transcript are c. positions; the bases become\nuppercase DNA letters (u to T).\n\nA cis allele of r. members is respelled member by member.\n\nRaises:\n    ValueError: If var_r is not an RNA description or a cis allele of them.\n    HGVSError: If the transcript has no CDS, or the description is a statement about the transcript (r.0, r.spl)."]
    fn r_to_c(&self, _py: Python, var_r: &PyVariant) -> PyResult<PyVariant> {
        let mapper = self.mapper();
        let inner = match expect_rna(&var_r.inner)? {
            OneOrCis::One(v) => mapper.r_to_c(v).map(SequenceVariant::Coding),
            OneOrCis::Cis(c) => mapper.r_to_c_cis(c).map(SequenceVariant::CisPhased),
        }
        .map_err(map_hgvs_error)?;
        Ok(PyVariant { inner })
    }

    #[pyo3(signature = (var_r))]
    #[doc = "Respells an RNA description (r.) on a non-coding transcript as the n. description it is numbered from.\n\nA cis allele of r. members is respelled member by member.\n\nRaises:\n    ValueError: If var_r is not an RNA description or a cis allele of them.\n    HGVSError: If the transcript has a CDS (use r_to_c), or the description is a statement about the transcript."]
    fn r_to_n(&self, _py: Python, var_r: &PyVariant) -> PyResult<PyVariant> {
        let mapper = self.mapper();
        let inner = match expect_rna(&var_r.inner)? {
            OneOrCis::One(v) => mapper.r_to_n(v).map(SequenceVariant::NonCoding),
            OneOrCis::Cis(c) => mapper.r_to_n_cis(c).map(SequenceVariant::CisPhased),
        }
        .map_err(map_hgvs_error)?;
        Ok(PyVariant { inner })
    }

    #[pyo3(signature = (var_c))]
    #[doc = "Respells a coding description (c.) as an RNA description (r.): the same positions, bases in lowercase RNA letters (T to u).\n\nA cis allele of c. members is respelled member by member.\n\nRaises:\n    ValueError: If var_c is not a coding description or a cis allele of them."]
    fn c_to_r(&self, _py: Python, var_c: &PyVariant) -> PyResult<PyVariant> {
        let mapper = self.mapper();
        let inner = match expect_coding_or_cis(&var_c.inner)? {
            OneOrCis::One(v) => mapper.c_to_r(v).map(SequenceVariant::Rna),
            OneOrCis::Cis(c) => mapper.c_to_r_cis(c).map(SequenceVariant::CisPhased),
        }
        .map_err(map_hgvs_error)?;
        Ok(PyVariant { inner })
    }

    #[pyo3(signature = (var_n))]
    #[doc = "Respells a non-coding description (n.) as an RNA description (r.): the same positions, bases in lowercase RNA letters (T to u).\n\nA cis allele of n. members is respelled member by member.\n\nRaises:\n    ValueError: If var_n is not a non-coding description or a cis allele of them."]
    fn n_to_r(&self, _py: Python, var_n: &PyVariant) -> PyResult<PyVariant> {
        let mapper = self.mapper();
        let inner = match expect_noncoding(&var_n.inner)? {
            OneOrCis::One(v) => mapper.n_to_r(v).map(SequenceVariant::Rna),
            OneOrCis::Cis(c) => mapper.n_to_r_cis(c).map(SequenceVariant::CisPhased),
        }
        .map_err(map_hgvs_error)?;
        Ok(PyVariant { inner })
    }

    #[pyo3(signature = (var_p, transcript_ac=None))]
    #[doc = "Back-translates a protein substitution (p.) to a coding description (c.).\n\nCurrently handles single amino acid substitutions only. When multiple codons\ncould produce the target amino acid, the one requiring the fewest nucleotide\nchanges is chosen. The residue var_p names is read on the protein, so the\nprovider must serve the protein's sequence.\n\nArgs:\n    var_p: The protein Variant to back-translate.\n    transcript_ac: Optional transcript accession (NM_). Required if the DataProvider cannot resolve NP to NM.\n\nReturns:\n    A tuple of (Variant in 'c.' coordinates, is_unique: bool).\n    is_unique is True if the back-translation is unambiguous.\n\nRaises:\n    ValueError: If var_p is not a protein description.\n    ReferenceMismatchError: If the residue var_p names is not the protein's.\n    PositionOutsideSequenceError: If var_p names a position past the protein's stop.\n    ValidationError: If var_p is on an accession the provider classifies as a transcript or\n        genomic sequence, or transcript_ac names a protein.\n    HGVSError: If back-translation fails due to unsupported consequence or missing transcript."]
    fn p_to_c(
        &self,
        _py: Python,
        var_p: &PyVariant,
        transcript_ac: Option<String>,
    ) -> PyResult<(PyVariant, bool)> {
        let v = expect_protein(&var_p.inner)?;
        let mapper = self.mapper();
        let (res, is_unique) = mapper
            .p_to_c(v, transcript_ac.as_deref())
            .map_err(map_hgvs_error)?;
        Ok((
            PyVariant {
                inner: SequenceVariant::Coding(res),
            },
            is_unique,
        ))
    }

    #[pyo3(signature = (var))]
    #[doc = "Returns the GA4GH VRS 2.0 object for a description as a dict: an Allele, a\nCopyNumberCount for a copy-number edit, a CopyNumberChange for a\nduplication with uncertain breakpoints, or a CisPhasedBlock for a cis\nallele.\n\nA nucleotide description is projected to the genome; a protein\ndescription stays on its protein. Either is canonicalised (fully justified\nover its region of ambiguity) and rendered with computed identifiers. The\nsequence is identified by its refget accession, from the Refget given at\nconstruction or computed from the whole sequence.\n\nA g. or m. copy-number edit, g.1000_2000copy3, becomes a CopyNumberCount\nover the range with the count as ``copies``; it is not normalised.\n\nA g. or m. duplication with uncertain breakpoints,\ng.(100_200)_(300_400)dup, has no Allele (its bases are unknown) and\nbecomes a CopyNumberChange over the Range bounds with ``copyChange``\n\"gain\" (EFO:0030070, copy number gain); a deletion with uncertain\nbreakpoints stays an Allele, as below.\n\nAn insertion of bases known only by number, c.123_124insN[20] (also the\nolder ins(20); insN[(20_30)] for a range of lengths), becomes an Allele\nover the insertion point whose state is a LengthExpression,\n``{\"type\": \"LengthExpression\", \"length\": 20}``; delinsN[20] does the\nsame over the deleted range. Unknown bases cannot slide, so neither is\nnormalised.\n\nA cis allele of nucleotide members is projected to the genome, where the\nmembers that overlap, touch or would shift into each other become one Allele,\na change justified only up to a positional identity beside it in the allele;\nno codon groups them there, so a c. allele and its g. projection get one\nidentifier. One that is a single change there is that change's object;\notherwise it becomes a CisPhasedBlock whose ``members`` are the Alleles, in\norder along the genome, with the shared sequence as ``sequenceReference``. Its\nidentifier (ga4gh:CPB.) does not depend on the order of the members. An allele\nof protein members stays on its protein, where its changes are justified\nonly up to an identity beside them and those whose Alleles then share a\nresidue or an insertion point, or touch, become one Allele; one that is then a single\nchange is that change's Allele, otherwise a CisPhasedBlock.\n\nThe dict's ``type`` says which object was returned.\n\nArgs:\n    var: A g., m., c., n., r. or p. Variant, or a cis allele of any of\n        them. Protein descriptions must describe a sequence: frameshifts,\n        extensions and p.? have no allele. A g. or m. deletion with\n        uncertain breakpoints, g.(?_100)_(200_?)del, is rendered as given,\n        with Range bounds ([min, max], null when unbounded) and an empty\n        literal state; it is not normalised.\n\nReturns:\n    A dict in the VRS 2.0 Allele, CopyNumberCount, CopyNumberChange or\n    CisPhasedBlock schema.\n\nRaises:\n    PositionOutsideSequenceError: If a position lies past the transcript's last base, or an intronic\n        one counts its offset from a base that is not an exon border, or lies past the end of its\n        intron.\n    HGVSError: If the description cannot be resolved against the reference.\n    AmbiguousDescriptionError: If a cis allele has several readings.\n    ValidationError: If a cis allele has no reading. It is raised too where a p. description\n        is on an accession the provider classifies as a transcript or genomic sequence, or a g., m.,\n        c., n. or r. one on a protein.\n    UnsupportedOperationError: If a cis allele cannot be written on the\n        genome as the Alleles it makes, or a member has no Allele.\n        Also if a transcript description is on a transcript placed on no genome."]
    fn to_vrs<'py>(&self, py: Python<'py>, var: &PyVariant) -> PyResult<Bound<'py, PyDict>> {
        let mapper = self.mapper();
        let json_str = mapper
            .to_vrs_variation(&var.inner)
            .map_err(map_hgvs_error)?
            .to_json();
        json_object(py, &json_str)
    }

    #[pyo3(signature = (var))]
    #[doc = "Returns the GA4GH VRS computed identifier of a description: ga4gh:VA.<digest>\nfor an Allele, ga4gh:CN.<digest> for a copy-number edit, ga4gh:CX.<digest>\nfor a duplication with uncertain breakpoints, ga4gh:CPB.<digest> for a\ncis allele.\n\nTwo descriptions of the same change on the same sequence have the same\nidentifier; so do two cis alleles of the same members in either order.\n\nArgs:\n    var: A g., m., c., n., r. or p. Variant or cis allele, as for to_vrs.\n\nRaises:\n    HGVSError: If the description cannot be resolved against the reference."]
    fn vrs_id(&self, _py: Python, var: &PyVariant) -> PyResult<String> {
        let mapper = self.mapper();
        let variation = mapper
            .to_vrs_variation(&var.inner)
            .map_err(map_hgvs_error)?;
        Ok(variation.id().to_string())
    }

    #[pyo3(signature = (allele, accession=None))]
    #[doc = "Returns the Variant a GA4GH VRS 2.0 Allele, CopyNumberCount,\nCopyNumberChange or CisPhasedBlock names.\n\nAn Allele is written in HGVS on its own sequence, trimmed to the change and\nnormalised (3'-shifted): g. for a nucleotide sequence, p. for a protein.\nLiteral, ReferenceLengthExpression and LengthExpression states are read;\na LengthExpression comes back as written, g.<a>_<a+1>insN[n] over an\nempty location and g.<start+1>_<end>delinsN[n] over a non-empty one\n(N[(min_max)] for a range of lengths). Range bounds are accepted for a\ndeletion, which comes back as g.(a_b)_(c_d)del. A\nCopyNumberCount comes back as g.<start+1>_<end>copyN; its ``copies`` must\nbe an exact count, as HGVS has no syntax for a range of counts. A\nCopyNumberChange comes back as g.<start+1>_<end>dup for a gain\n(``copyChange`` gain, low-level gain or high-level gain, or the EFO codes\nEFO:0030070-72) and del for a loss (loss, low-level loss, high-level loss\nor complete genomic loss, or EFO:0030067-69 and EFO:0020073), Range\nbounds as g.(a_b)_(c_d); other terms have no HGVS form. A\nCisPhasedBlock comes back as the cis allele of its members, g.[a;b] (or\np.[a;b]); the members must all lie on one sequence, which may be stated\nonce on the block as the spec allows. Nucleotide members whose locations\nmeet are placed together, every placement of each member's edit within\nits location tried, and the allele is normalised as one; members a\nprotein block names are read one at a time, each placed 3'-most within its\nown location.\n\nThe sequence behind the object's refget accession is named by ``accession``\nwhen given, else looked up through the Refget given at construction; the\ndigest is checked against the sequence either way.\n\nArgs:\n    allele: The Allele, CopyNumberCount, CopyNumberChange or CisPhasedBlock as\n        a dict (as to_vrs returns) or a JSON string.\n    accession: The accession of the sequence, when the provider cannot look\n        it up from the refget accession.\n\nRaises:\n    AmbiguousDescriptionError: If a CisPhasedBlock's members can be placed\n        to make different sequences.\n    HGVSError: If the object is malformed, unsupported, or does not match the\n        sequence."]
    // Public Python API: a constructor-style name on the mapper, kept as is.
    #[allow(clippy::wrong_self_convention)]
    fn from_vrs(
        &self,
        py: Python,
        allele: VrsObject<'_>,
        accession: Option<String>,
    ) -> PyResult<PyVariant> {
        let json: String = match allele {
            VrsObject::Json(s) => s,
            VrsObject::Object(object) => py
                .import("json")?
                .call_method1("dumps", (object,))?
                .extract()?,
        };
        let mapper = self.mapper();
        let inner = mapper
            .from_vrs(&json, accession.as_deref())
            .map_err(map_hgvs_error)?;
        Ok(PyVariant { inner })
    }

    #[pyo3(signature = (spdi))]
    #[doc = "Returns the Variant an SPDI string names.\n\n``accession:position:deletion:insertion`` with an interbase position and the\ndeletion given as bases or as a length. The description is written in HGVS on\nthe accession's own sequence, trimmed to the change and normalised\n(3'-shifted): g. for a nucleotide sequence, p. for a protein.\n\nArgs:\n    spdi: The SPDI string.\n\nRaises:\n    HGVSError: If the string is malformed or the deletion does not match the\n        sequence."]
    // Public Python API: a constructor-style name on the mapper, kept as is.
    #[allow(clippy::wrong_self_convention)]
    fn from_spdi(&self, _py: Python, spdi: &str) -> PyResult<PyVariant> {
        let mapper = self.mapper();
        let inner = mapper.from_spdi(spdi).map_err(map_hgvs_error)?;
        Ok(PyVariant { inner })
    }

    #[pyo3(signature = (var))]
    #[doc = "Normalises a description by shifting it to its 3'-most position.\n\nNormalisation is performed in the coordinate system of the input description.\n\nA cis allele of nucleotide members, c.[a;b], has its members that meet\nwritten as the one change they make, statements as identities, and each\nmember that meets no other normalised as a single description is, in order of\nposition; when one member is left, the result is that plain description.\n\nArgs:\n    var: The Variant object to normalise.\n\nReturns:\n    A new normalised Variant object.\n\nRaises:\n    HGVSError: If normalisation fails at an end of the reference.\n    AmbiguousDescriptionError: If a cis allele has several readings.\n    ValidationError: If a cis allele has no reading, or the description is on an\n        accession the provider classifies as the other kind of sequence (p. on a\n        nucleotide sequence, or a nucleotide description on a protein).\n    UnsupportedOperationError: If a cis allele has readings weaver does not\n        list, members that share bases across an exon junction, a form it\n        would be written in that does not read as it does, or members that\n        all project to the genome but have no reading there.\n        Also if an intronic position is on a transcript placed on no genome."]
    fn normalize_variant(&self, _py: Python, var: &PyVariant) -> PyResult<PyVariant> {
        let mapper = self.mapper();
        let res = mapper
            .normalize_variant(var.inner.clone())
            .map_err(map_hgvs_error)?;
        Ok(PyVariant { inner: res })
    }

    #[pyo3(signature = (var1, var2, searcher))]
    #[doc = "Determines if two descriptions name the same change.\n\nHandles normalisation, projection between coordinate systems (g. vs c.), and gene symbol expansion.\n\nArgs:\n    var1: The first Variant object.\n    var2: The second Variant object.\n    searcher: An object implementing the TranscriptSearch protocol.\n\nReturns:\n    True if the descriptions are equivalent, False otherwise.\n\nRaises:\n    ValidationError: If either description is a p. description on an accession the provider\n        classifies as a transcript or genomic sequence, or a g., m., c., n. or r. one on a protein.\n    PositionOutsideSequenceError: If either description has a position past its transcript's last base,\n        or an intronic position whose offset counts from a base that is not an exon border, or lies\n        past the end of its intron.\n    UnsupportedOperationError: If a description is on a transcript placed on no genome, which\n        equivalence reads on the genome, and no other reading of a gene symbol answers.\n    HGVSError: If projection, normalisation, or data retrieval fails during equivalence checks."]
    fn equivalent(
        &self,
        _py: Python,
        var1: &PyVariant,
        var2: &PyVariant,
        searcher: Py<PyAny>,
    ) -> PyResult<bool> {
        let bridge_searcher = PyTranscriptSearchBridge { searcher };
        let mapper = self.mapper();
        let equiv = ::hgvs_weaver::equivalence::VariantEquivalence::new(&mapper, &bridge_searcher);
        equiv
            .equivalent(&var1.inner, &var2.inner)
            .map_err(map_hgvs_error)
    }

    #[pyo3(signature = (var1, var2, searcher))]
    #[doc = "Determines the equivalence verdict on two descriptions.\n\nArgs:\n    var1: The first Variant object.\n    var2: The second Variant object.\n    searcher: An object implementing the TranscriptSearch protocol.\n\nReturns:\n    The verdict, an EquivalenceLevel enum value.\n\nRaises:\n    ValidationError: If either description is a p. description on an accession the provider\n        classifies as a transcript or genomic sequence, or a g., m., c., n. or r. one on a protein.\n    PositionOutsideSequenceError: If either description has a position past its transcript's last base,\n        or an intronic position whose offset counts from a base that is not an exon border, or lies\n        past the end of its intron.\n    UnsupportedOperationError: If a description is on a transcript placed on no genome, which\n        equivalence reads on the genome, and no other reading of a gene symbol answers.\n    HGVSError: If projection, normalisation, or data retrieval fails during equivalence checks."]
    fn equivalent_level(
        &self,
        _py: Python,
        var1: &PyVariant,
        var2: &PyVariant,
        searcher: Py<PyAny>,
    ) -> PyResult<PyEquivalenceLevel> {
        let bridge_searcher = PyTranscriptSearchBridge { searcher };
        let mapper = self.mapper();
        let equiv = ::hgvs_weaver::equivalence::VariantEquivalence::new(&mapper, &bridge_searcher);
        let res = equiv
            .equivalent_level(&var1.inner, &var2.inner)
            .map_err(map_hgvs_error)?;
        Ok(res.into())
    }

    #[pyo3(signature = (var, unambiguous = false))]
    #[doc = "Writes a description in SPDI string format.\n\nArgs:\n    var: The Variant object to write.\n    unambiguous: If True, expands the description's range to cover the entire ambiguous region of a repeat or homopolymer. Default is False.\n\nReturns:\n    A string representing the description in SPDI format.\n\nRaises:\n    ValidationError: If a p. description is on an accession the provider classifies as a\n        transcript or genomic sequence, or a g., m., c., n. or r. one on a protein.\n    PositionOutsideSequenceError: If a position lies past the transcript's last base, or an intronic\n        one counts its offset from a base that is not an exon border, or lies past the end of its\n        intron.\n    UnsupportedOperationError: If a transcript description is on a transcript placed on no genome.\n    HGVSError: If the description's edit cannot be written in SPDI or sequence data is unavailable."]
    fn to_spdi(&self, _py: Python, var: &PyVariant, unambiguous: bool) -> PyResult<String> {
        let mapper = self.mapper();
        mapper
            .to_spdi(&var.inner, unambiguous)
            .map_err(map_hgvs_error)
    }

    #[pyo3(signature = (var))]
    #[doc = "Writes a description in unambiguous SPDI string format.\n\nThis format is independent of specific shifting conventions (like 3' or 5' shifting)\nby expanding the description's range to cover the entire ambiguous region of a repeat or homopolymer.\n\nArgs:\n    var: The Variant object to write.\n\nReturns:\n    A string representing the description in unambiguous SPDI format.\n\nRaises:\n    ValidationError: If a p. description is on an accession the provider classifies as a\n        transcript or genomic sequence, or a g., m., c., n. or r. one on a protein.\n    PositionOutsideSequenceError: If a position lies past the transcript's last base, or an intronic\n        one counts its offset from a base that is not an exon border, or lies past the end of its\n        intron.\n    UnsupportedOperationError: If a transcript description is on a transcript placed on no genome.\n    HGVSError: If the description's edit cannot be written in SPDI or sequence data is unavailable."]
    fn to_spdi_unambiguous(&self, _py: Python, var: &PyVariant) -> PyResult<String> {
        let mapper = self.mapper();
        mapper.to_spdi(&var.inner, true).map_err(map_hgvs_error)
    }
}

#[pymodule(gil_used = true)]
fn _weaver(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(parse, m)?)?;
    m.add_class::<PyVariant>()?;
    m.add_class::<PyVariantMapper>()?;
    m.add_class::<PyIdentifierType>()?;
    m.add_class::<PyEquivalenceLevel>()?;
    m.add_class::<PyXTreatment>()?;
    m.add_class::<PyAccessionStatus>()?;
    m.add_class::<PyAccessionTag>()?;
    m.add_class::<PyConsistentVariant>()?;
    m.add_class::<PyConsequenceRefusal>()?;
    m.add("HGVSError", m.py().get_type::<HGVSError>())?;
    m.add("ParseError", m.py().get_type::<ParseError>())?;
    m.add(
        "MixedResidueCodesError",
        m.py().get_type::<MixedResidueCodesError>(),
    )?;
    m.add(
        "AmbiguousResidueError",
        m.py().get_type::<AmbiguousResidueError>(),
    )?;
    m.add_class::<PyReferenceUse>()?;
    for (name, class) in [
        ("ValidationError", m.py().get_type::<ValidationError>()),
        (
            "WrongReferenceKindError",
            m.py().get_type::<WrongReferenceKindError>(),
        ),
        ("UnplacedError", m.py().get_type::<UnplacedError>()),
        (
            "PositionPastEndError",
            m.py().get_type::<PositionPastEndError>(),
        ),
        (
            "NotAnExonBorderError",
            m.py().get_type::<NotAnExonBorderError>(),
        ),
        (
            "OffsetPastIntronError",
            m.py().get_type::<OffsetPastIntronError>(),
        ),
        ("CisMemberError", m.py().get_type::<CisMemberError>()),
    ] {
        m.add(name, class)?;
    }
    m.add("DataProviderError", m.py().get_type::<DataProviderError>())?;
    m.add(
        "UnsupportedOperationError",
        m.py().get_type::<UnsupportedOperationError>(),
    )?;
    m.add("CigarError", m.py().get_type::<CigarError>())?;
    m.add(
        "ReferenceMismatchError",
        m.py().get_type::<ReferenceMismatchError>(),
    )?;
    m.add(
        "PositionOutsideSequenceError",
        m.py().get_type::<PositionOutsideSequenceError>(),
    )?;
    m.add(
        "AmbiguousDescriptionError",
        m.py().get_type::<AmbiguousDescriptionError>(),
    )?;
    m.add(
        "NoProteinStatementError",
        m.py().get_type::<NoProteinStatementError>(),
    )?;
    m.add(
        "NoConsequenceTermsError",
        m.py().get_type::<NoConsequenceTermsError>(),
    )?;
    Ok(())
}
