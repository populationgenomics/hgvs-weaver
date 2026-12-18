"""The binding of consequence terms: Ensembl's spelling as strings, and the refusal as an error that carries it."""

from __future__ import annotations

import ast
import inspect
import pathlib
import pickle
import types
import typing

import pytest

import weaver
from weaver import _weaver

TRANSCRIPT = "ATGAAGGCCTAA"  # Met Lys Ala Ter; c.1 to c.5 in exon 1, c.6 to c.12 in exon 2
INTRON = "GTAAGTCCATTCAGGACCTTTTCTCTACAG"
GENOME = "C" * 10 + TRANSCRIPT[:5] + INTRON + TRANSCRIPT[5:] + "C" * 10


class Provider:
    """NM_T.1, two exons on NC_T.1 at g.11 to g.15 and g.46 to g.52."""

    def get_transcript(self, ac: str, _ref: str | None) -> dict[str, typing.Any]:
        return {
            "ac": ac,
            "gene": "TEST",
            "cds_start_index": 0,
            "cds_end_index": 11,
            "strand": 1,
            "reference_accession": "NC_T.1",
            "exons": [
                {
                    "transcript_start": 0,
                    "transcript_end": 5,
                    "reference_start": 10,
                    "reference_end": 14,
                    "alt_strand": 1,
                    "cigar": "5=",
                },
                {
                    "transcript_start": 5,
                    "transcript_end": 12,
                    "reference_start": 45,
                    "reference_end": 51,
                    "alt_strand": 1,
                    "cigar": "7=",
                },
            ],
        }

    def get_seq(self, ac: str, start: int, end: int | None, _kind: str) -> str:
        sequence = GENOME if ac == "NC_T.1" else TRANSCRIPT
        return sequence[max(start, 0) : end]

    def get_identifier_type(self, identifier: str) -> weaver.IdentifierType:
        if identifier.startswith("NC_"):
            return weaver.IdentifierType.GenomicAccession
        return weaver.IdentifierType.TranscriptAccession


@pytest.fixture
def mapper() -> weaver.VariantMapper:
    return weaver.VariantMapper(Provider())


def test_the_terms_are_ensembls_spellings_most_severe_first(mapper: weaver.VariantMapper) -> None:
    # AAG becomes TAG, in the last three bases of exon 1. By the alphabet the order would be the other.
    terms = mapper.consequence_terms(weaver.parse("NM_T.1:c.4A>T"))

    assert terms == ["stop_gained", "splice_region_variant"]


def test_a_refused_change_carries_its_description_and_the_refusal(mapper: weaver.VariantMapper) -> None:
    with pytest.raises(weaver.NoConsequenceTermsError, match="exon border") as raised:
        mapper.consequence_terms(weaver.parse("NM_T.1:c.5_5+1insT"))

    assert raised.value.description == "NM_T.1:c.5_5+1insT"
    assert raised.value.refusal == weaver.ConsequenceRefusal.AcrossExonBorder


def test_a_cis_allele_is_refused_as_one(mapper: weaver.VariantMapper) -> None:
    with pytest.raises(weaver.NoConsequenceTermsError) as raised:
        mapper.consequence_terms(weaver.parse("NM_T.1:c.[7G>T;8C>T]"))

    assert raised.value.refusal == weaver.ConsequenceRefusal.CisAllele


def test_a_genomic_description_is_a_value_error(mapper: weaver.VariantMapper) -> None:
    with pytest.raises(ValueError, match="coding description"):
        mapper.consequence_terms(weaver.parse("NC_T.1:g.12T>C"))


def test_a_position_before_the_transcripts_first_base_is_a_validation_error(mapper: weaver.VariantMapper) -> None:
    with pytest.raises(weaver.ValidationError, match="negative"):
        mapper.consequence_terms(weaver.parse("NM_T.1:c.-1A>G"))


def test_two_refusals_are_not_equal() -> None:
    assert weaver.ConsequenceRefusal.AcrossExonBorder != weaver.ConsequenceRefusal.CisAllele


@pytest.mark.parametrize("name", ["AcrossExonBorder", "CisAllele"])
def test_a_refusal_survives_pickling_as_itself(name: str) -> None:
    refusal = getattr(weaver.ConsequenceRefusal, name)

    restored = pickle.loads(pickle.dumps(refusal))  # noqa: S301 -- the bytes are our own

    assert repr(restored) == f"ConsequenceRefusal.{name}"


STUB = ast.parse(pathlib.Path(_weaver.__file__).with_name("_weaver.pyi").read_text("utf-8"))


def _declared_class(name: str) -> ast.ClassDef:
    """The class the stub declares as `name`."""
    return next(node for node in STUB.body if isinstance(node, ast.ClassDef) and node.name == name)


def _declared_method(of: str, name: str) -> ast.FunctionDef:
    """The method `name` the stub declares on the class `of`."""
    return next(node for node in _declared_class(of).body if isinstance(node, ast.FunctionDef) and node.name == name)


def test_the_stub_declares_the_refusals_the_module_has() -> None:
    declared = {
        node.target.id
        for node in _declared_class("ConsequenceRefusal").body
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name)
    }

    assert declared == {name for name in vars(weaver.ConsequenceRefusal) if not name.startswith("_")}


@pytest.mark.parametrize(
    ("declared", "at_runtime"),
    [
        (_declared_class("ConsequenceRefusal"), weaver.ConsequenceRefusal),
        (_declared_class("NoConsequenceTermsError"), weaver.NoConsequenceTermsError),
        (_declared_method("VariantMapper", "consequence_terms"), weaver.VariantMapper.consequence_terms),
    ],
    ids=["ConsequenceRefusal", "NoConsequenceTermsError", "consequence_terms"],
)
def test_the_stub_documents_what_the_module_documents(
    declared: ast.ClassDef | ast.FunctionDef,
    at_runtime: object,
) -> None:
    assert ast.get_docstring(declared) == inspect.getdoc(at_runtime)


def test_the_stub_declares_the_parameters_consequence_terms_takes() -> None:
    declared = _declared_method("VariantMapper", "consequence_terms")

    assert [arg.arg for arg in declared.args.args] == list(
        inspect.signature(weaver.VariantMapper.consequence_terms).parameters,
    )


def _spelled(value: object) -> str:
    """The type of `value` as a stub writes it: its class, and for a list the one class of its members."""
    if isinstance(value, list):
        (member,) = {_spelled(item) for item in value}
        return f"list[{member}]"
    return type(value).__name__


def _written(annotation: ast.expr | None) -> str:
    """An annotation as the stub writes it."""
    assert annotation is not None, "the stub declares no annotation there"
    return ast.unparse(annotation)


def test_spelled_writes_a_list_with_the_class_of_its_members() -> None:
    assert _spelled(["a", "b"]) == "list[str]"


def test_spelled_writes_a_value_as_its_class() -> None:
    assert _spelled(weaver.ConsequenceRefusal.CisAllele) == "ConsequenceRefusal"


def _refused(mapper: weaver.VariantMapper) -> weaver.NoConsequenceTermsError:
    """The error of a refused change."""
    with pytest.raises(weaver.NoConsequenceTermsError) as raised:
        mapper.consequence_terms(weaver.parse("NM_T.1:c.5_5+1insT"))
    return raised.value


def test_the_stub_declares_the_properties_a_refused_change_has() -> None:
    declared = {
        node.name
        for node in _declared_class("NoConsequenceTermsError").body
        if isinstance(node, ast.FunctionDef) and [ast.unparse(d) for d in node.decorator_list] == ["property"]
    }

    assert declared == {
        name
        for name, member in vars(weaver.NoConsequenceTermsError).items()
        if isinstance(member, types.GetSetDescriptorType)
    }


def test_the_stub_declares_the_type_of_a_refused_changes_description(mapper: weaver.VariantMapper) -> None:
    declared = _declared_method("NoConsequenceTermsError", "description")

    assert _written(declared.returns) == _spelled(_refused(mapper).description)


def test_the_stub_declares_the_type_of_a_refused_changes_refusal(mapper: weaver.VariantMapper) -> None:
    declared = _declared_method("NoConsequenceTermsError", "refusal")

    assert _written(declared.returns) == _spelled(_refused(mapper).refusal)


def test_the_stub_declares_the_type_consequence_terms_returns(mapper: weaver.VariantMapper) -> None:
    declared = _declared_method("VariantMapper", "consequence_terms")

    assert _written(declared.returns) == _spelled(mapper.consequence_terms(weaver.parse("NM_T.1:c.4A>T")))


def test_the_stub_declares_the_type_consequence_terms_takes() -> None:
    declared = _declared_method("VariantMapper", "consequence_terms")

    assert _written(declared.args.args[1].annotation) == _spelled(weaver.parse("NM_T.1:c.4A>T"))
