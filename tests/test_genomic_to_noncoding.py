"""g_to_c writes c. on a transcript with a CDS and refuses one without; g_to_n writes n. on either."""

from __future__ import annotations

import typing

import pytest

import weaver

RECORD = "GGCATGAAACTGGCCTAACC"  # c.1 is the fourth base; exon 1 is the first ten bases, exon 2 the last ten
GENOME = "AACCAACCAA" + RECORD[:10] + "GTAAGTTCAG" + RECORD[10:] + "AACCAACCAA"


class Provider:
    """NM_X.1 and NR_X.1, the record with its CDS and without, two exons on NC_X.1 at g.11 to g.20 and g.31 to g.40."""

    def get_transcript(self, ac: str, _ref: str | None) -> dict[str, typing.Any]:
        coding = ac == "NM_X.1"
        return {
            "ac": ac,
            "gene": "TEST",
            "cds_start_index": 3 if coding else None,
            "cds_end_index": 17 if coding else None,
            "strand": 1,
            "reference_accession": "NC_X.1",
            "exons": [
                {
                    "transcript_start": 0,
                    "transcript_end": 10,
                    "reference_start": 10,
                    "reference_end": 19,
                    "alt_strand": 1,
                    "cigar": "10=",
                },
                {
                    "transcript_start": 10,
                    "transcript_end": 20,
                    "reference_start": 30,
                    "reference_end": 39,
                    "alt_strand": 1,
                    "cigar": "10=",
                },
            ],
        }

    def get_seq(self, ac: str, start: int, end: int | None, _kind: str) -> str:
        sequence = GENOME if ac == "NC_X.1" else RECORD
        return sequence[max(start, 0) : end]

    def get_identifier_type(self, identifier: str) -> weaver.IdentifierType:
        if identifier.startswith("NC_"):
            return weaver.IdentifierType.GenomicAccession
        return weaver.IdentifierType.TranscriptAccession


@pytest.fixture
def mapper() -> weaver.VariantMapper:
    return weaver.VariantMapper(Provider())


def test_g_to_c_refuses_a_transcript_with_no_cds_and_names_g_to_n(mapper: weaver.VariantMapper) -> None:
    with pytest.raises(weaver.UnsupportedOperationError, match=r"NR_X\.1 has no CDS.*use g_to_n"):
        mapper.g_to_c(weaver.parse("NC_X.1:g.31del"), "NR_X.1")


def test_g_to_n_writes_a_noncoding_description(mapper: weaver.VariantMapper) -> None:
    projected = mapper.g_to_n(weaver.parse("NC_X.1:g.31del"), "NR_X.1")
    assert (projected.coordinate_type, projected.format()) == ("n", "NR_X.1:n.11del")


def test_g_to_n_numbers_a_coding_transcript_from_its_first_base(mapper: weaver.VariantMapper) -> None:
    assert mapper.g_to_n(weaver.parse("NC_X.1:g.31del"), "NM_X.1").format() == "NM_X.1:n.11del"


def test_g_to_n_projects_a_cis_allele(mapper: weaver.VariantMapper) -> None:
    assert mapper.g_to_n(weaver.parse("NC_X.1:g.[31del;35C>T]"), "NR_X.1").format() == "NR_X.1:n.[11del;15C>T]"


def test_g_to_n_refuses_a_description_that_is_not_genomic(mapper: weaver.VariantMapper) -> None:
    with pytest.raises(ValueError, match="Expected a genomic description"):
        mapper.g_to_n(weaver.parse("NR_X.1:n.11del"), "NR_X.1")
