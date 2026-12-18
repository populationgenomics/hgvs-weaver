"""The consequence evaluation: reading Ensembl's answer for a transcript, asking in batches, and the report."""

from __future__ import annotations

import http.server
import json
import pathlib
import threading
from collections.abc import Iterator

import pytest

from weaver.cli import consequences


def annotation(*consequences_on: tuple[str, list[str]]) -> dict[str, object]:
    return {
        "input": "NC_TEST.1:g.100A>G",
        "transcript_consequences": [
            {"transcript_id": transcript, "consequence_terms": terms} for transcript, terms in consequences_on
        ],
    }


def test_ensembls_terms_on_the_transcript_are_read_most_severe_first() -> None:
    answer = consequences.ensembl_answer(
        annotation(("NM_TEST.2", ["intron_variant", "splice_region_variant"]), ("NM_OTHER.1", ["missense_variant"])),
        "NM_TEST.2",
    )

    assert answer.terms == ("splice_region_variant", "intron_variant")


def test_terms_on_another_version_of_the_transcript_are_not_read() -> None:
    answer = consequences.ensembl_answer(annotation(("NM_TEST.3", ["missense_variant"])), "NM_TEST.2")

    assert (answer.terms, answer.without) == ((), "other version")


def test_an_annotation_that_does_not_name_the_transcript_says_so() -> None:
    answer = consequences.ensembl_answer(annotation(("NM_OTHER.1", ["missense_variant"])), "NM_TEST.2")

    assert (answer.terms, answer.without) == ((), "transcript not annotated")


def test_a_term_outside_ensembls_table_is_an_error() -> None:
    with pytest.raises(ValueError, match="made_up_variant"):
        consequences.ensembl_answer(annotation(("NM_TEST.2", ["made_up_variant"])), "NM_TEST.2")


class _Vep(http.server.BaseHTTPRequestHandler):
    """Annotates every notation as a missense on NM_TEST.1, and refuses a batch holding one that starts with BAD.

    A batch holding a notation that starts with BUSY is answered 429 the first time it is asked.
    """

    requests: list[list[str]]

    def do_POST(self) -> None:
        notations = json.loads(self.rfile.read(int(self.headers["Content-Length"])))["hgvs_notations"]
        self.requests.append(notations)
        unread = [notation for notation in notations if notation.startswith("BAD")]
        if any(notation.startswith("BUSY") for notation in notations) and self.requests.count(notations) == 1:
            self.send_response(429)
            self.send_header("Retry-After", "0")
            self.send_header("Content-Length", "0")
            self.end_headers()
            return
        if unread:
            status, body = 400, {"error": f"Unable to parse HGVS notation '{unread[0]}'"}
        else:
            status, body = (
                200,
                [
                    {
                        "input": notation,
                        "transcript_consequences": [
                            {"transcript_id": "NM_TEST.1", "consequence_terms": ["missense_variant"]},
                        ],
                    }
                    for notation in notations
                ],
            )
        payload = json.dumps(body).encode()
        self.send_response(status)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(payload)))
        self.end_headers()
        self.wfile.write(payload)

    def log_message(self, format: str, *args: object) -> None:  # noqa: A002 -- the base class's signature
        pass


@pytest.fixture
def vep() -> Iterator[tuple[str, list[list[str]]]]:
    """A VEP server on loopback: its address, and the batches it has been asked."""
    requests: list[list[str]] = []
    handler = type("Handler", (_Vep,), {"requests": requests})
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    thread = threading.Thread(target=server.serve_forever, kwargs={"poll_interval": 0.01}, daemon=True)
    thread.start()
    try:
        yield f"http://127.0.0.1:{server.server_port}", requests
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=10)


def test_a_notation_ensembl_cannot_read_is_its_own_refusal(
    tmp_path: pathlib.Path,
    vep: tuple[str, list[list[str]]],
) -> None:
    base, _ = vep
    oracle = consequences.Oracle(tmp_path, base=base, pause=0)

    annotations, refused = consequences.fetch(oracle, ["NC_T.1:g.1A>G", "BAD:g.2A>G", "NC_T.1:g.3A>G"], threads=1)

    assert sorted(annotations) == ["NC_T.1:g.1A>G", "NC_T.1:g.3A>G"]
    assert list(refused) == ["BAD:g.2A>G"]
    assert "Unable to parse" in refused["BAD:g.2A>G"]


def test_an_answer_kept_on_disk_is_not_asked_for_again(
    tmp_path: pathlib.Path,
    vep: tuple[str, list[list[str]]],
) -> None:
    base, requests = vep
    notations = ["NC_T.1:g.1A>G", "NC_T.1:g.3A>G"]
    consequences.fetch(consequences.Oracle(tmp_path, base=base, pause=0), notations, threads=1)
    assert len(requests) == 1, "the first fetch asks once"

    annotations, _ = consequences.fetch(consequences.Oracle(tmp_path, base=base, pause=0), notations, threads=1)

    assert len(requests) == 1
    assert sorted(annotations) == notations


def test_a_notation_added_to_those_kept_is_asked_alone(
    tmp_path: pathlib.Path,
    vep: tuple[str, list[list[str]]],
) -> None:
    base, requests = vep
    consequences.fetch(consequences.Oracle(tmp_path, base=base, pause=0), ["NC_T.1:g.3A>G", "NC_T.1:g.5A>G"], threads=1)

    annotations, _ = consequences.fetch(
        consequences.Oracle(tmp_path, base=base, pause=0),
        ["NC_T.1:g.1A>G", "NC_T.1:g.3A>G", "NC_T.1:g.5A>G"],
        threads=1,
    )

    assert requests[1:] == [["NC_T.1:g.1A>G"]]
    assert sorted(annotations) == ["NC_T.1:g.1A>G", "NC_T.1:g.3A>G", "NC_T.1:g.5A>G"]


def test_a_request_the_server_holds_back_is_asked_again(
    tmp_path: pathlib.Path,
    vep: tuple[str, list[list[str]]],
) -> None:
    base, requests = vep

    annotations, _ = consequences.fetch(consequences.Oracle(tmp_path, base=base, pause=0), ["BUSY:g.1A>G"], threads=1)

    assert requests == [["BUSY:g.1A>G"], ["BUSY:g.1A>G"]]
    assert list(annotations) == ["BUSY:g.1A>G"]


def row(description: str, ours: tuple[str, ...], theirs: tuple[str, ...], without: str = "") -> consequences.Row:
    return consequences.Row(
        description,
        consequences.Answer(ours, without),
        consequences.Answer(theirs),
    )


def test_the_report_counts_substitutions_apart_from_insertions_and_deletions(
    capsys: pytest.CaptureFixture[str],
) -> None:
    consequences.report(
        [
            row("NM_T.1:c.4G>A", ("missense_variant",), ("missense_variant",)),
            row("NM_T.1:c.5C>T", ("synonymous_variant",), ("missense_variant",)),
            row("NM_T.1:c.7del", ("frameshift_variant",), ("frameshift_variant",)),
        ],
    )

    out = capsys.readouterr().out
    assert "substitution: 2 compared, 2 answered by weaver\n        1   50.000%  the same set of terms" in out
    assert "insertion or deletion: 1 compared, 1 answered by weaver\n        1  100.000%  the same set of terms" in out


def test_the_report_counts_a_refusal_by_its_reason(capsys: pytest.CaptureFixture[str]) -> None:
    refused = row("NM_T.1:c.4_5+1del", (), ("splice_donor_variant", "coding_sequence_variant"), "AcrossExonBorder")
    answered = row("NM_T.1:c.7del", ("frameshift_variant",), ("frameshift_variant",))

    consequences.report([refused, answered])

    out = capsys.readouterr().out
    assert "1   50.000%  AcrossExonBorder" in out
    assert "insertion or deletion: 2 compared, 1 answered by weaver" in out


def test_a_difference_with_no_known_cause_is_named_by_its_terms() -> None:
    kind = consequences.difference(row("NM_T.1:c.5C>T", ("synonymous_variant",), ("missense_variant",)))

    assert kind == "weaver synonymous_variant / Ensembl missense_variant"


def test_a_difference_with_two_causes_names_both() -> None:
    kind = consequences.difference(
        row(
            "NM_T.1:c.170dup",
            ("stop_gained", "frameshift_variant", "splice_region_variant"),
            ("frameshift_variant",),
        ),
    )

    assert kind == (
        "frameshift whose first changed residue is a stop: weaver adds stop_gained; "
        "duplication: Ensembl reads the copy before its range on the genome"
    )


def test_a_start_codon_difference_is_named_for_weavers_choice() -> None:
    kind = consequences.difference(row("NM_T.1:c.2del", ("start_lost",), ("frameshift_variant", "start_lost")))

    assert kind == "start codon: weaver states start_lost alone"


def test_a_delins_difference_in_the_terms_of_place_is_named_for_ensembls_reading() -> None:
    kind = consequences.difference(
        row(
            "NM_T.1:c.4_5delinsTTTT",
            ("frameshift_variant", "splice_region_variant"),
            ("splice_donor_variant", "frameshift_variant", "intron_variant"),
        ),
    )

    assert kind == "delins: Ensembl compares it with the reference base by base, and reads added bases past its range"
