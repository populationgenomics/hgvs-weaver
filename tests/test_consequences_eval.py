"""The consequence evaluation: reading Ensembl's answer for a transcript, asking in batches, and the report."""

from __future__ import annotations

import dataclasses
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

    A batch holding a notation that starts with BUSY is answered 429 the first time it is asked, and one holding a
    notation that starts with UPGRADE moves the server to its next release. Asked which release it is, it reports
    the last number of `releases`.
    """

    requests: list[list[str]]
    releases: list[int]

    def do_GET(self) -> None:
        reported = {"/info/software": {"release": self.releases[-1]}, "/info/data": {"releases": self.releases[-1:]}}
        payload = json.dumps(reported[self.path]).encode()
        self.send_response(200)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(payload)))
        self.end_headers()
        self.wfile.write(payload)

    def do_POST(self) -> None:
        notations = json.loads(self.rfile.read(int(self.headers["Content-Length"])))["hgvs_notations"]
        self.requests.append(notations)
        unread = [notation for notation in notations if notation.startswith("BAD")]
        if any(notation.startswith("UPGRADE") for notation in notations):
            self.releases.append(self.releases[-1] + 1)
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


@dataclasses.dataclass(frozen=True)
class Server:
    """A VEP server on loopback: its address, the batches it has been asked, and the releases it has been."""

    base: str
    requests: list[list[str]]
    releases: list[int]


@pytest.fixture
def vep() -> Iterator[Server]:
    """A VEP server on loopback, at release 116 until a test appends another."""
    requests: list[list[str]] = []
    releases = [116]
    handler = type("Handler", (_Vep,), {"requests": requests, "releases": releases})
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    thread = threading.Thread(target=server.serve_forever, kwargs={"poll_interval": 0.01}, daemon=True)
    thread.start()
    try:
        yield Server(f"http://127.0.0.1:{server.server_port}", requests, releases)
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=10)


def test_a_notation_ensembl_cannot_read_is_its_own_refusal(
    tmp_path: pathlib.Path,
    vep: Server,
) -> None:
    oracle = consequences.Oracle(tmp_path, base=vep.base, pause=0)

    annotations, refused = consequences.fetch(oracle, ["NC_T.1:g.1A>G", "BAD:g.2A>G", "NC_T.1:g.3A>G"], threads=1)

    assert sorted(annotations) == ["NC_T.1:g.1A>G", "NC_T.1:g.3A>G"]
    assert list(refused) == ["BAD:g.2A>G"]
    assert "Unable to parse" in refused["BAD:g.2A>G"]


def test_an_answer_kept_on_disk_is_not_asked_for_again(
    tmp_path: pathlib.Path,
    vep: Server,
) -> None:
    notations = ["NC_T.1:g.1A>G", "NC_T.1:g.3A>G"]
    consequences.fetch(consequences.Oracle(tmp_path, base=vep.base, pause=0), notations, threads=1)
    assert len(vep.requests) == 1, "the first fetch asks once"

    annotations, _ = consequences.fetch(consequences.Oracle(tmp_path, base=vep.base, pause=0), notations, threads=1)

    assert len(vep.requests) == 1
    assert sorted(annotations) == notations


def test_answers_kept_for_another_release_of_the_server_are_not_read_as_this_releases(
    tmp_path: pathlib.Path,
    vep: Server,
) -> None:
    notations = ["NC_T.1:g.1A>G"]
    consequences.fetch(consequences.Oracle(tmp_path, base=vep.base, pause=0), notations, threads=1)
    vep.releases.append(117)

    with pytest.raises(RuntimeError, match=r"'release': '116'.*'release': '117'"):
        consequences.fetch(consequences.Oracle(tmp_path, base=vep.base, pause=0), notations, threads=1)

    assert vep.requests == [notations]


def test_answers_kept_for_other_options_of_the_request_are_not_read_as_these(
    tmp_path: pathlib.Path,
    vep: Server,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    notations = ["NC_T.1:g.1A>G"]
    consequences.fetch(consequences.Oracle(tmp_path, base=vep.base, pause=0), notations, threads=1)
    monkeypatch.setattr(consequences, "VEP_OPTIONS", "merged=1")

    with pytest.raises(RuntimeError, match="'options': 'merged=1'"):
        consequences.fetch(consequences.Oracle(tmp_path, base=vep.base, pause=0), notations, threads=1)


def test_a_server_that_changes_release_while_it_is_asked_is_an_error(
    tmp_path: pathlib.Path,
    vep: Server,
) -> None:
    oracle = consequences.Oracle(tmp_path, base=vep.base, pause=0)

    with pytest.raises(RuntimeError, match="from release 116 to 117 while it was asked"):
        consequences.fetch(oracle, ["UPGRADE:g.1A>G"], threads=1)


def test_the_answers_kept_are_read_without_asking_the_server(
    tmp_path: pathlib.Path,
    vep: Server,
) -> None:
    notations = ["NC_T.1:g.1A>G", "NC_T.1:g.3A>G"]
    consequences.fetch(consequences.Oracle(tmp_path, base=vep.base, pause=0), notations, threads=1)
    vep.releases.append(117)
    kept = consequences.Oracle(tmp_path, asks=False, base="http://127.0.0.1:1", pause=0)

    annotations, _ = consequences.fetch(kept, notations, threads=1)

    assert kept.release == "116"
    assert sorted(annotations) == notations


def test_a_notation_the_kept_answers_leave_out_is_an_error(
    tmp_path: pathlib.Path,
    vep: Server,
) -> None:
    consequences.fetch(consequences.Oracle(tmp_path, base=vep.base, pause=0), ["NC_T.1:g.1A>G"], threads=1)
    kept = consequences.Oracle(tmp_path, asks=False, base=vep.base, pause=0)

    with pytest.raises(RuntimeError, match=r"1 of 2 genomic descriptions have no answer kept .* NC_T\.1:g\.3A>G"):
        consequences.fetch(kept, ["NC_T.1:g.1A>G", "NC_T.1:g.3A>G"], threads=1)

    assert len(vep.requests) == 1


def test_a_directory_that_keeps_no_answers_is_an_error_when_the_server_is_not_asked(tmp_path: pathlib.Path) -> None:
    with pytest.raises(FileNotFoundError, match="no answers"):
        consequences.Oracle(tmp_path, asks=False)


def test_a_notation_added_to_those_kept_is_asked_alone(
    tmp_path: pathlib.Path,
    vep: Server,
) -> None:
    oracle = consequences.Oracle(tmp_path, base=vep.base, pause=0)
    consequences.fetch(oracle, ["NC_T.1:g.3A>G", "NC_T.1:g.5A>G"], threads=1)

    annotations, _ = consequences.fetch(
        consequences.Oracle(tmp_path, base=vep.base, pause=0),
        ["NC_T.1:g.1A>G", "NC_T.1:g.3A>G", "NC_T.1:g.5A>G"],
        threads=1,
    )

    assert vep.requests[1:] == [["NC_T.1:g.1A>G"]]
    assert sorted(annotations) == ["NC_T.1:g.1A>G", "NC_T.1:g.3A>G", "NC_T.1:g.5A>G"]


def test_a_request_the_server_holds_back_is_asked_again(
    tmp_path: pathlib.Path,
    vep: Server,
) -> None:
    oracle = consequences.Oracle(tmp_path, base=vep.base, pause=0)

    annotations, _ = consequences.fetch(oracle, ["BUSY:g.1A>G"], threads=1)

    assert vep.requests == [["BUSY:g.1A>G"], ["BUSY:g.1A>G"]]
    assert list(annotations) == ["BUSY:g.1A>G"]


def row(description: str, ours: tuple[str, ...], theirs: tuple[str, ...], without: str = "") -> consequences.Row:
    return consequences.Row(
        description,
        consequences.Answer(ours, without),
        consequences.Answer(theirs),
    )


def reading(written: str, protein: str) -> consequences.Reading:
    return consequences.Reading(written, protein)


def test_the_report_counts_substitutions_apart_from_insertions_and_deletions(
    capsys: pytest.CaptureFixture[str],
) -> None:
    consequences.report(
        [
            row("NM_T.1:c.4G>A", ("missense_variant",), ("missense_variant",)),
            row("NM_T.1:c.5C>T", ("synonymous_variant",), ("missense_variant",)),
            row("NM_T.1:c.7del", ("frameshift_variant",), ("frameshift_variant",)),
        ],
        {"NM_T.1:c.5C>T": reading("NM_T.1:c.5C>T", "NP_T.1:p.(Ala2=)")},
    )

    out = capsys.readouterr().out
    assert "substitution: 2 compared, 2 answered by weaver\n        1   50.000%  the same set of terms" in out
    assert "insertion or deletion: 1 compared, 1 answered by weaver\n        1  100.000%  the same set of terms" in out


def test_the_report_counts_a_refusal_by_its_reason(capsys: pytest.CaptureFixture[str]) -> None:
    refused = row("NM_T.1:c.4_5+1del", (), ("splice_donor_variant", "coding_sequence_variant"), "AcrossExonBorder")
    answered = row("NM_T.1:c.7del", ("frameshift_variant",), ("frameshift_variant",))

    consequences.report([refused, answered], {})

    out = capsys.readouterr().out
    assert "1   50.000%  AcrossExonBorder" in out
    assert "insertion or deletion: 2 compared, 1 answered by weaver" in out


def test_the_report_counts_the_differences_of_no_established_kind_apart(capsys: pytest.CaptureFixture[str]) -> None:
    by_choice = row("NM_T.1:c.7del", ("stop_gained", "frameshift_variant"), ("frameshift_variant",))
    unexplained = row("NM_T.1:c.9del", ("frameshift_variant",), ("frameshift_variant", "splice_region_variant"))

    consequences.report(
        [by_choice, unexplained],
        {
            "NM_T.1:c.7del": reading("NM_T.1:c.7del", "NP_T.1:p.(Tyr3Ter)"),
            "NM_T.1:c.9del": reading("NM_T.1:c.9del", "NP_T.1:p.(Tyr3LeufsTer4)"),
        },
    )

    assert "differences in the set of terms: 2, of which 1 of a kind established" in capsys.readouterr().out


def test_a_difference_with_no_established_cause_is_other_and_named_by_its_terms() -> None:
    kind = consequences.difference(
        row("NM_T.1:c.5C>T", ("synonymous_variant",), ("missense_variant",)),
        reading("NM_T.1:c.5C>T", "NP_T.1:p.(Ala2=)"),
    )

    assert kind == "other: weaver synonymous_variant / Ensembl missense_variant"


@pytest.mark.parametrize("protein", ["NP_T.1:p.(Tyr3Ter)", "NP_T.1:p.(Tyr3delinsTrpValTer)"])
def test_a_stop_gained_beside_a_frameshift_is_named_for_the_stop_the_protein_consequence_ends_in(protein: str) -> None:
    kind = consequences.difference(
        row("NM_T.1:c.7_8insGGGTAA", ("stop_gained", "frameshift_variant"), ("frameshift_variant",)),
        reading("NM_T.1:c.7_8insGGGTAA", protein),
    )

    assert kind == "frameshift that makes a stop with the bases it changes: weaver adds stop_gained"


def test_an_in_frame_term_beside_a_stop_gained_is_named_for_ensembls_stop_gained_alone() -> None:
    kind = consequences.difference(
        row("NM_T.1:c.7_12del", ("stop_gained", "inframe_deletion"), ("stop_gained",)),
        reading("NM_T.1:c.7_12del", "NP_T.1:p.(Tyr3_Gly5delinsTer)"),
    )

    assert kind == "in-frame change that makes a stop: Ensembl states stop_gained alone"


def test_an_insertion_in_frame_that_ensembl_calls_protein_altering_is_named_for_the_changed_residue() -> None:
    kind = consequences.difference(
        row("NM_T.1:c.5_6insTGA", ("inframe_insertion",), ("protein_altering_variant",)),
        reading("NM_T.1:c.5_6insTGA", "NP_T.1:p.(Lys2delinsAsnGlu)"),
    )

    assert kind == (
        "in-frame insertion that changes the residue it is written in: Ensembl states protein_altering_variant"
    )


def test_a_stop_gained_the_protein_consequence_does_not_show_is_other() -> None:
    kind = consequences.difference(
        row("NM_T.1:c.7del", ("stop_gained", "frameshift_variant"), ("frameshift_variant",)),
        reading("NM_T.1:c.7del", "NP_T.1:p.(Tyr3LeufsTer4)"),
    )

    assert kind == "other: weaver stop_gained / Ensembl -"


def test_a_difference_with_two_causes_names_both() -> None:
    kind = consequences.difference(
        row(
            "NM_T.1:c.170dup",
            ("stop_gained", "frameshift_variant", "splice_region_variant"),
            ("frameshift_variant",),
        ),
        reading("NM_T.1:c.170dup", "NP_T.1:p.(Glu58Ter)"),
    )

    assert kind == (
        "frameshift that makes a stop with the bases it changes: weaver adds stop_gained; "
        "other: weaver splice_region_variant / Ensembl -"
    )


def test_a_delins_difference_in_the_terms_of_place_is_other() -> None:
    kind = consequences.difference(
        row(
            "NM_T.1:c.4_5delinsTTTT",
            ("frameshift_variant", "splice_region_variant"),
            ("splice_donor_variant", "frameshift_variant", "intron_variant"),
        ),
        reading("NM_T.1:c.4_5delinsTTTT", "NP_T.1:p.(Lys2PhefsTer9)"),
    )

    assert kind == "other: weaver splice_region_variant / Ensembl intron_variant+splice_donor_variant"
