"""The consequence evaluation: weaver's consequence terms on ClinVar's descriptions against Ensembl VEP's.

Each description is projected to the genome as written, the genomic descriptions are put to Ensembl's public VEP
server over its RefSeq transcripts, and weaver's terms on the description's own transcript are compared with the
terms Ensembl states on that transcript at the same version. Over the store and genome the gate builds:

    uv run --group gate python -m weaver.cli.consequences --store data/gate/store --genome data/gate/genome \\
        --variants data/clinvar_variants_100k.tsv --oracle data/consequence-oracle --report consequences.tsv

Ensembl's answers are kept under --oracle as the server gave them, one file a request, so a rerun asks only what is
not there. The projection and the comparison run every time; the comparison prints the agreement, what weaver refuses,
and each kind of difference with its count and an example. With --every-transcript the comparison is also made on
every transcript Ensembl annotates, each genomic description projected onto it.
"""

from __future__ import annotations

import argparse
import collections
import concurrent.futures
import csv
import dataclasses
import hashlib
import json
import pathlib
import re
import sys
import threading
import time
import urllib.error
import urllib.request
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from typing import TypeVar

import tqdm
from weaver_data_provider import genome as wd_genome
from weaver_data_provider import provider as wd_provider
from weaver_data_provider import store as wd_store

import weaver

ENSEMBL = "https://rest.ensembl.org"
VEP_OPTIONS = "refseq=1&transcript_version=1"
BATCH = 200
# The server allows fifteen requests a second; this stays well under it.
MIN_SECONDS_BETWEEN_REQUESTS = 0.25
ATTEMPTS = 5
HEADERS = {"Content-Type": "application/json", "Accept": "application/json", "User-Agent": "consequence-evaluation"}

# Ensembl's terms for a transcript, most severe first, from its table of calculated consequences.
SEVERITY = (
    "transcript_ablation",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "stop_gained",
    "frameshift_variant",
    "stop_lost",
    "start_lost",
    "transcript_amplification",
    "feature_elongation",
    "feature_truncation",
    "inframe_insertion",
    "inframe_deletion",
    "missense_variant",
    "protein_altering_variant",
    "splice_donor_5th_base_variant",
    "splice_region_variant",
    "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant",
    "incomplete_terminal_codon_variant",
    "start_retained_variant",
    "stop_retained_variant",
    "synonymous_variant",
    "coding_sequence_variant",
    "mature_miRNA_variant",
    "5_prime_UTR_variant",
    "3_prime_UTR_variant",
    "non_coding_transcript_exon_variant",
    "intron_variant",
    "NMD_transcript_variant",
    "non_coding_transcript_variant",
    "coding_transcript_variant",
    "upstream_gene_variant",
    "downstream_gene_variant",
)
_RANK = {term: rank for rank, term in enumerate(SEVERITY)}

_SUBSTITUTION = re.compile(r"[ACGT]>[ACGT]$")
_S = TypeVar("_S")
_T = TypeVar("_T")


@dataclasses.dataclass(frozen=True)
class Answer:
    """What one side says of a description on a transcript: its terms, most severe first, or why it gives none."""

    terms: tuple[str, ...] = ()
    without: str = ""

    @property
    def most_severe(self) -> str:
        return self.terms[0] if self.terms else ""


@dataclasses.dataclass(frozen=True)
class Row:
    """One description, with both answers on its transcript."""

    description: str
    weaver: Answer
    ensembl: Answer

    @property
    def edit(self) -> str:
        """`substitution` for one base written as another, `insertion or deletion` for any other edit."""
        return "substitution" if _SUBSTITUTION.search(self.description) else "insertion or deletion"


@dataclasses.dataclass(frozen=True)
class _Worker:
    """What one worker process holds: the provider over the store, and the mapper over it."""

    provider: wd_provider.BundleProvider
    mapper: weaver.VariantMapper


# The pool's initializer sets this once per worker process, as the validation's does.
_worker: _Worker | None = None


def init_worker(store: str, genome: str) -> None:
    """This worker process's provider and mapper over a weaver-data-provider store and genome."""
    global _worker
    provider = wd_provider.BundleProvider(wd_store.BundleStore(store), wd_genome.Genome(genome))
    _worker = _Worker(provider, weaver.VariantMapper(provider))


def _held() -> _Worker:
    if _worker is None:
        raise RuntimeError("this runs in a pool whose initializer is init_worker")
    return _worker


def _on_genome(description: str) -> tuple[str, str]:
    """The description projected to the genome as written, or blank and the error's class."""
    mapper = _held().mapper
    try:
        variant = weaver.parse(description)
        projected = mapper.c_to_g(variant) if variant.coordinate_type == "c" else mapper.n_to_g(variant)
    except (weaver.HGVSError, ValueError) as e:
        return "", type(e).__name__
    return projected.format(), ""


def _terms(mapper: weaver.VariantMapper, variant: weaver.Variant) -> Answer:
    """weaver's terms for a description, or the refusal or the class of error it raises instead."""
    try:
        return Answer(tuple(mapper.consequence_terms(variant)))
    except weaver.NoConsequenceTermsError as e:
        return Answer(without=repr(e.refusal).rpartition(".")[2])
    except (weaver.HGVSError, ValueError) as e:
        return Answer(without=type(e).__name__)


def weaver_answer(description: str) -> Answer:
    """weaver's answer for a description on its own transcript."""
    try:
        variant = weaver.parse(description)
    except weaver.HGVSError as e:
        return Answer(without=type(e).__name__)
    return _terms(_held().mapper, variant)


NOT_HELD = "not in the store"


def weaver_answers_on(asked: tuple[str, tuple[str, ...]]) -> list[Answer]:
    """weaver's answer for a genomic description projected onto each of the transcripts named beside it.

    A transcript the store does not hold at that version answers `NOT_HELD`; a projection that fails, the class of
    its error after "projection: ".
    """
    worker = _held()
    genomic, transcripts = asked
    variant = weaver.parse(genomic)
    answers = []
    for transcript in transcripts:
        try:
            worker.provider.get_transcript(transcript, None)
        except weaver.DataProviderError:
            answers.append(Answer(without=NOT_HELD))
            continue
        try:
            answers.append(_terms(worker.mapper, worker.mapper.g_to_c(variant, transcript)))
        except (weaver.HGVSError, ValueError) as e:
            answers.append(Answer(without=f"projection: {type(e).__name__}"))
    return answers


def _in_pool(
    work: Callable[[_S], _T],
    descriptions: Sequence[_S],
    store: pathlib.Path,
    genome: pathlib.Path,
    workers: int,
) -> Iterator[_T]:
    """`work` of each description, in order, over a pool of worker processes that each hold a mapper."""
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=workers,
        initializer=init_worker,
        initargs=(str(store), str(genome)),
    ) as pool:
        yield from tqdm.tqdm(pool.map(work, descriptions, chunksize=200), total=len(descriptions))


def project(
    descriptions: Sequence[str],
    *,
    store: pathlib.Path,
    genome: pathlib.Path,
    workers: int,
) -> dict[str, tuple[str, str]]:
    """Each description's genomic form as written, or blank and the class of error projecting it raised."""
    return dict(zip(descriptions, _in_pool(_on_genome, descriptions, store, genome, workers), strict=True))


def _write(path: pathlib.Path, kept: Mapping[str, object]) -> None:
    """Writes `kept` at `path` whole or not at all, so an interrupted run leaves no file to be read back cut short."""
    part = path.with_name(path.name + ".part")
    part.write_text(json.dumps(kept, sort_keys=True) + "\n")
    part.replace(path)


def _annotations(body: bytes) -> dict[str, Mapping[str, object]]:
    """The annotations of a VEP answer, each by the notation it was asked for.

    Raises:
        ValueError: If the answer is not a list of annotations that each name their input.
    """
    answered = json.loads(body)
    if not isinstance(answered, list) or not all(isinstance(a, dict) and "input" in a for a in answered):
        raise ValueError(f"Ensembl answered with something other than a list of annotations: {body[:200]!r}")
    return {annotation["input"]: annotation for annotation in answered}


Answers = tuple[dict[str, Mapping[str, object]], dict[str, str]]


class Oracle:
    """Ensembl's VEP server, asked in batches, with every answer kept on disk as it came.

    Each request's answer is one file, named for the notations asked: their annotations, or for one notation the
    server cannot read, its refusal.
    """

    def __init__(
        self,
        directory: pathlib.Path,
        *,
        base: str = ENSEMBL,
        pause: float = MIN_SECONDS_BETWEEN_REQUESTS,
    ) -> None:
        self.directory = directory
        self.base = base
        self.pause = pause
        self._pace = threading.Lock()
        self._next_request = 0.0
        directory.mkdir(parents=True, exist_ok=True)

    def _request(self, request: urllib.request.Request) -> tuple[int, bytes]:
        """The status and body of one paced request; one that fails is asked again, `ATTEMPTS` times in all.

        A 429 or 5xx holds every thread's next request back by the server's Retry-After; a request that does not
        connect or times out waits as long as a 5xx without one.

        Raises:
            RuntimeError: If the last attempt fails too.
        """
        for attempt in range(ATTEMPTS):
            with self._pace:
                wait = self._next_request - time.monotonic()
                if wait > 0:
                    time.sleep(wait)
                self._next_request = time.monotonic() + self.pause
            hold = 2.0**attempt
            try:
                with urllib.request.urlopen(request, timeout=600) as response:  # noqa: S310
                    return response.status, response.read()
            except urllib.error.HTTPError as e:
                if e.code == 400:
                    return e.code, e.read()
                if e.code != 429 and e.code < 500:
                    raise
                failure = str(e.code)
                if (e.headers.get("Retry-After") or "").strip().isdigit():
                    hold = float(e.headers["Retry-After"])
            except (urllib.error.URLError, TimeoutError) as e:
                failure = str(e)
            print(f"{request.full_url}: {failure}; holding requests for {hold:.0f}s", file=sys.stderr)
            with self._pace:
                self._next_request = max(self._next_request, time.monotonic() + hold)
        raise RuntimeError(f"{request.full_url}: failed {ATTEMPTS} times; stopping")

    def release(self) -> dict[str, object]:
        """The software and data releases the server reports, kept beside its answers."""
        path = self.directory / "release.json"
        if not path.exists():
            reported = {}
            for name in ("software", "data"):
                _, body = self._request(urllib.request.Request(f"{self.base}/info/{name}", headers=HEADERS))  # noqa: S310
                reported[name] = json.loads(body)
            _write(path, reported)
        return json.loads(path.read_text())

    def kept(self) -> tuple[Answers, set[str]]:
        """Every answer on disk, and every notation they answer or leave without an annotation."""
        annotations: dict[str, Mapping[str, object]] = {}
        refused: dict[str, str] = {}
        asked: set[str] = set()
        for path in self.directory.glob("*.json"):
            if path.name == "release.json":
                continue
            kept = json.loads(path.read_text())
            asked.update(kept["notations"])
            if "refused" in kept:
                refused[kept["notations"][0]] = kept["refused"]
            for annotation in kept.get("answers", ()):
                annotations[annotation["input"]] = annotation
        return (annotations, refused), asked

    def ask(self, notations: Sequence[str]) -> Answers:
        """Puts `notations` to the server, keeps what it answers, and returns it.

        A batch the server refuses with a 400 holds a description it cannot read, so the batch is halved and each
        half asked, down to the one description, whose refusal is kept as its answer.
        """
        request = urllib.request.Request(  # noqa: S310
            f"{self.base}/vep/human/hgvs?{VEP_OPTIONS}",
            data=json.dumps({"hgvs_notations": list(notations)}).encode(),
            headers=HEADERS,
            method="POST",
        )
        status, body = self._request(request)
        if status == 400 and len(notations) > 1:
            half = len(notations) // 2
            (first, refused), (second, also) = self.ask(notations[:half]), self.ask(notations[half:])
            return first | second, refused | also
        digest = hashlib.sha256("\n".join(notations).encode()).hexdigest()[:24]
        path = self.directory / f"{digest}.json"
        if status == 400:
            refusal = body.decode(errors="replace")
            _write(path, {"notations": list(notations), "refused": refusal})
            return {}, {notations[0]: refusal}
        annotations = _annotations(body)
        _write(path, {"notations": list(notations), "answers": list(annotations.values())})
        return annotations, {}


def fetch(oracle: Oracle, notations: Iterable[str], *, threads: int = 3) -> Answers:
    """Ensembl's annotation of each genomic description, and its refusal of those it does not read.

    Only the notations no kept answer covers are asked, in batches of `BATCH`.
    """
    wanted = set(notations)
    (annotations, refused), asked = oracle.kept()
    missing = sorted(wanted - asked)
    batches = [missing[i : i + BATCH] for i in range(0, len(missing), BATCH)]
    with concurrent.futures.ThreadPoolExecutor(max_workers=threads) as pool:
        for answered, not_read in tqdm.tqdm(pool.map(oracle.ask, batches), total=len(batches)):
            annotations |= answered
            refused |= not_read
    return (
        {notation: annotation for notation, annotation in annotations.items() if notation in wanted},
        {notation: refusal for notation, refusal in refused.items() if notation in wanted},
    )


def ensembl_answer(annotation: Mapping[str, object] | None, transcript: str) -> Answer:
    """Ensembl's terms on `transcript`, a versioned accession, from its annotation of a variant.

    Without terms there, the answer says why: the server gave no annotation, the annotation names another
    version of the accession, or it does not name the accession.
    """
    if annotation is None:
        return Answer(without="no annotation")
    consequences = annotation.get("transcript_consequences") or ()
    if not isinstance(consequences, Sequence):
        raise ValueError(f"transcript_consequences is a {type(consequences).__name__}, not a list")
    terms: list[str] = []
    versions = set()
    for consequence in consequences:
        named = consequence["transcript_id"]
        if named == transcript:
            terms.extend(term for term in consequence["consequence_terms"] if term not in terms)
        elif named.partition(".")[0] == transcript.partition(".")[0]:
            versions.add(named)
    if terms:
        unranked = [term for term in terms if term not in _RANK]
        if unranked:
            raise ValueError(f"Ensembl states {unranked} on {transcript}, which its severity table here lacks")
        return Answer(tuple(sorted(terms, key=_RANK.__getitem__)))
    return Answer(without="other version" if versions else "transcript not annotated")


_BESIDE_START_LOST = frozenset(
    {
        "frameshift_variant",
        "inframe_insertion",
        "inframe_deletion",
        "protein_altering_variant",
        "missense_variant",
        "start_retained_variant",
        "coding_sequence_variant",
    },
)
_IN_FRAME = frozenset({"inframe_insertion", "inframe_deletion", "protein_altering_variant"})
# The terms that follow from where a change lies, which a duplication read at the other end of its range moves.
_BY_PLACE = frozenset(
    term
    for term in SEVERITY
    if term.startswith("splice_") or term.endswith(("_UTR_variant", "_gene_variant")) or term == "intron_variant"
)


def difference(row: Row) -> str:
    """The kinds of difference between weaver's terms and Ensembl's on one description; blank where they agree.

    Each kind accounts for particular terms one side states and the other does not, and is named for its cause.
    Terms no kind accounts for are named themselves, so an unexplained difference stays visible; a row with
    several causes lists each. The duplication and delins kinds take every difference in the terms of place on
    such a row: Ensembl is known to read both at other bases, and the rows are not traced one by one.
    """
    ours, theirs = set(row.weaver.terms), set(row.ensembl.terms)
    extra, missing = ours - theirs, theirs - ours
    kinds = []

    def account(kind: str, of_ours: Iterable[str] = (), of_theirs: Iterable[str] = ()) -> None:
        of_ours, of_theirs = extra & set(of_ours), missing & set(of_theirs)
        if of_ours or of_theirs:
            kinds.append(kind)
            extra.difference_update(of_ours)
            missing.difference_update(of_theirs)

    if "start_lost" in ours:
        account("start codon: weaver states start_lost alone", of_theirs=_BESIDE_START_LOST)
    if "frameshift_variant" in ours & theirs:
        account("frameshift whose first changed residue is a stop: weaver adds stop_gained", of_ours=["stop_gained"])
        account("frameshift: Ensembl adds stop_gained for a stop in the next codon", of_theirs=["stop_gained"])
    if "inframe_insertion" in extra and "protein_altering_variant" in missing:
        account(
            "in-frame insertion inside a codon: Ensembl states protein_altering_variant",
            of_ours=["inframe_insertion"],
            of_theirs=["protein_altering_variant"],
        )
    if "stop_gained" in ours & theirs:
        account("in-frame change that makes a stop: Ensembl states stop_gained alone", of_ours=_IN_FRAME)
    if "stop_lost" in extra and "frameshift_variant" in missing:
        account(
            "insertion or deletion at the stop codon that loses it: Ensembl states frameshift_variant",
            of_ours=["stop_lost"],
            of_theirs=["frameshift_variant"],
        )
    if "delins" in row.description:
        if "protein_altering_variant" in extra and "inframe_insertion" in missing:
            account(
                "delins that only adds residues: Ensembl states inframe_insertion",
                of_ours=["protein_altering_variant"],
                of_theirs=["inframe_insertion"],
            )
        account(
            "delins: Ensembl compares it with the reference base by base, and reads added bases past its range",
            of_ours=_BY_PLACE,
            of_theirs=_BY_PLACE,
        )
    account("NMD_transcript_variant: the transcript model carries no biotype", of_theirs=["NMD_transcript_variant"])
    if row.description.endswith("dup"):
        account(
            "duplication: Ensembl reads the copy before its range on the genome",
            of_ours=_BY_PLACE,
            of_theirs=_BY_PLACE,
        )
    if extra or missing:
        kinds.append(f"weaver {'+'.join(sorted(extra)) or '-'} / Ensembl {'+'.join(sorted(missing)) or '-'}")
    return "; ".join(kinds)


def _share(part: int, whole: int) -> str:
    return f"{part:7d}  {100 * part / whole:7.3f}%" if whole else f"{part:7d}"


def _print_counts(title: str, counts: collections.Counter[str], whole: int) -> None:
    print(f"\n{title}")
    for name, n in counts.most_common():
        print(f"  {_share(n, whole)}  {name}")


def report(rows: Sequence[Row]) -> None:
    """Prints the comparison: who answered, the agreement, the refusals, each term, and each kind of difference."""
    print(f"\n{len(rows)} descriptions")
    _print_counts(
        "Ensembl's answer on the description's own transcript and version",
        collections.Counter(row.ensembl.without or "terms stated" for row in rows),
        len(rows),
    )
    compared = [row for row in rows if row.ensembl.terms]
    _print_counts(
        "weaver's answer, where Ensembl states terms",
        collections.Counter(row.weaver.without or "terms stated" for row in compared),
        len(compared),
    )
    for edit in ("substitution", "insertion or deletion"):
        of_edit = [row for row in compared if row.edit == edit]
        answered = [row for row in of_edit if row.weaver.terms]
        same_set = sum(set(row.weaver.terms) == set(row.ensembl.terms) for row in answered)
        same_top = sum(row.weaver.most_severe == row.ensembl.most_severe for row in answered)
        print(f"\n{edit}: {len(of_edit)} compared, {len(answered)} answered by weaver")
        print(f"  {_share(same_set, len(answered))}  the same set of terms")
        print(f"  {_share(same_top, len(answered))}  the same most severe term")
        _print_counts(
            "  refused or not read by weaver",
            collections.Counter(row.weaver.without for row in of_edit if row.weaver.without),
            len(of_edit),
        )
        kinds: collections.Counter[str] = collections.Counter()
        examples: dict[str, Row] = {}
        for row in answered:
            kind = difference(row)
            if kind:
                kinds[kind] += 1
                examples.setdefault(kind, row)
        print(f"\n  differences in the set of terms: {kinds.total()}")
        for kind, n in kinds.most_common():
            example = examples[kind]
            print(f"  {_share(n, len(answered))}  {kind}")
            print(f"      e.g. {example.description}: weaver {','.join(example.weaver.terms)}")
            print(f"           Ensembl {','.join(example.ensembl.terms)}")
    answered = [row for row in compared if row.weaver.terms]
    print("\nper term, where both state terms: stated by both, by weaver alone, by Ensembl alone")
    both: collections.Counter[str] = collections.Counter()
    ours: collections.Counter[str] = collections.Counter()
    theirs: collections.Counter[str] = collections.Counter()
    for row in answered:
        both.update(set(row.weaver.terms) & set(row.ensembl.terms))
        ours.update(set(row.weaver.terms) - set(row.ensembl.terms))
        theirs.update(set(row.ensembl.terms) - set(row.weaver.terms))
    for term in SEVERITY:
        if both[term] or ours[term] or theirs[term]:
            print(f"  {both[term]:7d} {ours[term]:6d} {theirs[term]:6d}  {term}")
    print("\nmost severe term, Ensembl's by weaver's, where they differ")
    confusion = collections.Counter(
        (row.ensembl.most_severe, row.weaver.most_severe)
        for row in answered
        if row.ensembl.most_severe != row.weaver.most_severe
    )
    for (theirs_top, ours_top), n in confusion.most_common():
        print(f"  {n:7d}  Ensembl {theirs_top} / weaver {ours_top}")


def report_every_transcript(
    annotations: Mapping[str, Mapping[str, object]],
    *,
    store: pathlib.Path,
    genome: pathlib.Path,
    workers: int,
    table: pathlib.Path | None,
) -> None:
    """Prints the comparison on every transcript Ensembl annotates that the store holds at the same version.

    Each genomic description is projected onto the transcript, and the terms read from the projection. This reaches
    the introns, UTRs, non-coding transcripts and flanks that ClinVar's own, mostly coding, descriptions leave out.
    """
    asked = [
        (genomic, tuple(sorted({consequence["transcript_id"] for consequence in consequences})))
        for genomic, annotation in annotations.items()
        if isinstance(consequences := annotation.get("transcript_consequences"), Sequence)
    ]
    rows = [
        Row(f"{transcript} {genomic}", answer, ensembl_answer(annotations[genomic], transcript))
        for (genomic, transcripts), answers in zip(
            asked,
            _in_pool(weaver_answers_on, asked, store, genome, workers),
            strict=True,
        )
        for transcript, answer in zip(transcripts, answers, strict=True)
    ]
    held = [row for row in rows if row.weaver.without != NOT_HELD]
    print(f"\n\nEvery transcript Ensembl annotates: {len(rows)}, of which the store holds {len(held)} at that version")
    report(held)
    if table is not None:
        write_rows(held, table)


def write_rows(rows: Iterable[Row], path: pathlib.Path) -> None:
    """Every description with both answers and the kind of difference, as a table."""
    with path.open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(("variant_nuc", "edit", "weaver", "weaver_without", "ensembl", "ensembl_without", "difference"))
        for row in rows:
            writer.writerow((
                row.description,
                row.edit,
                ",".join(row.weaver.terms),
                row.weaver.without,
                ",".join(row.ensembl.terms),
                row.ensembl.without,
                difference(row) if row.weaver.terms and row.ensembl.terms else "",
            ))  # fmt: skip


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        prog="python -m weaver.cli.consequences",
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--store", type=pathlib.Path, required=True, help="the store the gate builds")
    parser.add_argument("--genome", type=pathlib.Path, required=True, help="the genome the gate builds")
    parser.add_argument("--variants", type=pathlib.Path, required=True, help="the ClinVar variants TSV")
    parser.add_argument("--oracle", type=pathlib.Path, required=True, help="where Ensembl's answers are kept")
    parser.add_argument(
        "--report",
        type=pathlib.Path,
        default=None,
        help="a table of every description, to write; with --every-transcript, a second beside it",
    )
    parser.add_argument(
        "--every-transcript",
        action="store_true",
        help="also compare on every transcript Ensembl annotates, each genomic description projected onto it",
    )
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--requests", type=int, default=3, help="how many requests to Ensembl are open at once")
    args = parser.parse_args(argv)

    with args.variants.open(newline="") as fh:
        descriptions = [row["variant_nuc"] for row in csv.DictReader(fh, delimiter="\t")]
    oracle = Oracle(args.oracle)
    print(f"Ensembl reports {json.dumps(oracle.release(), sort_keys=True)}")
    projected = project(
        descriptions,
        store=args.store,
        genome=args.genome,
        workers=args.workers,
    )
    not_projected = collections.Counter(error for _, error in projected.values() if error)
    _print_counts("not projected to the genome, so not put to Ensembl", not_projected, len(descriptions))
    annotations, refused = fetch(
        oracle,
        (genomic for genomic, _ in projected.values() if genomic),
        threads=args.requests,
    )
    print(f"\nEnsembl refused {len(refused)} genomic descriptions")

    asked = [description for description in descriptions if projected[description][0]]
    ours = _in_pool(weaver_answer, asked, args.store, args.genome, args.workers)
    rows = [
        Row(
            description,
            answer,
            Answer(without="refused by Ensembl")
            if projected[description][0] in refused
            else ensembl_answer(annotations.get(projected[description][0]), description.partition(":")[0]),
        )
        for description, answer in zip(asked, ours, strict=True)
    ]
    report(rows)
    if args.report is not None:
        write_rows(rows, args.report)
    if args.every_transcript:
        table = args.report and args.report.with_suffix(".every-transcript.tsv")
        report_every_transcript(annotations, store=args.store, genome=args.genome, workers=args.workers, table=table)


if __name__ == "__main__":
    main()
