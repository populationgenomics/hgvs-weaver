# The Choices Weaver Makes

HGVS leaves room for judgement, and the tools that read it have settled on different answers. This page lists every
deliberate choice weaver makes where another tool could reasonably answer otherwise: what weaver does, why, a worked
example, the recommendation it rests on, and what other tools do.

## The principles that decide a choice

[`PRODUCT.md`](../PRODUCT.md) sets weaver's direction: positions are types, consequences are read from the sequence,
every choice is written down, and the answer is an answer or an error, never a guess. The principles below sit one level
beneath those. They are how an entry on this page is decided, stated once so that a reader can see why the entries say
what they do, and so that the next choice can be checked against them. Each closes with the entries that apply it.

### The specification first, then the mechanical meaning

> **Where the HGVS nomenclature, VRS or refget says what a description means, weaver does that; where it is silent,
> weaver takes the mechanical meaning of what the notation says; and every departure, and every silence weaver fills, is
> recorded here with its reason.**

A tool that fills a silence by taste gives answers nobody can predict. Taking the notation at its mechanical meaning
gives the answer a careful reader would derive from the text, and recording each such meaning lets someone disagree with
one line rather than with a behaviour. The **Spec** verdict on every entry is the ledger: *agrees*, *silent*, or
*differs* and why.

The specification writes a `?` after a residue only at the start codon; weaver reads `p.Arg12?` as it reads `p.Met1?`, a
change from that residue on of which nothing more is said, and records that meaning as its own.

Applied in: [a description that says nothing matches nothing](#a-description-that-says-nothing-matches-nothing),
[a change to the start codon is an unknown change from Met1](#a-change-to-the-start-codon-is-an-unknown-change-from-met1),
[CisPhasedBlock members are sorted before digesting](#cisphasedblock-members-are-sorted-before-digesting) (a departure),
[a transcript base the genome lacks projects as an insertion](#a-transcript-base-the-genome-lacks-projects-as-an-insertion),
[mitochondrial and RNA descriptions share the DNA machinery](#mitochondrial-and-rna-descriptions-share-the-dna-machinery),
[the whole transcript unchanged is a statement](#the-whole-transcript-unchanged-is-a-statement-not-a-change).

______________________________________________________________________

### One reading is an answer; none, or several, is an error

> **A description with one mechanical reading gets an answer, however unusual it looks. One with no reading is
> contradictory, and is an error saying why. One with several readings that make different sequences, or that state
> different bases, is ambiguous, and is an error that lists them: weaver never picks.**

`PRODUCT.md` says weaver answers or refuses; this says where the line falls. Refusing a description that has one reading
throws away a right answer, and answering one that has several is a guess. Keeping the two errors apart lets a caller
who knows which reading was meant take it.

`c.[=;10C>G]` says the whole transcript was analysed and no change found, and names a change: it has no reading and is
refused when parsed. `c.[10=;12C>G]`, a position unchanged beside a change, has one, and parses.

Applied in:
[the whole transcript unchanged is a statement](#the-whole-transcript-unchanged-is-a-statement-not-a-change),
[a position outside every exon is an error](#a-position-outside-every-exon-is-an-error),
[an open CDS end numbers no position](#an-open-cds-end-numbers-no-position),
[a range written backwards is refused when parsed](#a-range-written-backwards-is-refused-when-parsed),
[a written base the reference lacks is an error](#a-written-base-the-reference-lacks-is-an-error),
[judging with no protein sequence is an error](#judging-with-no-protein-sequence-is-an-error),
[overlapping members of a cis allele need one reading](#overlapping-members-of-a-cis-allele-need-one-reading),
[an ambiguous description is an error that lists its readings](#an-ambiguous-description-is-an-error-that-lists-its-readings).

______________________________________________________________________

### A description claims what it says, and no more

> **Where the text of a description leaves something open, weaver's answer leaves it open too, rather than commit to the
> likeliest value.**

`p.?` and `p.Met1?` record what is not known. Read as a specific change, they would match descriptions they never
claimed; and a weak reading can be strengthened by someone who knows more, where a strong one cannot be withdrawn. The
same holds for what weaver derives: it does not invent a genomic form, an allele or a protein for a statement that names
none.

`NM_X.1:c.-3_2del` loses the start codon and predicts `p.(Met1?)`; it is not equivalent to `p.Leu3fs`, because it says
nothing about Leu3.

Applied in: [a description that says nothing matches nothing](#a-description-that-says-nothing-matches-nothing),
[edits outside the CDS are statements](#edits-outside-the-cds-are-statements),
[the whole transcript unchanged is a statement](#the-whole-transcript-unchanged-is-a-statement-not-a-change),
[protein alleles come from the coding change](#protein-alleles-come-from-the-coding-change),
[uncertain breakpoints become Range bounds](#uncertain-breakpoints-become-range-bounds),
[a change to the start codon is an unknown change from Met1](#a-change-to-the-start-codon-is-an-unknown-change-from-met1).

______________________________________________________________________

### Equality is the allele

> **Two descriptions are the same change when they make the same sequence and state the same bases unchanged. Their
> spelling, their coordinate system, and anything they record that is not part of the allele, such as a written
> reference base, do not enter, though what a description writes is checked before it is compared. A description states
> bases unchanged through its identity members, `c.10=`, and through members that cancel each other; one that only
> changes the sequence states none. Nucleotide descriptions are compared on the genome, because a change written on a
> transcript is a change to the genome.**

Where an identity or a set of cancelling members is written is what it states, not a spelling: on a run of A,
`c.[4_5insA;5del]` states c.4 and c.5, and `c.[5_6insA;6del]` states c.5 and c.6. One change has many spellings: shifted
or not, `dup` or `ins`, `c.` or `g.`, with its bases written or bare. Text comparison sees the spelling. Comparing on
the genome rather than the transcript keeps equivalence transitive: two transcript changes that leave one transcript can
still be different changes to the genome when they sit on either side of an exon junction. A written base the reference
lacks is [an error](#a-written-base-the-reference-lacks-is-an-error) before any comparison, even against the
description's own spelling: the description is wrong, not different. A gene symbol is refused only when every accession
it names contradicts it.

On `TTCAGCAGTT`, `g.3_5del` and `g.6_8del` are one canonical allele, `X:2:CAGCAG:CAG`. `c.10=` and `c.20=` both make the
reference, and are different statements; `c.[7C>T;10_12=]` makes what `c.7C>T` makes, and says more.

Applied in: [judged by allele and by the protein left behind](#judged-by-allele-and-by-the-protein-left-behind),
[the canonical allele is fully justified](#the-canonical-allele-is-fully-justified),
[a repeat resolves to its whole run](#a-repeat-resolves-to-its-whole-run),
[a transcript base the genome lacks projects as an insertion](#a-transcript-base-the-genome-lacks-projects-as-an-insertion),
[a cis allele is the sequence its members make](#a-cis-allele-is-the-sequence-its-members-make).

______________________________________________________________________

### Only normalise rewrites a description

> **Parsing, validating, projecting and comparing keep a change where it was written, and as it was written except where
> the target's own bases make projecting rewrite it. `normalize` alone rewrites it, into the preferred spelling for
> interchange; it keeps the sequence the description makes, normalising twice is normalising once, and it never changes
> what the description means on the genome, so nothing it moves crosses an exon junction.**

Where a change is written can carry what its author meant, and a result moved somewhere else is hard to relate to the
question asked. The preferred spelling serves the readers that need one: tools that match strings, and tools that read a
description's parts one at a time. A normalisation that changed the sequence, or the change on the genome, would hand
them a different change. What is kept is the change's position, and its shape wherever the target's bases allow: a
projection [states the target's bases](#a-projection-states-the-bases-of-the-target), widens a repeat to
[its whole run](#a-repeat-is-projected-as-its-whole-run), and writes an edit touching bases one sequence lacks over
[the whole unaligned run](#a-transcript-base-the-genome-lacks-projects-as-an-insertion). Spellings the specification
treats as one value, `ins(20)` and `insN[20]`, `M` and `Met`, are one value when parsed.

`NM_001372044.2:c.1568dup` projects at c.1568, where VariantValidator shifts it to c.1569 first. When it does rewrite,
`normalize` writes `NM_J.1:c.4del` as `c.5del`, on the last base of its exon, not as `c.6del`, which the transcript
cannot tell from it but which deletes a base of the next exon on the genome.

Applied in: [no normalisation before projecting](#no-normalisation-before-projecting),
[a cis allele projects member by member](#a-cis-allele-projects-member-by-member),
[intronic positions are carried as given](#intronic-positions-are-carried-as-given),
[shift 3', cyclically over repeats](#shift-3-cyclically-over-repeats),
[a shift stops at an exon junction](#a-shift-stops-at-an-exon-junction),
[deletions and duplications are written bare](#deletions-and-duplications-are-written-bare),
[a prediction is bracketed as HGVS writes it](#a-prediction-is-bracketed-as-hgvs-writes-it),
[reading back gives the normalised description](#reading-back-gives-the-normalised-description),
[members of a cis allele that meet are written as one change](#members-of-a-cis-allele-that-meet-are-written-as-one-change).

______________________________________________________________________

### What weaver writes reads back as itself, and as the specification reads it

> **A description weaver writes parses back to the value it was written from, and a reader following the specification
> takes it to mean what weaver means.**

What weaver writes is stored and read later, by weaver and by other tools. A description that parses to another value
changes meaning in storage, and one the specification reads differently means different things to different readers. So
each form is written as the specification spells it, the parentheses of each statement as the specification gives that
statement, and no form is written that the specification gives another meaning, such as `X`, which has been used for a
stop. The property tests hold every projection, normalisation and reading back from SPDI and VRS of a single change to
the first half; no property parses back a cis allele that weaver wrote.

`p.M1?` is stored and printed as `p.Met1?`, and the `p.(Met1?)` that `c_to_p` writes for a lost start codon parses to
the value it built.

Applied in: [recommended spellings on output](#recommended-spellings-on-output),
[a prediction is bracketed as HGVS writes it](#a-prediction-is-bracketed-as-hgvs-writes-it),
[a change to the start codon is an unknown change from Met1](#a-change-to-the-start-codon-is-an-unknown-change-from-met1),
[positions number from 1, and an unknown one is not 0](#positions-number-from-1-and-an-unknown-one-is-not-0).

______________________________________________________________________

### Bounds before bases

> **Where positions alone decide a question, weaver decides it from the positions, without building or reading
> sequence.**

A decision taken from bounds costs the same whatever the distance, and needs no sequence that may be unavailable or, for
an unknown bound, unlimited. One that builds sequence to answer a positional question costs in proportion to the
distance, and has nothing to read where a bound is unknown.

A range written backwards is refused when it is parsed, from its positions, rather than projected and found wrong when
its bases are sliced.

Applied in: [a range written backwards is refused when parsed](#a-range-written-backwards-is-refused-when-parsed),
[positions number from 1, and an unknown one is not 0](#positions-number-from-1-and-an-unknown-one-is-not-0),
[uncertain breakpoints become Range bounds](#uncertain-breakpoints-become-range-bounds).

## How to read this page

Every choice has the same shape.

| Part                     | What it holds                                                                                                                                                                                                                                                                                                                               |
| :----------------------- | :------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| **Example**              | Input on the left, weaver's output on the right, taken from the test that asserts it. `→` reads "becomes".                                                                                                                                                                                                                                  |
| **Agrees** / **Differs** | Only where the other tool was actually checked: by running it (VariantValidator's REST API, the biocommons `hgvs` grammar and regression tables, ClinVar's 100,000-variant sample) or by reading its code. Anything else is marked *not checked*.                                                                                           |
| **Spec**                 | The [HGVS nomenclature](https://hgvs-nomenclature.org/stable/) page (or the VRS or refget specification) the choice rests on, with a verdict: *agrees* when the specification says or clearly implies the same, *differs* when weaver departs from what it recommends, *silent* when it says nothing. Departures are few and each says why. |
| **Tests**                | The tests that assert it, as `file::function`. Files are under `hgvs-weaver/tests/` unless written as `src/…` (unit tests) or `tests/…py` (Python); property tests live in `hgvs-weaver/tests/properties/main.rs`.                                                                                                                          |

The tools referred to: **biocommons** is the Python `hgvs` package weaver was originally a port of; **VariantValidator**
is the web service; **ClinVar** is the descriptions in its variant summary; **MaveDB** is the descriptions in its score
sets of multiplexed assays, which have no column here and are named in the entries they bear on; **VRS** is the GA4GH
Variation Representation Specification 2.0.1. **Ensembl VEP** is the Variant Effect Predictor, release 116, as its
public REST server answers and as its code reads; it bears only on the [consequence terms](#consequence-terms), so it
has no column either and is named in those entries.

## At a glance

| Choice                                                                                                                                                                                  |                                    Spec                                    |      biocommons      |          VariantValidator          |       ClinVar       |
| :-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | :------------------------------------------------------------------------: | :------------------: | :--------------------------------: | :-----------------: |
| [A projection states the bases of the target](#a-projection-states-the-bases-of-the-target)                                                                                             |                                 🟢 agrees                                  |      🟢 agrees       |             🟢 agrees              |          –          |
| [A range across an exon junction is the genomic range](#a-range-across-an-exon-junction-is-the-genomic-range)                                                                           |                     🟢 agrees; silent on `=` and `inv`                     |          –           | 🟡 agrees on `inv`, differs on `=` |          –          |
| [No normalisation before projecting](#no-normalisation-before-projecting)                                                                                                               |                                     –                                      |          –           |             🟡 differs             |          –          |
| [Gapped exons are projected locally](#gapped-exons-are-projected-locally)                                                                                                               |                                     –                                      |          –           |             🟡 differs             |          –          |
| [A transcript base the genome lacks projects as an insertion](#a-transcript-base-the-genome-lacks-projects-as-an-insertion)                                                             |                                     –                                      |      🟡 differs      |      🟡 differs inside a run       |          –          |
| [A repeat is projected as its whole run](#a-repeat-is-projected-as-its-whole-run)                                                                                                       |    🟡 agrees; **differs** on the 3' rule where record and genome differ    |          –           |                 –                  |          –          |
| [A position outside every exon is an error](#a-position-outside-every-exon-is-an-error)                                                                                                 |                                 🟢 agrees                                  |      🟡 differs      |                 –                  |          –          |
| [An open CDS end numbers no position](#an-open-cds-end-numbers-no-position)                                                                                                             |   🟢 agrees; silent on a consequence needing a residue the record lacks    |          –           |                 –                  |          –          |
| [Intronic positions are carried as given](#intronic-positions-are-carried-as-given)                                                                                                     |                               🟡 **differs**                               |          –           |                 –                  |          –          |
| [An intronic offset counts from an exon border](#an-intronic-offset-counts-from-an-exon-border)                                                                                         |             🟡 agrees; **differs** on the transcript's flanks              |          –           |                 –                  |          –          |
| [Mitochondrial and RNA descriptions share the DNA machinery](#mitochondrial-and-rna-descriptions-share-the-dna-machinery)                                                               |                        🟢 agrees; silent on `r.(?)`                        |          –           |             🟡 differs             |          –          |
| [The whole transcript unchanged is a statement, not a change](#the-whole-transcript-unchanged-is-a-statement-not-a-change)                                                              |                  🟢 agrees; silent on what `c.=` implies                   |      🟡 differs      |                 –                  |          –          |
| [A cis allele projects member by member](#a-cis-allele-projects-member-by-member)                                                                                                       |                    🟢 agrees; silent on the duplication                    |          –           |                 –                  |          –          |
| [Shift 3', cyclically over repeats](#shift-3-cyclically-over-repeats)                                                                                                                   |  🟡 agrees; **differs** at exon/intron borders and for a projected repeat  |      🟢 agrees       |             🟢 agrees              |      🟢 agrees      |
| [A shift stops at an exon junction](#a-shift-stops-at-an-exon-junction)                                                                                                                 |          🟡 agrees at exon junctions; **differs** at exon/intron           |      🟡 differs      |                 –                  |      🟢 agrees      |
| [A record with no genome placement is one stretch](#a-record-with-no-genome-placement-is-one-stretch)                                                                                   |                                 ⚪ silent                                  |      🟡 differs      |                 –                  |          –          |
| [A delins is reduced before it is shifted](#a-delins-is-reduced-before-it-is-shifted)                                                                                                   |                                 🟢 agrees                                  |   🟢 agrees on g.    |                 –                  |          –          |
| [Deletions and duplications are written bare](#deletions-and-duplications-are-written-bare)                                                                                             |                                 🟢 agrees                                  |      🟡 differs      |             🟢 agrees              |          –          |
| [A repeat resolves to its whole run](#a-repeat-resolves-to-its-whole-run)                                                                                                               |                                 🟢 agrees                                  |          –           |                 –                  |      🟢 agrees      |
| [A repeat spells out at most ten million bases](#a-repeat-spells-out-at-most-ten-million-bases)                                                                                         |                                 ⚪ silent                                  |          –           |                 –                  |          –          |
| [Members of a cis allele that meet are written as one change](#members-of-a-cis-allele-that-meet-are-written-as-one-change)                                                             |                               🟡 **differs**                               |          –           |                 –                  |          –          |
| [The declared CDS end is the stop](#the-declared-cds-end-is-the-stop)                                                                                                                   |                                     –                                      |      🟡 differs      |                 –                  |          –          |
| [The protein is read as its record writes it](#the-protein-is-read-as-its-record-writes-it)                                                                                             |                                 ⚪ silent                                  |          –           |                 –                  |          –          |
| [A frameshift that starts at the stop is an extension](#a-frameshift-that-starts-at-the-stop-is-an-extension)                                                                           |                                 🟢 agrees                                  |      🟢 agrees       |                 –                  |      🟢 agrees      |
| [Residues added before a kept stop are an extension](#residues-added-before-a-kept-stop-are-an-extension)                                                                               |                                 🟢 agrees                                  |      🟢 agrees       |                 –                  |     🟡 differs      |
| [A deletion that brings the stop forward is a deletion](#a-deletion-that-brings-the-stop-forward-is-a-deletion)                                                                         |                                 ⚪ silent                                  |      🟡 differs      |                 –                  |      🟢 agrees      |
| [A stop lost after an earlier change is a frameshift](#a-stop-lost-after-an-earlier-change-is-a-frameshift)                                                                             |                                 🟢 agrees                                  |      🟡 differs      |                 –                  |          –          |
| [A stop formed inside inserted bases is a delins ending in Ter](#a-stop-formed-inside-inserted-bases-is-a-delins-ending-in-ter)                                                         |                                 🟢 agrees                                  |          –           |                 –                  |          –          |
| [In-frame changes are written 3'-most](#in-frame-changes-are-written-3-most)                                                                                                            |                                 🟢 agrees                                  |          –           |                 –                  | 🟡 spelling differs |
| [A change to the start codon is an unknown change from Met1](#a-change-to-the-start-codon-is-an-unknown-change-from-met1)                                                               |                                 🟢 agrees                                  |      🟢 agrees       |             🟢 agrees              |     🟡 differs      |
| [A first codon that does not initiate is read as any codon](#a-first-codon-that-does-not-initiate-is-read-as-any-codon)                                                                 |                                 ⚪ silent                                  |          –           |                 –                  |          –          |
| [Edits outside the CDS are statements](#edits-outside-the-cds-are-statements)                                                                                                           |       🟡 **differs** on a new upstream ATG; silent on no codon left        |      🟢 agrees       |             🟡 differs             |     🟡 differs      |
| [A prediction is bracketed as HGVS writes it](#a-prediction-is-bracketed-as-hgvs-writes-it)                                                                                             |                   🟡 agrees; **differs** in equivalence                    |      🟡 differs      |                 –                  |          –          |
| [Frameshift length counts to the first new stop](#frameshift-length-counts-to-the-first-new-stop)                                                                                       |                                 🟢 agrees                                  |          –           |                 –                  |          –          |
| [Protein alleles come from the coding change](#protein-alleles-come-from-the-coding-change)                                                                                             |                      🟢 agrees; silent on derivation                       |          –           |                 –                  |          –          |
| [Terms are read from the change, at its 3'-most position in an exon](#terms-are-read-from-the-change-at-its-3-most-position-in-an-exon)                                                 |                    🟢 agrees; silent on which position                     |          –           |                 –                  |          –          |
| [An insertion lies in a splice window when both bases beside it do](#an-insertion-lies-in-a-splice-window-when-both-bases-beside-it-do)                                                 |                      🟢 agrees; silent on insertions                       |          –           |                 –                  |          –          |
| [A change to the start codon is start_lost alone](#a-change-to-the-start-codon-is-start_lost-alone)                                                                                     |                 🟢 agrees; silent on other terms beside it                 |          –           |                 –                  |          –          |
| [An insertion or deletion is named in frame by the bases it adds or removes](#an-insertion-or-deletion-is-named-in-frame-by-the-bases-it-adds-or-removes)                               |                                 🟢 agrees                                  |          –           |                 –                  |          –          |
| [An insertion or deletion that makes a stop is also stop_gained](#an-insertion-or-deletion-that-makes-a-stop-is-also-stop_gained)                                                       |                                 🟢 agrees                                  |          –           |                 –                  |          –          |
| [A change that loses the stop and changes no residue before it is stop_lost alone](#a-change-that-loses-the-stop-and-changes-no-residue-before-it-is-stop_lost-alone)                   |                                 🟢 agrees                                  |          –           |                 –                  |          –          |
| [An intron of thirteen bases or fewer has no splice terms](#an-intron-of-thirteen-bases-or-fewer-has-no-splice-terms)                                                                   |                                     –                                      |          –           |                 –                  |          –          |
| [Consequence terms are refused where they depend on what weaver does not know](#consequence-terms-are-refused-where-they-depend-on-what-weaver-does-not-know)                           |                                     –                                      |          –           |                 –                  |          –          |
| [A written base the reference lacks is an error](#a-written-base-the-reference-lacks-is-an-error)                                                                                       |                                 🟢 agrees                                  | 🟡 differs intronic  |        🟡 differs intronic         |          –          |
| [A position past the end of its sequence is an error](#a-position-past-the-end-of-its-sequence-is-an-error)                                                                             |                                 🟢 agrees                                  |          –           |                 –                  |          –          |
| [A description is read on a reference of its kind](#a-description-is-read-on-a-reference-of-its-kind)                                                                                   |                                 🟢 agrees                                  |          –           |                 –                  |          –          |
| [A name that is not one sequence is read on each the store holds](#a-name-that-is-not-one-sequence-is-read-on-each-the-store-holds)                                                     |                                     –                                      |          –           |                 –                  |          –          |
| [Judged by allele and by the protein left behind](#judged-by-allele-and-by-the-protein-left-behind)                                                                                     |                                     –                                      |      🟡 differs      |                 –                  |          –          |
| [A description that says nothing matches nothing](#a-description-that-says-nothing-matches-nothing)                                                                                     |                      🟢 agrees; silent on `p.Arg12?`                       |          –           |                 –                  |     🟡 differs      |
| [An N-terminal extension adds residues before Met1](#an-n-terminal-extension-adds-residues-before-met1)                                                                                 | 🟡 agrees; **differs**: reads `p.Met1Valext-4`, which it says not to write |          –           |                 –                  |          –          |
| [An uncertain position names no one change](#an-uncertain-position-names-no-one-change)                                                                                                 |                                 🟢 agrees                                  |          –           |                 –                  |          –          |
| [Judging with no protein sequence is an error](#judging-with-no-protein-sequence-is-an-error)                                                                                           |                                     –                                      |          –           |                 –                  |          –          |
| [Versions of one protein accession are compared on each](#versions-of-one-protein-accession-are-compared-on-each)                                                                       |                                     –                                      |          –           |                 –                  |          –          |
| [A protein description is predicted only on its own transcripts](#a-protein-description-is-predicted-only-on-its-own-transcripts)                                                       |                                     –                                      |          –           |                 –                  |          –          |
| [A cis allele is the sequence its members make](#a-cis-allele-is-the-sequence-its-members-make)                                                                                         |                 🟢 agrees on the protein allele it writes                  |          –           |                 –                  |          –          |
| [Overlapping members of a cis allele need one reading](#overlapping-members-of-a-cis-allele-need-one-reading)                                                                           |                               🟡 **differs**                               |          –           |                 –                  |          –          |
| [An ambiguous description is an error that lists its readings](#an-ambiguous-description-is-an-error-that-lists-its-readings)                                                           |                                     –                                      |          –           |                 –                  |          –          |
| [The canonical allele is fully justified](#the-canonical-allele-is-fully-justified)                                                                                                     |                                 🟢 agrees                                  |          –           |                 –                  |          –          |
| [A protein allele sees the stop, and a lost stop has none](#a-protein-allele-sees-the-stop-and-a-lost-stop-has-none)                                                                    |                        🟢 agrees; silent on alleles                        |          –           |                 –                  |     🟡 differs      |
| [A transcript description's allele is on the genome](#a-transcript-descriptions-allele-is-on-the-genome)                                                                                |                                 ⚪ silent                                  |          –           |                 –                  |          –          |
| [Refget accessions are computed over the normalised sequence](#refget-accessions-are-computed-over-the-normalised-sequence)                                                             |                                 🟢 agrees                                  |          –           |                 –                  |          –          |
| [Uncertain breakpoints become Range bounds](#uncertain-breakpoints-become-range-bounds)                                                                                                 |                                 🟢 agrees                                  |          –           |                 –                  |          –          |
| [copyChange is a label](#copychange-is-a-label)                                                                                                                                         |                                 🟢 agrees                                  |          –           |                 –                  |          –          |
| [CisPhasedBlock members are sorted before digesting](#cisphasedblock-members-are-sorted-before-digesting)                                                                               |                               🟡 **differs**                               |          –           |                 –                  |          –          |
| [Reading back gives the normalised description](#reading-back-gives-the-normalised-description)                                                                                         |                                 🟢 agrees                                  |          –           |                 –                  |          –          |
| [Breakends and fusions are not rendered](#breakends-and-fusions-are-not-rendered)                                                                                                       |                                     –                                      |          –           |                 –                  |          –          |
| [The grammar is checked against the biocommons table](#the-grammar-is-checked-against-the-biocommons-table)                                                                             |                                     –                                      | 🟡 differs on three  |                 –                  |      🟢 agrees      |
| [Forms accepted beyond biocommons](#forms-accepted-beyond-biocommons)                                                                                                                   |                                 🟢 agrees                                  |      🟡 differs      |                 –                  |          –          |
| [Recommended spellings on output](#recommended-spellings-on-output)                                                                                                                     |                                 🟢 agrees                                  | 🟡 differs on `ext*` |             🟡 differs             |          –          |
| [A protein description uses one amino acid code](#a-protein-description-uses-one-amino-acid-code)                                                                                       |                        🟢 agrees; silent on mixing                         |      🟡 differs      |                 –                  |     🟡 differs      |
| [An X that could be a stop or any residue is refused unless the caller says how to read it](#an-x-that-could-be-a-stop-or-any-residue-is-refused-unless-the-caller-says-how-to-read-it) |                                 🟢 agrees                                  |      🟡 differs      |                 –                  |     🟡 differs      |
| [A range written backwards is refused when parsed](#a-range-written-backwards-is-refused-when-parsed)                                                                                   |                                 🟢 agrees                                  |      🟡 differs      |             🟢 agrees              |          –          |
| [Positions number from 1, and an unknown one is not 0](#positions-number-from-1-and-an-unknown-one-is-not-0)                                                                            |                                 🟢 agrees                                  |          –           |                 –                  |          –          |
| [A number too large to hold is refused when parsed](#a-number-too-large-to-hold-is-refused-when-parsed)                                                                                 |                                     –                                      |          –           |                 –                  |          –          |
| [A range past the end of a sequence returns the bases that exist](#a-range-past-the-end-of-a-sequence-returns-the-bases-that-exist)                                                     |                                     –                                      |          –           |                 –                  |          –          |
| [Interval methods are half-open and 0-based](#interval-methods-are-half-open-and-0-based)                                                                                               |                       🟢 agrees; silent on intervals                       |          –           |                 –                  |          –          |
| [A mapper keeps its cache](#a-mapper-keeps-its-cache)                                                                                                                                   |                                     –                                      |          –           |                 –                  |          –          |
| [Refget is its own seam](#refget-is-its-own-seam)                                                                                                                                       |                       🟢 agrees; silent on the seam                        |          –           |                 –                  |          –          |

**Spec** is the HGVS nomenclature, or VRS or refget where the choice is about them, or the Sequence Ontology's
definitions for a consequence term; a dash means it is silent, and a verdict silent on part of the choice names that
part, given in full in the entry. For a tool, a dash means it was not checked or the choice does not apply to it.
Departures from a specification are in bold.

## Projection between sequences

Projection rewrites a description between a transcript (`c.`, `n.`, `r.`) and its genome (`g.`), or from a coding
transcript to its translated protein (`p.`), resolving coordinates through the transcript's exon alignments and stating
the resulting change against the target sequence's own bases.

### A projection states the bases of the target

> **Where record and genome differ, the projected edit is written against the target's own bases, as the minimal edit
> that produces the same alternate.**

A transcript record and its genome can differ at a base: RefSeq transcripts are curated against submitted mRNAs. When a
change is projected, the edit is resolved on the source to the bases it removes and the bases it puts there. Where the
target holds different bases over the projected range, weaver writes the edit that turns the target's bases into that
alternate, collapsing to `=` when they already coincide. A duplication or inversion carries the source's bases, because
that is what the molecule becomes. A deletion is positional. Where record and genome agree, which is nearly everywhere,
the edit is carried across unchanged.

**Example** (MUC2 has a record C over a genomic G; SHANK3 a record C over a genomic T):

| Input                        |     | Output                           | Note                                              |
| :--------------------------- | :-: | :------------------------------- | :------------------------------------------------ |
| `NM_002457.5:c.12468C>A`     | `→` | `NC_000011.10:g.1099802G>A`      | the genome's G, not the record's C                |
| `NM_002457.5:c.12468dup`     | `→` | `NC_000011.10:g.1099802delinsCC` | a dup carries the record's C, twice               |
| `NM_002457.5:c.12468del`     | `→` | `NC_000011.10:g.1099802del`      | a deletion is positional                          |
| `NM_001372044.2:c.1568=`     | `→` | `NC_000022.11:g.50697558T>C`     | no change on the record is a change on the genome |
| `NC_000022.11:g.50697558T>C` | `→` | `NM_001372044.2:c.1568=`         | and the other way round                           |
| `NM_001372044.2:c.1568C>T`   | `→` | `NC_000022.11:g.50697558=`       |                                                   |

- **Agrees:** biocommons (`replace_reference`); VariantValidator on substitution, identity, duplication and deletion at
  the MUC2 base.
- **Spec (agrees):** [general](https://hgvs-nomenclature.org/stable/recommendations/general/): "descriptions on
  RNA/protein level should describe the changes observed on that level"; a description is of the sequence it is on.

<details>
<summary><strong>Tests asserting this choice (5)</strong></summary>

`projection_reference_test::a_projection_states_the_genomes_bases_not_the_records`,
`::a_projection_states_the_transcripts_bases_not_the_genomes`,
`::the_re_read_is_in_the_targets_orientation_on_the_minus_strand`;
`projection_reference_real_test::real_records_that_differ_from_the_genome_project_to_the_targets_bases` (MUC2 and SHANK3
with NCBI's alignments); `a_variant_agrees_with_its_projection` (property, where record and genome agree).

</details>

______________________________________________________________________

### A range across an exon junction is the genomic range

> **A `c.` or `n.` range whose ends lie in two exons names every position between them, the intron included, in both
> directions: `c.4_6dup` across the exon junction after c.5 duplicates c.4, c.5, the intron and c.6, and `g.19_31dup`
> over the same bases is `c.4_6dup`. Two descriptions have no such range and are refused when projected to the genome:
> an insertion at an exon junction, and an `r.` change across one, which equivalence, comparing on the genome, refuses
> too.**

A transcript is spliced: the last base of one exon and the first base of the next are neighbours on the transcript, with
an intron between them on the genome. `c.` numbering covers the intron too, as `c.5+1` to `c.6-1`, so a range such as
`c.4_6` can be read in two ways: as the three exonic bases the transcript holds, or as every position from c.4 to c.6,
which on the genome is g.19 to g.31. The specification takes the second. Its
[duplication](https://hgvs-nomenclature.org/stable/recommendations/DNA/duplication/) page describes
`NC_000023.11(NM_004006.2):c.720_991dup` as "a duplication of nucleotides c.720 to c.991 starting in exon 8 (position
c.720) and ending in exon 10 (position c.991) of the DMD gene", written against the chromosome, so what is duplicated
includes introns 8 and 9. weaver reads every such range that way, whatever the edit:

- **A deletion or delins** removes the range, so the intron goes with the exonic bases: `c.4_6del` is `g.19_31del`, and
  `c.5_6delinsAA` replaces twelve bases with two, though c.5 and c.6 are both A.
- **A duplication** copies the range, the intron included, and **an inversion** turns it round, the intron's splice
  signals with it.
- **A statement**, `c.4_6=`, says the whole range is as the reference has it, so it claims the intron's bases as well as
  the three a transcript description names. Bases a description writes, `c.4_6AAA=`, are checked on the record and not
  carried, since the genome's range holds more than the record's.
- **Where the record differs from the genome** inside the range, the edit is applied to the range as the record reads it
  and the genome gets the edit that gives the result, as any projection does
  ([above](#a-projection-states-the-bases-of-the-target)): on `NM_JD.1`, which holds G at c.4 over the genome's A,
  `c.4_6=` is `g.19A>G`. A base one sequence holds and the other lacks, inside an exon aligned with gaps, is read the
  same way. From the genome, a statement becomes the record's correction in the same way; any other edit would change
  the record's bases and the intron in one range, which the transcript cannot write, and is refused. A range with an end
  on bases only one sequence holds has no position for that end on the other, and is refused too.
- **From the genome**, a range whose ends lie in two exons is written over the `c.` range that numbers the same bases,
  so each projection above comes back as written. `g.19_31delinsAAA`, which deletes the intron and keeps the exonic
  bases, is `c.4_6delinsAAA`. The same deletion written over the intron alone, `g.21_30del`, has its ends in the intron
  and is carried as given, `c.5+1_6-1del` ([intronic positions](#intronic-positions-are-carried-as-given)).

An insertion at an exon junction has no range to read. `c.5_6insT` puts a base between the last base of exon 1 and the
first of exon 2, and on the genome that is after g.20 or before g.31: the intron stays, on one side of the base or the
other, and the description does not say which. `g.20_31insT` would not be HGVS, which inserts only between neighbouring
positions, so the projection is refused, as it is when a cis allele is read on the genome
([overlapping members](#overlapping-members-of-a-cis-allele-need-one-reading)). An insertion inside one exon, and a
duplication of an exon's last base, project as usual.

Each position already has a `c.` spelling, with one flank in the intron, and the refusal names both for the description
it was given. `c.5_5+1insT` puts the T at the start of the intron, after the earlier exon's last base, and is
`g.20_21insT`; `c.6-1_6insT` puts it at the end, before the later exon's first base, and is `g.30_31insT`. In the
ClinVar sample, `NM_007118.4:c.6083_6084insT` (TRIO, plus strand) is `c.6083_6083+1insT` or `c.6084-1_6084insT`, and
`NM_001363864.1:c.55_56insT` (minus strand) is `c.55_55+1insT` or `c.56-1_56insT`. ClinVar's SPDI puts both at the
intron's upper-coordinate end on the genome: before the later exon for TRIO, after the earlier exon for
`NM_001363864.1`. That is neither the 3' rule along the transcript nor a fixed exon, and no stated rule explains it, so
weaver does not adopt it.

An `r.` change across an exon junction describes a change in the spliced RNA, such as an exon skipped. Its `c.` spelling
projects, by the range reading, and its protein consequence is still predicted; the `r.` projection is refused because
the two molecules are not the same, and a warning is easy to miss. Equivalence compares nucleotide descriptions on the
genome, so it refuses the `r.` change against anything but its own spelling, an allele of it alone among them, and a
`p.` description, which is compared by the protein each leaves. Its `c.` spelling is not its own spelling: `r.44_47del`
and `c.44_47del` on `NM_R.1` are refused, not given an Identity verdict. Within an allele, the error names the member. A
record that cannot be found, or a written base the reference lacks, on either side is the error first.

Normalisation does not change: a change is still not shifted across an exon junction
([below](#a-shift-stops-at-an-exon-junction)).

The alternatives, each rejected:

- **The transcript's bases.** Reading the edit on the spliced transcript and writing whatever genomic edit gives the
  same bases, deletes an intron the description does not mention: `c.4_6dup` becomes `g.21_30delinsAAA`, `c.4_6inv`
  becomes `g.19_31delinsTTT` and `c.4_6=` becomes `g.21_30del`, a statement that nothing changed turned into a deletion.
- **Refusing a statement across an exon junction**, so that `c.4_6=` had no genomic form. It avoided the deletion, but
  the specification's range reading gives the statement one.
- **Projecting only a change that leaves no intron at the exon junction**: deletions and delins, refusing duplications
  and inversions. The reasoning was biological, since a copy across the exon junction leaves a three-base exon between
  two introns that splicing would likely skip, and an inverted intron has its splice signals backwards, but the
  specification's `c.720_991dup` describes exactly such a duplication.
- **An allele of two identities** for a statement, `g.[19_20=;31=]` for `c.4_6=`, which keeps what a transcript writer
  examined but turns a single change into an allele every caller of a projection would have to handle.

**Example** (exon 1 of `NM_J.1` ends at c.5; c.4 to c.6 are `AAA`; c.4 is g.19, c.5 g.20 and c.6 g.31 of `NC_J.1`, the
intron g.21 to g.30; exon 1 of `NM_R.1` ends at r.45):

| Input                     |      | Output                                                                                                                                                | Note                                     |
| :------------------------ | :--: | :---------------------------------------------------------------------------------------------------------------------------------------------------- | :--------------------------------------- |
| `NM_J.1:c.4_6del`         | `→`  | `NC_J.1:g.19_31del`                                                                                                                                   |                                          |
| `NM_J.1:c.5_6delinsGC`    | `→`  | `NC_J.1:g.20_31delinsGC`                                                                                                                              |                                          |
| `NM_J.1:c.4_6dup`         | `→`  | `NC_J.1:g.19_31dup`                                                                                                                                   | the intron copied with the bases         |
| `NM_J.1:c.4_6inv`         | `→`  | `NC_J.1:g.19_31inv`                                                                                                                                   | and turned round                         |
| `NM_J.1:c.4_6=`           | `→`  | `NC_J.1:g.19_31=`                                                                                                                                     | the intron's bases stated too            |
| `NM_J.1:c.4_6AAA=`        | `→`  | `NC_J.1:g.19_31=`                                                                                                                                     | the record's bases checked, not carried  |
| `NM_JD.1:c.4_6=`          | `→`  | `NC_J.1:g.19A>G`                                                                                                                                      | the record's G over the genome's A       |
| `NM_J.1:c.5_6insT`        | `→`  | `UnsupportedOperation`: "inserts at an exon junction … `NM_J.1:c.5_5+1insT` puts them at the start of the intron and `NM_J.1:c.6-1_6insT` at its end" |                                          |
| `NM_J.1:c.5_5+1insT`      | `→`  | `NC_J.1:g.20_21insT`                                                                                                                                  | at the start of the intron               |
| `NM_J.1:c.6-1_6insT`      | `→`  | `NC_J.1:g.30_31insT`                                                                                                                                  | at its end                               |
| `NM_J.1:c.4_5insT`        | `→`  | `NC_J.1:g.19_20insT`                                                                                                                                  | inside one exon                          |
| `NC_J.1:g.19_31dup`       | `→`  | `NM_J.1:c.4_6dup`                                                                                                                                     |                                          |
| `NC_J.1:g.19_31delinsAAA` | `→`  | `NM_J.1:c.4_6delinsAAA`                                                                                                                               | the intron deleted                       |
| `NC_J.1:g.21_30del`       | `→`  | `NM_J.1:c.5+1_6-1del`                                                                                                                                 | the same deletion, written in the intron |
| `NC_J.1:g.19_31=`         | `→`  | `NM_JD.1:c.4G>A`                                                                                                                                      |                                          |
| `NM_J.1:c.4_6=`           | *vs* | `NC_J.1:g.19_31=`                                                                                                                                     | Identity                                 |
| `NM_J.1:c.4_6=`           | *vs* | `NC_J.1:g.21_30del`                                                                                                                                   | Different                                |
| `NM_R.1:r.44_47del`       | `→`  | `UnsupportedOperation`: "spans an exon junction"                                                                                                      |                                          |
| `NM_R.1:c.44_47del`       | `→`  | projects, over the intron                                                                                                                             |                                          |

- **Agrees:** VariantValidator on the inversion: `NM_000546.6:c.73_76inv`, across the exon junction after TP53's c.74,
  is `NC_000017.11:g.7676402_7676522inv`, with the warning "spans at least one intron".
- **Differs:** VariantValidator projects `NM_000546.6:c.73_76=` to `NC_000017.11:g.7676404_7676520del`, the deletion of
  the intron, with no warning, and `NC_000017.11:g.7676403_7676521=` to `NM_000546.6:c.74_75delinsTGTGAG…TTTCAGA`, the
  two exonic bases with the intron's 117 between them; it projects the `c.` spelling of an `r.` change across an exon
  junction, with the same warning. biocommons not checked.
- **Spec (agrees; silent on a statement and an inversion across an exon junction):**
  [duplication](https://hgvs-nomenclature.org/stable/recommendations/DNA/duplication/), `c.720_991dup` from exon 8 to
  exon 10; [insertion](https://hgvs-nomenclature.org/stable/recommendations/DNA/insertion/), which inserts between two
  neighbouring positions; [RNA splicing](https://hgvs-nomenclature.org/stable/recommendations/RNA/splicing/), where exon
  skipping is an `r.` deletion across the exon junction, a change in the RNA.

<details>
<summary><strong>Tests asserting this choice (77)</strong></summary>

`rna_test::r_projects_to_the_genome_within_one_exon_only`, `::r_predicts_the_protein_like_c`,
`::an_r_change_across_the_junction_is_not_compared_with_its_c_spelling`,
`::an_r_change_across_the_junction_is_not_compared_with_the_genome_it_spans`,
`::an_r_allele_with_a_member_across_the_junction_is_refused_naming_it`,
`::an_r_change_across_the_junction_is_its_own_spelling`, `::an_r_change_across_the_junction_is_its_one_member_allele`,
`::an_r_change_across_the_junction_is_compared_with_the_protein_it_leaves`,
`::a_record_that_cannot_be_found_is_the_error_before_a_junction_refusal_in_either_order`,
`::a_record_that_cannot_be_found_beside_a_junction_change_is_the_error_in_either_order`,
`::a_base_the_record_lacks_beside_a_junction_change_is_the_error_in_either_order`,
`::two_junction_changes_are_refused_naming_one_in_either_order`;
`exon_junction_test::an_identity_across_the_junction_is_the_identity_of_the_genomic_range`,
`::on_the_minus_strand_an_identity_across_the_junction_is_the_identity_of_the_genomic_range`,
`::a_non_coding_identity_across_the_junction_is_the_identity_of_the_genomic_range`,
`::an_identity_stating_its_bases_across_the_junction_is_the_identity_of_the_genomic_range`,
`::an_identity_stating_bases_the_record_lacks_across_the_junction_is_a_mismatch`,
`::a_delins_of_the_records_bases_across_the_junction_replaces_the_genomic_range`,
`::an_identity_across_the_junction_where_the_record_differs_writes_the_records_base`,
`::a_duplication_across_the_junction_duplicates_the_genomic_range`,
`::on_the_minus_strand_a_duplication_across_the_junction_duplicates_the_genomic_range`,
`::an_inversion_across_the_junction_inverts_the_genomic_range`,
`::on_the_minus_strand_an_inversion_across_the_junction_inverts_the_genomic_range`,
`::a_deletion_across_the_junction_deletes_the_genomic_range`,
`::a_delins_across_the_junction_replaces_the_genomic_range`,
`::on_the_minus_strand_a_delins_across_the_junction_replaces_the_genomic_range`,
`::a_delins_of_bases_known_by_number_across_the_junction_replaces_the_genomic_range`,
`::an_insertion_at_the_junction_has_no_genomic_form`,
`::on_the_minus_strand_an_insertion_at_the_junction_has_no_genomic_form`,
`::a_non_coding_insertion_of_a_length_at_the_junction_has_no_genomic_form`,
`::an_insertion_across_the_junction_between_bases_that_are_not_neighbours_is_invalid`,
`::the_refusal_of_an_insertion_at_the_junction_names_its_spelling_at_each_end_of_the_intron`,
`::on_the_minus_strand_the_refusal_of_an_insertion_at_the_junction_names_its_spelling_at_each_end_of_the_intron`,
`::an_insertion_after_the_earlier_exons_last_base_projects_to_the_start_of_the_intron`,
`::an_insertion_before_the_later_exons_first_base_projects_to_the_end_of_the_intron`,
`::on_the_minus_strand_an_insertion_after_the_earlier_exons_last_base_projects_to_the_start_of_the_intron`,
`::on_the_minus_strand_an_insertion_before_the_later_exons_first_base_projects_to_the_end_of_the_intron`,
`::an_identity_ending_on_the_last_base_of_its_exon_projects`,
`::on_the_minus_strand_an_identity_starting_on_the_first_base_of_its_exon_projects`,
`::a_duplication_of_the_last_base_of_its_exon_projects`, `::an_insertion_inside_one_exon_projects`,
`::an_identity_across_the_junction_is_its_genomic_identity`,
`::an_identity_across_the_junction_is_not_the_deletion_of_the_intron`,
`::the_genomic_deletion_of_the_intron_written_over_the_exons_bases_is_its_projection`,
`::a_genomic_identity_over_the_intron_is_the_identity_of_the_transcript_range`,
`::a_genomic_identity_stating_the_intron_is_the_identity_of_the_transcript_range`,
`::a_genomic_delins_of_the_bases_there_over_the_intron_is_the_delins_of_the_transcript_range`,
`::on_the_minus_strand_a_genomic_identity_over_the_intron_is_the_identity_of_the_transcript_range`,
`::a_genomic_identity_over_the_intron_as_a_cis_member_is_the_identity_of_the_transcript_range`,
`::the_genomic_deletion_of_the_intron_written_over_the_exons_bases_is_the_delins_of_the_transcript_range`,
`::on_the_minus_strand_the_genomic_deletion_of_the_intron_written_over_the_exons_bases_is_the_delins_of_the_transcript_range`,
`::a_genomic_duplication_over_the_intron_is_the_duplication_of_the_transcript_range`,
`::on_the_minus_strand_a_genomic_inversion_over_the_intron_is_the_inversion_of_the_transcript_range`,
`::a_genomic_identity_over_the_intron_writes_the_genomes_base_where_the_record_differs`,
`::on_the_minus_strand_a_genomic_identity_over_the_intron_writes_the_genomes_base_where_the_record_differs`,
`::a_genomic_duplication_over_the_intron_where_the_record_differs_is_refused`,
`::the_genomic_deletion_written_over_the_intron_alone_is_carried_as_intronic`,
`::an_identity_across_the_junction_projected_to_the_genome_and_back_is_itself`,
`::a_deletion_across_the_junction_projected_to_the_genome_and_back_is_itself`,
`::a_duplication_across_the_junction_projected_to_the_genome_and_back_is_itself`,
`::an_inversion_across_the_junction_projected_to_the_genome_and_back_is_itself`,
`::a_delins_across_the_junction_projected_to_the_genome_and_back_is_itself`,
`::on_the_minus_strand_an_identity_across_the_junction_projected_to_the_genome_and_back_is_itself`,
`::on_the_minus_strand_a_duplication_across_the_junction_projected_to_the_genome_and_back_is_itself`,
`::on_the_minus_strand_an_inversion_across_the_junction_projected_to_the_genome_and_back_is_itself`,
`::a_duplication_across_the_junction_where_the_record_differs_duplicates_the_records_reading`,
`::on_the_minus_strand_a_duplication_across_the_junction_where_the_record_differs_duplicates_the_records_reading`,
`::a_statement_across_the_junction_over_a_genome_base_the_record_lacks_deletes_it`,
`::a_genomic_statement_over_the_intron_and_a_base_the_record_lacks_inserts_it`,
`::a_statement_across_the_junction_over_a_record_base_the_genome_lacks_inserts_it`,
`::a_range_across_the_junction_ending_on_a_record_base_the_genome_lacks_is_refused`,
`::on_the_minus_strand_a_deletion_across_the_junction_projected_to_the_genome_and_back_is_itself`,
`::on_the_minus_strand_a_delins_across_the_junction_projected_to_the_genome_and_back_is_itself`;
`cis_projection_test::a_member_stating_bases_across_a_junction_states_the_genomic_range`,
`::a_member_inserting_at_a_junction_fails_the_allele`;
`cis_phased_test::an_insertion_on_an_exon_junction_read_on_the_genome_fails_its_member`;
`rna_across_a_junction_has_a_protein_but_no_genomic_form` (property).

</details>

______________________________________________________________________

### No normalisation before projecting

> **weaver projects the change where it is written; shifting it is the caller's decision.**

Normalisation is available separately, as `normalize_variant`.

**Example** (SHANK3, record C over a genomic T):

| Input                      |     | Output                             | Note                                    |
| :------------------------- | :-: | :--------------------------------- | :-------------------------------------- |
| `NM_001372044.2:c.1568dup` | `→` | `NC_000022.11:g.50697558delinsCC`  | weaver, at the position given           |
|                            | `→` | `c.1569dup` first, then the genome | VariantValidator, reporting the automap |

- **Differs:** VariantValidator 3'-shifts on the transcript first and reports the automapping.
- **Spec (silent):** none; the [3' rule](https://hgvs-nomenclature.org/stable/recommendations/general/) says how to
  write a change, not that a tool must rewrite what it is given.

<details>
<summary><strong>Tests asserting this choice (1)</strong></summary>

`projection_reference_real_test::real_records_that_differ_from_the_genome_project_to_the_targets_bases` (positions come
back as given).

</details>

______________________________________________________________________

### Gapped exons are projected locally

> **Where an exon aligns to the genome with insertions and deletions, weaver projects through the exon's CIGAR and
> writes a local edit.**

**Example** (SHANK3, whose exon alignment is heavily gapped):

| Input                      |     | Output                                             | Note             |
| :------------------------- | :-: | :------------------------------------------------- | :--------------- |
| `NM_001372044.2:c.1568dup` | `→` | `NC_000022.11:g.50697558delinsCC`                  | weaver           |
|                            | `→` | `NC_000022.11:g.50695049_50697558delins…` (2.5 kb) | VariantValidator |

- **Differs:** VariantValidator falls back to a whole-region delins on heavily gapped exons.
- **Spec (silent):** none.

<details>
<summary><strong>Tests asserting this choice (2)</strong></summary>

`projection_reference_real_test::real_records_that_differ_from_the_genome_project_to_the_targets_bases` (the SHANK3 dup
case); `src/transcript_mapper.rs::test_g_to_n_cigar`.

</details>

______________________________________________________________________

### A transcript base the genome lacks projects as an insertion

> **When an exon alignment contains unaligned bases (`I` or `D` in its CIGAR), any edit touching those bases is
> projected over the entire unaligned run between its flanking aligned bases.**

- **Transcript to genome (`I` in CIGAR):** A transcript base with no genome counterpart has no genomic position of its
  own. Because the genome can describe only the whole run of such bases, an edit touching the run is written over all of
  it: the genome gets the run, as changed, inserted between its flanking bases.
- **Genome to transcript (`D` in CIGAR):** A genome base the transcript lacks has no transcript index, so a genomic edit
  touching a `D` run is written on the transcript over the whole run between its flanking bases.
- **At the edge of an exon's alignment:** Where a soft-clipped end is supplied as a leading or trailing `I`, or a `D`
  opens or closes the alignment, there is no flanking pair and projecting it is a `ValidationError`. An intronic offset
  from such an exon counts from the end of its genomic span
  ([An intronic offset counts from an exon border](#an-intronic-offset-counts-from-an-exon-border)).

Such a base has no genomic substitution equivalent. Placing it on a neighbouring genome base, as the alignment-mapper
weaver descends from does, silently replaces the written base with the neighbour's. Inserting only the changed base
loses where in the run the change was and, read on any other transcript, is a frameshift the record never had. Carrying
the whole run makes the projected genomic description, applied to the genome, reproduce the record's exon with the
change: the two descriptions are one allele.

**Example** (`TX_GAP3.1` is one exon on `NC_000099.1:g.11_40` whose CIGAR is `15=3I15=`: the record reads `C TCG A` over
n.15_19 where the genome reads `CA` over g.25_26; `TX_CLIP.1` has its first five bases clipped, CIGAR `5I20=`;
`TX_DEL.1` has CIGAR `15=1D14=`, lacking the genome's A at g.26 between its c.15 and c.16):

| Input                   |     | Output                       | Note                                                    |
| :---------------------- | :-: | :--------------------------- | :------------------------------------------------------ |
| `TX_GAP3.1:n.17C>A`     | `→` | `NC_000099.1:g.25_26insTAG`  | the run, as changed, where the run is                   |
| `TX_GAP3.1:n.17del`     | `→` | `NC_000099.1:g.25_26insTG`   |                                                         |
| `TX_GAP3.1:n.16_18del`  | `→` | `NC_000099.1:g.25=`          | the genome already lacks the run                        |
| `TX_GAP3.1:n.15_17del`  | `→` | `NC_000099.1:g.25C>G`        | a flank and part of the run                             |
| `TX_GAP3.1:n.15_16insA` | `→` | `NC_000099.1:g.25_26insATCG` | an insertion beside the run carries it                  |
| `TX_GAP3.1:n.15C>G`     | `→` | `NC_000099.1:g.25C>G`        | the flanking bases do not touch the run                 |
| `TX_CLIP.1:n.1G>C`      | `→` | `ValidationError`            | no flanking pair; nothing places it                     |
| `NC_000099.1:g.26A>G`   | `→` | `TX_DEL.1:c.15_16insG`       | the other direction: the run, as changed, on the record |

- **Differs:** biocommons hgvs places the base on the flanking genome base (the one before as a start, the one after as
  an end) and flags the interval uncertain; its projected substitution then names the neighbour's base.
- **Differs (inside a run):** VariantValidator inserts only the changed base. IGFBP2 `NM_000597.2` has nine bases,
  c.45_53, that GRCh38 lacks; `c.47C>T` and `c.51G>A` both become `NC_000002.12:g.216633567_216633568insT` and `…insA`,
  and `c.49del` becomes `…insTG`, two of the eight bases that remain. HTT `NM_002111.8:c.54G>T`, in its six-base run
  c.52_57, is likewise `NC_000004.12:g.3074876_3074877insT`.
- **Agrees (beside a run, and the whole run):** VariantValidator writes `NM_000597.2:c.45_53del` as
  `g.216633564_216633569=` and carries the run for an edit beside it: `c.53_54insA` is
  `g.216633576_216633577insAGCCGCTGCT`. It also carries the run for the flanking bases themselves (`c.44C>T` is
  `g.216633567delinsTGCCGCTGCT`), which weaver does not: a flanking base is aligned and does not touch the run.
- **Spec (silent):** none; the nomenclature does not address transcript–genome alignment gaps.

<details>
<summary><strong>Tests asserting this choice (3)</strong></summary>

`gapped_exon_test` (every row above, in both directions, through n. and c., on both strands);
`src/transcript_mapper.rs::a_base_the_genome_lacks_occupies_an_empty_range_between_its_neighbours`,
`::test_g_to_n_cigar`.

</details>

______________________________________________________________________

### A repeat is projected as its whole run

> **A repeat is widened to the full run of its unit on the source before projecting, and the target counts its own run:
> copies the target reads beyond the source's run are added to the count, unless the run continues over a base the
> source does not share, where the change is written over the source's run alone; and a transcript run that crosses an
> exon junction is refused in either direction.**

A repeat's count is the total number of units in the run read 3' from its first base, on the sequence it is written on.
That run is not always the same on the other sequence. On the minus strand the genome reads the run from the
transcript's 3' end towards its 5' end, so where the bases before the written start continue the run, the genome counts
them too; on either strand an intron can continue a run that ends at an exon's edge. Carrying `[3]` across unchanged
would then describe a different change. So weaver widens the repeat to its run on the source (stating the unit, so an
unstated one keeps the bases its range named), and on the target adds the copies its own run holds beyond that range,
which the change leaves alone. At an intronic position the transcript has no bases of its own, so on the minus strand
weaver reads the transcript's run on the genome in the transcript's sense, downwards, and then the genome's upwards in
the same way. So whether a run continues past an exon's edge depends on how the repeat is written: one whose ends are
both exonic counts the record's run, one with an intronic or flanking end counts the genome's, where its bases are.
Where the target's bases over the run are not the source's, the edit is the minimal one, as
[for any projection](#a-projection-states-the-bases-of-the-target), and a count known only as a range is refused because
it has no single alternate there. The target's run can also continue past the source's over a base the source does not
share: one the two hold differently, one only the target holds, or one beside a base only the source holds. A count on
the target would count that base, and the count projected back would write the target's base over the source's: on a
record holding A where the genome holds G after two A, `g.14A[3]` as `c.4_6A[4]` projects back as `g.16delinsAA`.
Stopping the count at that base does not help, since `c.4_5A[3]` still counts the record's whole run, which makes no
change. So the change is written over the source's run alone, as a deletion of the copies it removes, a duplication of
the copies it adds, or, where it adds more than the run holds, an insertion between two of the run's own bases, or, for
a run of one base, between it and a copy before it that both sequences share; a count known only as a range is refused.
These are deliberately not the record's 3' form: normalised on the record, `NM_DIFF.1:c.5dup` is `c.6dup`, which
duplicates the base the two sequences hold differently and projects as `g.16delinsAA`, a different change. A transcript
run that crosses an exon junction is refused, whichever side the repeat is written on: copies added to or removed from
it could go on either side of the intron, so a `c.` count over it has no single place on the genome, and a genomic
repeat whose run the next exon continues, or whose run crosses an intron from one exon into the next, would be written
as that `c.` count. A genomic run read on in the transcript's sense past a base the record lacks or holds differently is
refused for the same reason as a count over it. Counting only the copies within the starting exon would answer instead,
at the price of a `c.` count that is not the transcript's total, which the specification defines it to be.

**Example** (`NC_REP.1` is `TTTTT GCCATT GCCATT GCCATT AAAAA…`; `NM_REP_MINUS.1` reads it on the minus strand, where the
run is `AATGGC` from c.78. `NM_REV.1` is `ATGAAACAGCAGCAGTTCTAAGG` on the minus strand of `NC_000099.1`, c.4_6 `AAA` at
g.28_30; `NM_EDGE.1`'s exon 1 ends `GTGT` and its intron opens `GT`; `NM_INT.1` is on the minus strand with c.6+4_7-5
`AAAA` at g.23_26; `NM_MIR.1` is on the minus strand of `NC_000084.1`, where g.18_26 is nine T, c.7, an intron of five
and c.4_6; `NM_DIFF.1` is `NM_REV.1`'s sequence on the plus strand of `NC_000096.1`, its c.4_6 `AAA` over a genomic
`AAG` at g.14_16; `NM_GAPI.1` aligns `ATGAAATGACC` to `NC_000091.1` as `5M1I5M`, the genome lacking c.6, the last A of
the run c.4_6):

| Input                          |     | Output                            | Note                                               |
| :----------------------------- | :-: | :-------------------------------- | :------------------------------------------------- |
| `NM_REP_MINUS.1:c.78AATGGC[4]` | `→` | `NC_REP.1:g.6_23GCCATT[4]`        | the whole run, in plus-strand orientation          |
| `NC_REP.1:g.6GCCATT[4]`        | `→` | `NM_REP_MINUS.1:c.78_95AATGGC[4]` |                                                    |
| `NM_REV.1:c.5A[3]`             | `→` | `NC_000099.1:g.28_30T[4]`         | two A become three; the genome's run has `c.4` too |
| `NC_000099.1:g.29T[3]`         | `→` | `NM_REV.1:c.4_6A[4]`              | and the other way round                            |
| `NM_REV.1:c.5A[(3_5)]`         | `→` | `NC_000099.1:g.28_30T[(4_6)]`     |                                                    |
| `NM_EDGE.1:c.6GT[3]`           | `→` | `NC_000097.1:g.16_21GT[4]`        | the intron continues the run                       |
| `NM_INT.1:c.6+5A[4]`           | `→` | `NC_000094.1:g.23_26T[5]`         | three A become four, read in the intron            |
| `NC_000094.1:g.25T[4]`         | `→` | `NM_INT.1:c.6+4_7-5A[6]`          |                                                    |
| `NM_EDGE.1:c.7TG[3]`           | `→` | `UnsupportedOperation`            | the run crosses the exon junction after `c.9`      |
| `NC_000095.1:g.15A[3]`         | `→` | `UnsupportedOperation`            | NM_JX.1's run of A carries on into exon 2          |
| `NC_000084.1:g.18T[10]`        | `→` | `UnsupportedOperation`            | the genome's run crosses NM_MIR.1's intron         |
| `NC_000096.1:g.14A[3]`         | `→` | `NM_DIFF.1:c.5dup`                | the record's A at `c.6` is not the genome's        |
| `NC_000096.1:g.14A[5]`         | `→` | `NM_DIFF.1:c.4_5insAAA`           | more copies than the run holds                     |
| `NC_000096.1:g.15A[3]`         | `→` | `NM_DIFF.1:c.4_5insAA`            | a run of one base, after the shared `c.4`          |
| `NC_000096.1:g.14A[(2_3)]`     | `→` | `UnsupportedOperation`            |                                                    |
| `NC_000091.1:g.14A[3]`         | `→` | `NM_GAPI.1:c.5dup`                | the genome lacks `c.6`                             |

- **Others:** not checked.
- **Spec (agrees; differs on the 3' rule):**
  [repeated sequences](https://hgvs-nomenclature.org/stable/recommendations/DNA/repeated/): the count is the total
  number of units in the run. Silent on a run that crosses an exon junction. The edits written over the source's run
  alone, where the target's run goes on over a base the source does not share, depart from the
  [3' rule](#shift-3-cyclically-over-repeats): shifted 3' on the target, each would take in that base and project as a
  different change. `NM_DIFF.1:c.5dup` would be `c.6dup`, `NM_DIFF.1:c.4_5insAAA` `c.4_6dup`,
  `NM_CAGD.1:c.7_8insAGCAGCAGC` `c.7_15dup`, and `NM_GAPI.1:c.5dup` `c.6dup`.

<details>
<summary><strong>Tests asserting this choice (7)</strong></summary>

`transcript_coordinates_test::repeat_on_the_minus_strand_projects_to_its_whole_run`; `repeat_projection_test` (every row
above, the minimal edit over a base the genome does not share, and the runs the genome continues past the record's);
`a_coding_repeat_does_to_the_genome_what_it_does_to_the_transcript`,
`a_genomic_repeat_projected_to_the_transcript_is_the_same_change`,
`an_intronic_repeat_does_to_the_genome_what_it_does_to_the_pre_mrna`,
`a_genomic_repeat_projected_to_a_record_that_differs_from_the_genome_is_the_same_change`,
`a_coding_repeat_on_a_record_that_differs_from_the_genome_projects_back_to_the_same_change` (properties).

</details>

______________________________________________________________________

### A position outside every exon is an error

> **A transcript position projects through the exon structure only; projecting a position past the last exon is a
> `PositionOutsideSequenceError` naming the transcript and its length, not an extrapolated coordinate.** A `c.` or `n.`
> position past the record's end, with an intronic offset or without, is that error from every operation that reads it
> ([A position past the end of its sequence is an error](#a-position-past-the-end-of-its-sequence-is-an-error)); one
> before the first base is a `ValidationError`, which, unlike that error, can name a position before index 0.

A silently extrapolated coordinate is wrong without saying so.

**Example** (`NM_PLUS10.1` is one exon of 100 bases; c.\*60 is its last base):

| Input                  |     | Output                                                                    |
| :--------------------- | :-: | :------------------------------------------------------------------------ |
| `NM_PLUS10.1:c.*60T>A` | `→` | projects                                                                  |
| `NM_PLUS10.1:c.*61A>G` | `→` | `PositionOutsideSequenceError`, from c_to_g and to_spdi_unambiguous alike |

- **Differs:** biocommons extrapolates in some paths.
- **Spec (agrees):** [numbering](https://hgvs-nomenclature.org/stable/background/numbering/): "it is not allowed to
  describe variants in nucleotides beyond the boundaries of a reference sequence".

<details>
<summary><strong>Tests asserting this choice (2)</strong></summary>

`transcript_coordinates_test::a_position_in_no_exon_is_an_error_not_an_extrapolation`;
`transcript_coordinates_round_trip` (property) covers every in-exon position.

</details>

______________________________________________________________________

### An open CDS end numbers no position

> **A transcript whose CDS runs off one end of its record has no start or stop codon there. A position numbered from
> that end — `c.N` and `c.-N` from an open 5' end, `c.*N` from an open 3' end — is an error in either direction of
> projection, as is a protein consequence that needs a base the record does not carry.**

The provider says so with `cds_start_open` and `cds_end_open` on the transcript model. Without them a publisher's open
CDS can only be given as whole, which numbers from a codon the record does not carry, or withheld, which reads every
`c.` name as non-coding. With a 5' end open no change is predicted in `p.`, since the frame is a fact about the missing
start; the statements, which name no position, still predict theirs: `c.=`, `r.=` and `r.(=)` give `p.(=)`
([below](#the-whole-transcript-unchanged-is-a-statement-not-a-change)), `r.0` gives `p.0?`, and `r.spl` and `r.?` give
`p.?`.

With a 3' end open the record holds every base of every whole codon it carries, the last one included, so a change
inside them is predicted, and only an answer that needs a base past the last whole codon is refused. Three kinds of
answer need one. A change or an insertion past that codon names a residue the record does not hold whole. A frameshift
reads its new frame to the end of the record, and a lost stop reads on; either is answered only if a new stop turns up
in the bases the record carries, and a frameshift is refused even where the residues it reaches in the record are
unchanged, since the frame past them is not. And an in-frame change whose protein, after the 3' shift HGVS asks for,
reaches past the last residue is refused, because the unseen next residue could repeat the one it moves onto: deleting
the last residue, duplicating it, or inserting a copy of it before it. Whether the change reaches that far is read from
the protein sequences, not from where the `c.` change is written, so deleting codon 4 of `MKLAA` is refused although
codon 4 is not the last: shifted 3', it is the deletion of Ala5. A substitution, a silent change or a nonsense change in
the last codon reads nothing past it, and is predicted. With no stop declared, an in-frame TGA is selenocysteine, as it
is before the reference stop, and the protein ends at the first other stop codon in frame, if the record carries one.

A cis allele is held to the same rule as the change its members make together, and as each change it is finally written
as, after the changes whose descriptions meet are joined: `c.[5C>T;28_30del]` is refused for the deletion of the last
residue, while on `MAEQPLGGGG` the deletion of codon 7, which alone shifts to the last Gly, meets the change to Gly10
and the two are one delins that needs nothing past the record. `predicted_protein` and the comparison of a coding change
with a `p.` description follow `c_to_p`.

**Example** (`NM_FRAG.1` carries ten codons, `ATG GCT GAA CAA CCA CTT TCT GAA GCT GGA`, MAEQPLSEAG, and nothing more;
`NM_SHUT.1` is the same codons followed by TAA; `NM_GLYFRAG.1` carries MAEQPLGGGG and `NM_SECFRAG.1` MUAEQPLSEG, both
open at the 3' end; `NM_OPEN3.1` and `NM_OPEN5.1` carry a CDS whose 3' and 5' end the record does not hold):

| Input                             |     | Output                                 | Note                                         |
| :-------------------------------- | :-: | :------------------------------------- | :------------------------------------------- |
| `NM_FRAG.1:c.29G>A`               | `→` | `NP_FRAG.1:p.(Gly10Glu)`               | the last codon, every base of it carried     |
| `NM_FRAG.1:c.30A>G`               | `→` | `NP_FRAG.1:p.(Gly10=)`                 |                                              |
| `NM_FRAG.1:c.28G>T`               | `→` | `NP_FRAG.1:p.(Gly10Ter)`               |                                              |
| `NM_FRAG.1:c.25_27del`            | `→` | `NP_FRAG.1:p.(Ala9del)`                | Gly10 follows, so the shift stops at Ala9    |
| `NM_FRAG.1:c.28_30del`            | `→` | `ValidationError`                      | the next residue could be Gly                |
| `NM_SHUT.1:c.28_30del`            | `→` | `NP_SHUT.1:p.(Gly10del)`               | the stop follows                             |
| `NM_FRAG.1:c.28_30dup`            | `→` | `ValidationError`                      |                                              |
| `NM_FRAG.1:c.5del`                | `→` | `ValidationError`                      | the new frame meets no stop in the record    |
| `NM_FRAG.1:c.29_30insT`           | `→` | `ValidationError`                      | Gly10 stays Gly, the frame after it does not |
| `NM_FRAG.1:c.14dup`               | `→` | `NP_FRAG.1:p.(Leu6ThrfsTer3)`          | it meets one at codon 8                      |
| `NM_FRAG.1:c.[5C>T;29G>A]`        | `→` | `NP_FRAG.1:p.[(Ala2Val;Gly10Glu)]`     |                                              |
| `NM_FRAG.1:c.[5C>T;30A>G]`        | `→` | `NP_FRAG.1:p.(Ala2Val)`                |                                              |
| `NM_FRAG.1:c.[5C>T;28_30del]`     | `→` | `ValidationError`                      |                                              |
| `NM_GLYFRAG.1:c.[19_21del;29G>A]` | `→` | `NP_GLYFRAG.1:p.(Gly9_Gly10delinsGlu)` |                                              |
| `NM_SECFRAG.1:c.8C>T`             | `→` | `NP_SECFRAG.1:p.(Ala3Val)`             | after a TGA, read as selenocysteine          |
| `NM_OPEN3.1:c.*1G>T`              | `→` | `ValidationError`                      | no stop codon to number from                 |
| `NM_OPEN5.1:c.1A>T`               | `→` | `ValidationError`                      | no start codon to number from                |
| `NM_OPEN5.1:c.*1G>T`              | `→` | `NC_…:g.33G>T`                         | the stop codon is there                      |
| `NM_OPEN5.1:n.3A>T`               | `→` | `NC_…:g.3A>T`                          | n. numbering needs no codon                  |

- **Agrees:** MaveDB, whose protein-fragment targets are served this way, on a change in the last codon, checked over
  its score sets: `c.101G>A` on a 34-codon target (urn:mavedb:00000002-a-1) is `p.Arg34His`.
- **Differs:** MaveDB names the deletion of a fragment's last residue, `p.Glu100del` for `c.298_300del` on a 100-codon
  target (urn:mavedb:00000093-a-1), where weaver refuses it, since the residue after it is not in the record.
- **Not checked:** biocommons, VariantValidator.
- **Spec (agrees; silent on a consequence that needs a residue the record lacks):**
  [numbering](https://hgvs-nomenclature.org/stable/background/numbering/): `c.` positions are numbered from the A of the
  start codon and `c.*` from the stop; neither is defined without the codon. The 3' rule
  ([general recommendations](https://hgvs-nomenclature.org/stable/recommendations/general/)) places a deletion or
  duplication on the residue furthest 3'; which that is, past the record's end, the record does not say.

<details>
<summary><strong>Tests asserting this choice (13)</strong></summary>

`open_cds_test` (every row above, the `g.` to `c.` direction,
`::a_3_open_cds_deleting_a_residue_whose_3_prime_spelling_reaches_its_last_is_refused`,
`::a_3_open_cds_leaves_the_residues_of_an_allele_inside_it`,
`::a_3_open_cds_allele_is_equivalent_to_the_protein_allele_it_predicts`,
`::a_3_open_cds_allele_that_needs_a_base_past_it_is_judged_against_no_protein`,
`::a_3_open_cds_refuses_a_frameshift_after_a_selenocysteine`,
`::a_3_open_cds_refuses_losing_a_stop_its_record_carries_with_no_stop_after`,
`::a_3_open_cds_refuses_a_delins_losing_a_stop_its_record_carries_from_the_residue_before`,
`::a_3_open_cds_allele_with_a_5_utr_member_is_an_unknown_change`,
`::a_3_open_cds_predicts_a_change_to_its_start_codon_as_unknown_from_met1`); `tests/test_open_cds.py`.

</details>

______________________________________________________________________

### Intronic positions are carried as given

> **An intronic edit has no transcript base, so it is kept as written: projected to the genome it is carried across, and
> normalisation leaves it where it is. The bases it writes are read on the genome, on the transcript's strand
> ([below](#a-written-base-the-reference-lacks-is-an-error)).**

**Example** (`NM_SPLICED.1`, whose intron is genome\[50..60) on `NC_D.1`, where g.53 is A):

| Input                                     |     | Output                        | Note                    |
| :---------------------------------------- | :-: | :---------------------------- | :---------------------- |
| `NC_D.1:g.53A>G`                          | `→` | `NM_SPLICED.1:c.40+3A>G`      | carried as given        |
| `NM_SPLICED.1:c.40+3A>G`                  | `→` | `NC_D.1:g.53A>G`              | and back                |
| `normalize` `NM_PLUS10.1:c.*60_*60+1insA` | `→` | `NM_PLUS10.1:c.*60_*60+1insA` | unchanged, not an error |
| `normalize` `NM_MINUS10.1:c.*60+5del`     | `→` | `NM_MINUS10.1:c.*60+5del`     |                         |

- **Others:** not checked.
- **Spec (differs):** the [general](https://hgvs-nomenclature.org/stable/recommendations/general/) recommendations say
  "the 3'rule applies to ALL descriptions (genome, gene, transcript, and protein) of a given variant", excepting only
  "deletions/duplications around exon/exon junctions using **c.** or **n.** reference sequences", and the
  [numbering](https://hgvs-nomenclature.org/stable/background/numbering/) page's NOTE says that exception "does not
  apply to a deletion/duplication around exon/intron and intron/exon junctions with identical nucleotides flanking the
  junction". The [deletion](https://hgvs-nomenclature.org/stable/recommendations/DNA/deletion/) page shifts across both
  borders: `LRG_199t1:c.1704+1del`, not `c.1704del`, at an exon/intron border, and `LRG_199t1:c.1813del`, not
  `c.1813-1del`, at an intron/exon one. weaver normalises a transcript description on the spliced transcript, which has
  no intron bases, so it shifts nothing into or out of an intron; an intronic edit stays where it is written and an
  exonic one stops at the last base of its exon. Both spellings name the same genomic change, so equivalence is
  unaffected; the written form is the departure, tracked in
  [#87](https://github.com/populationgenomics/hgvs-weaver/issues/87).

<details>
<summary><strong>Tests asserting this choice (3)</strong></summary>

`projection_reference_test::an_intronic_position_has_no_transcript_base_to_re_read`;
`transcript_coordinates_test::normalize_leaves_intronic_coding_variants_as_written`;
`intron_offsets_agree_from_either_exon` (property).

</details>

______________________________________________________________________

### An intronic offset counts from an exon border

> **An offset `+k` counts from the last base of an exon and `-k` from the first, and the transcript's first and last
> bases count outward, upstream and downstream of it. An offset from any other base, or one counting past the end of its
> intron into the next exon, names a position the transcript does not have: projection, normalisation, the protein
> consequence, SPDI and VRS refuse it with a `PositionOutsideSequenceError` (`NotAnExonBorder` or `OffsetPastIntron` in
> Rust), and `validate` answers false. The border is the exon's border on the transcript, so in a gapped exon it is the
> exon's last transcript base, wherever the exon's genomic span ends; the offset counts from the end of that span.**

Read as "k bases along the genome from c.N", an offset from a base inside an exon lands on another base of that exon: a
description numbered against one exon structure validates against a base it never named. An intronic description is
evidence of the structure it was numbered against — `c.782-2` holds only on a transcript with an exon starting at c.782
— and that evidence is what a caller testing several candidate transcripts needs. `validate` answers false rather than
raising for the reason it does for a position past the end
([A position past the end of its sequence is an error](#a-position-past-the-end-of-its-sequence-is-an-error)): the
description is well formed, and another transcript may have the border it names. An offset past the end of its intron
lands on a base of the next exon, which has a spelling of its own; the intron is the genome between the two exons'
genomic spans.

An exon's alignment can begin or end with a base only one sequence has: a transcript base the genome lacks, or a genome
base the transcript lacks. The border base then has no genome base of its own beside the intron, or has one the
transcript skips. Counting from the end of the exon's genomic span gives the first intron base either way: `c.18+1`
after an exon whose last base the genome lacks is the base after the span, as is `c.16+1` after an exon whose span runs
one base past its last transcript base, where counting from that base would land on the skipped genome base. It is also
how a genomic position in the intron is numbered on the transcript, so a projection from the genome reads back.

HGVS does not allow a change beyond a transcript's ends to be described on that transcript. weaver still reads `c.-N-k`
from the first base and `c.*N+k` from the last as positions upstream and downstream, as it writes a genomic position
there when projecting to the transcript; this entry does not change that. Having no neighbouring exon, such an offset
has no intron to stay inside, and is bounded only by the genome's ends. An offset from a base the transcript does not
have is refused as that base is: past the last base, a `PositionOutsideSequenceError` and `validate` false; before the
first, a `ValidationError`
([A position past the end of its sequence is an error](#a-position-past-the-end-of-its-sequence-is-an-error)).

**Example** (`NM_B.1` has three exons, c.-3 to c.7, c.8 to c.17 and c.18 to c.\*3; `NR_GAP.1`'s second exon lacks one
base of its genomic span, so it carries n.11 to n.19 and the third exon starts at n.20; `NM_GI.1`'s second exon, on
g.31_40, ends with a base the genome lacks, c.18, and `NM_GD.1`'s, on the same span, lacks its last genome base, so it
ends at c.16):

| Input                               |     | Output                         | Note                                                     |
| :---------------------------------- | :-: | :----------------------------- | :------------------------------------------------------- |
| `validate` `NM_B.1:c.8-1del`        | `→` | `true`                         |                                                          |
| `validate` `NM_B.1:c.9-1del`        | `→` | `false`                        | `c.9` is inside exon 2                                   |
| `c_to_g   NM_B.1:c.9-1del`          | `→` | `PositionOutsideSequenceError` | not the genomic base of `c.8`                            |
| `validate` `NM_B.1:c.8+1del`        | `→` | `false`                        | +k counts from an exon's last base                       |
| `validate` `NM_B.1:c.17+11del`      | `→` | `false`                        | intron 2 is `g.41` to `g.50`; `g.51` is `c.18`           |
| `normalize` `NM_B.1:c.(6+1_8-1)del` | `→` | `PositionOutsideSequenceError` | an uncertain range is read for its ends too              |
| `validate` `NM_B.1:c.-3-1del`       | `→` | `true`                         | upstream of the transcript's first base                  |
| `validate` `NM_B.1:c.-2-1del`       | `→` | `false`                        |                                                          |
| `validate` `NM_B.1:c.*3+1del`       | `→` | `true`                         | downstream of its last                                   |
| `validate` `NM_B.1:c.*4+1del`       | `→` | `false`                        | `c.*4` is past the transcript, as for `c.*4del`          |
| `validate` `NR_GAP.1:n.19+1del`     | `→` | `true`                         |                                                          |
| `validate` `NR_GAP.1:n.20+1del`     | `→` | `false`                        | `n.20` starts exon 3                                     |
| `c_to_g   NM_GI.1:c.18+1del`        | `→` | `NC_B.1:g.41del`               | `c.18` is a base the genome lacks; exon 2 ends at `g.40` |
| `c_to_g   NM_GD.1:c.16+1del`        | `→` | `NC_B.1:g.41del`               | not `g.40`, the genome base the transcript lacks         |

- **Others:** not checked.
- **Spec (agrees; differs on the transcript's flanks):**
  [numbering](https://hgvs-nomenclature.org/stable/background/numbering/): "nucleotides at the 5' end of an intron are
  numbered relative to the last nucleotide of the directly upstream exon, followed by a `+`", and those at the 3' end
  "relative to the first nucleotide of the directly downstream exon, followed by a `-`"; it is "not allowed to describe
  variants in nucleotides beyond the boundaries of a transcript reference sequence, using that transcript reference
  sequence", which weaver does not enforce.

<details>
<summary><strong>Tests asserting this choice (14)</strong></summary>

`exon_border_offset_test::validate_answers_false_for_an_offset_before_a_base_inside_an_exon`,
`::c_to_g_refuses_an_offset_from_a_base_inside_an_exon`,
`::validate_answers_false_for_an_offset_after_the_first_base_of_an_exon`,
`::an_offset_after_the_first_base_past_a_gapped_exon_is_refused`,
`::normalize_refuses_an_uncertain_range_with_a_start_offset_from_inside_an_exon`,
`::validate_answers_false_for_an_offset_past_the_end_of_its_intron`,
`::validate_answers_false_for_an_offset_from_a_base_past_the_transcripts_end`,
`::an_offset_after_an_exon_ending_in_a_base_the_genome_lacks_counts_from_the_exons_genome_end`,
`::an_offset_after_an_exon_the_genome_runs_past_counts_from_the_exons_genome_end` (the rows above), and the file's other
tests: normalisation, `c_to_p`, `to_spdi`, a range, the minus strand, `n.` and `r.`, an exon starting with a base the
genome lacks, and a range from the genome into the intron after an edge gap, read back;
`tests/test_api.py::test_an_offset_from_a_base_inside_an_exon_raises_position_outside_sequence_error`.

</details>

______________________________________________________________________

### Mitochondrial and RNA descriptions share the DNA machinery

> **`m.` is `g.` on the mitochondrial genome; `r.` is `c.` or `n.` in RNA letters.**

`m.` and `g.` differ only in the letter they are written with: normalisation, SPDI, validation and equivalence are
shared. Every `r.` operation is a projection to the `c.` (coding transcript) or `n.` (non-coding) spelling and back,
except that a change across an exon junction is refused on the genome, by projection and by equivalence, where its `c.`
spelling [projects over the intron](#a-range-across-an-exon-junction-is-the-genomic-range); the statements `r.0`,
`r.spl`, `r.?` and `r.(=)` project to `p.0?`, `p.?`, `p.?` and `p.(=)`.

`r.(?)` is a statement of its own, not `r.?` predicted: its parentheses belong to the statement, where those of `r.(=)`
mark a prediction. The uncertain page reads it as "RNA was not analysed but … no changes on the RNA level are expected
other than those simply derived from the change on the DNA level", and the deletion page pairs it with that change's own
consequence, `c.1521_1523del r.(?) p.(Phe508del)`. It says the RNA follows a DNA change it does not carry, so weaver
gives it no protein consequence (`r_to_p` is an `UnsupportedOperation`, where `r.?` gives `p.?`), and in equivalence it
is the same as itself and different from `r.?`, alone or among the members of a cis allele. Of the RNA statements only
`r.(=)` is written as a prediction, so a dict that marks `r.?` predicted is refused rather than read as `r.(?)`.

**Example:**

| Input                                   |      | Output                                                               | Note                                      |
| :-------------------------------------- | :--: | :------------------------------------------------------------------- | :---------------------------------------- |
| `normalize` `NC_TEST.1:m.1012_1013insT` | `→`  | `NC_TEST.1:m.1012dup`                                                | as g. would, written back as m.           |
| `NM_R.1:r.-3_5delinsuu`                 | `⇄`  | `NM_R.1:c.-3_5delinsTT`                                              |                                           |
| `NR_R.1:r.10c>g`                        | `⇄`  | `NR_R.1:n.10C>G`                                                     |                                           |
| `NM_R.1:r.(10c>g)`                      | `→`  | `NM_R.1:c.10C>G`                                                     | the prediction flag is dropped on the way |
| `NM_R.1:r.spl`                          | `→`  | `NP_R.1:p.?`                                                         |                                           |
| `NM_R.1:r.0`                            | `→`  | `NP_R.1:p.0?`                                                        |                                           |
| `NM_W.1:r.(?)`                          | `→`  | p.: an error; the protein follows the DNA change, not this statement |                                           |
| `NM_W.1:r.(?)`                          | *vs* | `NM_W.1:r.?`                                                         | Different                                 |

- **Differs:** VariantValidator accepts `r.` in exons but rejects `r.*10`, intronic `r.`, `r.spl` and `r.0`, all of
  which HGVS allows.
- **Spec (agrees; silent on what `r.(?)` implies for the protein and how it compares):**
  [numbering](https://hgvs-nomenclature.org/stable/background/numbering/): "nucleotide `r.123` relates to `c.123` or
  `n.123`"; [RNA substitution](https://hgvs-nomenclature.org/stable/recommendations/RNA/substitution/) for `r.0`,
  `r.spl`, `r.?`, `r.=`; [uncertain](https://hgvs-nomenclature.org/stable/recommendations/uncertain/) and
  [protein deletion](https://hgvs-nomenclature.org/stable/recommendations/protein/deletion/) for `r.(?)`. The readings
  it is silent on are weaver's.

<details>
<summary><strong>Tests asserting this choice (23)</strong></summary>

`transcript_coordinates_test::mitochondrial_variants_share_the_genomic_implementation`;
`rna_test::r_is_c_in_rna_letters`, `::r_on_a_non_coding_transcript_is_n`,
`::statements_about_the_transcript_round_trip`, `::r_predicts_the_protein_like_c`,
`::r_normalises_validates_and_has_alleles_like_c`, `::r_projects_to_the_genome_within_one_exon_only`,
`::an_r_change_on_a_transcript_the_provider_lacks_is_not_compared_even_with_itself`;
`rna_is_the_transcript_in_other_letters` (property); `statements_test::r_follows_the_dna_is_its_own_statement`,
`::r_follows_the_dna_prints_back_as_parsed`, `::r_follows_the_dna_survives_json`,
`::a_one_member_cis_allele_of_r_follows_the_dna_is_not_the_unknown_effect`,
`::a_cis_allele_holding_r_follows_the_dna_is_not_one_holding_the_unknown_effect`,
`::r_follows_the_dna_has_no_protein_consequence_of_its_own`, `::r_follows_the_dna_is_not_the_unknown_effect`,
`::one_member_cis_alleles_of_r_follows_the_dna_and_the_unknown_effect_differ`, `::r_follows_the_dna_is_itself`,
`::r_follows_the_dna_is_its_one_member_cis_allele`, `::a_dict_for_r_follows_the_dna_names_its_statement`,
`::a_dict_for_r_unknown_marked_predicted_is_refused`, `::a_dict_for_a_special_unknown_marked_predicted_is_refused`;
`tests/test_statements.py::test_a_dict_names_r_follows_the_dna_as_its_own_statement_not_a_prediction`.

</details>

______________________________________________________________________

### The whole transcript unchanged is a statement, not a change

> **`c.=` says the whole coding transcript was analysed and no change was found. weaver reads it as a statement about
> the transcript: it predicts the transcript's own protein unchanged, and has no genomic form, no allele and no `r.`
> spelling.**

HGVS writes `c.=` for a coding transcript with no change anywhere in it, and MaveDB's variant grammar accepts it. It
names no position, so nothing that works from positions can take it: the transcript is spliced from many exons, so there
is no one stretch of genome to project it onto, and there are no bases to make an allele, an SPDI or a VRS identifier
from. weaver does not invent any of these (for example, a reference allele over the transcript's span). It answers only
what follows from the statement:

- **Protein.** If nothing changed in the transcript, the protein it encodes is predicted unchanged, so `c.=` gives
  `p.(=)`. This holds even where the record lacks the start codon (a CDS open at its 5' end), for `r.=` and `r.(=)` as
  for `c.=`. The statement covers only the protein the provider pairs with the transcript: naming another protein is an
  error, and so is `c.=` on a transcript without a CDS. In equivalence `c.=` is the same as `p.(=)` and `p.=` on that
  protein, an Identity verdict with both, and not equivalent to either on any other protein. A `p.(=)` names no
  residues, so `c.=` has no protein allele.
- **No `r.` spelling.** `c.=` and `r.=` make different claims: one says the DNA was analysed, the other the RNA. So
  `c_to_r` refuses `c.=` and `r_to_c` refuses `r.=`, as both refuse `r.spl`. For the same reason the two are not
  equivalent. They do not contradict each other, but neither implies the other. `r.=` and `r.(=)` keep their own
  readings, [above](#mitochondrial-and-rna-descriptions-share-the-dna-machinery).
- **Validation.** `c.=` names no bases, so `validate` has nothing to compare. It is true once the transcript is found
  and has a CDS; on a non-coding transcript it is an error. Normalising leaves `c.=` as written, once its transcript is
  found.
- **Cis alleles.** `c.[=]` alone is `c.=`, the half that the trans form `c.[2376G>C];[=]` names. Beside a change it
  contradicts that change, so `c.[=;10C>G]` is refused when parsed. The same rule refuses `r.[=;10c>g]` and
  `p.[=;Arg2Gly]`. The other statements keep their place: `r.[spl;10c>g]` parses. An identity at a position is not this
  statement but an edit that leaves its bases as they are, so `c.[10=;12C>G]` is accepted and makes what `c.12C>G` makes
  ([cis alleles that overlap](#overlapping-members-of-a-cis-allele-need-one-reading), where the departure from the
  alleles page is recorded).
- **Refused.** A genomic form, a canonical allele, SPDI and VRS are an `UnsupportedOperation` error.

Only `c.` takes the whole-transcript identity. The specification never writes `n.=` and defines no whole-sequence
statement for `g.` or `m.`, and `c.` has no predicted form, so `n.=`, `g.=`, `m.=` and `c.(=)` do not parse. A
dictionary that describes one of them is refused by `Variant.from_dict` too. The identity has its own edit, so a
dictionary for `r.=` names it rather than a `Special` "=" string; one written with the string loads as the identity, as
the other statements written that way load as theirs.

`r_to_p` holds every `r.` statement to the CDS condition `c_to_p` holds `c.=` to: on a transcript without a CDS, `r.=`,
`r.spl` and `r.0` are an error rather than a statement about a protein. It does not check that a named protein is the
transcript's own.

**Example** (`NM_W.1` encodes `NP_W.1`; `NR_W.1` is non-coding):

```text
NM_W.1:c.=   →  NP_W.1:p.(=)
NM_W.1:c.=   →  NP_OTHER.1:  an error: NM_W.1 does not encode it
NR_W.1:c.=   →  p.:          an error: no CDS
NM_W.1:c.=   →  c_to_g, c_to_r, to_spdi, to_vrs: an error
NM_W.1:c.=   vs NM_W.1:c.[=]     Identity
NM_W.1:c.=   vs NP_W.1:p.(=)     Identity
NM_W.1:c.=   vs NP_W.1:p.=       Identity
NM_W.1:c.=   vs NM_W.1:r.=       Different: DNA analysed is not RNA analysed
NM_W.1:c.=   vs NM_W.1:c.10=     Different: a statement about c.10 is not one about the whole transcript
NM_W.1:c.[=;10C>G]               refused when parsed
NR_W.1:n.=, NC_W.1:g.=, NM_W.1:c.(=)   do not parse
```

- **Differs:** biocommons rejects `c.=`, `c.[=]` and `r.=`, and parses `p.=`. VariantValidator: not checked. The ClinVar
  sample has no whole-sequence statement.
- **Spec (agrees; silent on the protein consequence of `c.=`, its genomic form and allele, `n.=`, and how `c.=` relates
  to `r.=`):** [DNA substitution](https://hgvs-nomenclature.org/stable/recommendations/DNA/substitution/): "`c.=`
  indicates the entire `NM_004006.2` coding DNA reference sequence was analysed and no change was identified";
  [DNA alleles](https://hgvs-nomenclature.org/stable/recommendations/DNA/alleles/) for `c.[2376G>C];[=]`; the
  specification writes `[=]` only as a whole allele and never beside a change in one. The readings it is silent on are
  weaver's. It writes `r.(=)` for "no changes on the RNA level are expected (RNA not analysed)"
  ([uncertain](https://hgvs-nomenclature.org/stable/recommendations/uncertain/)), which is a different claim from `c.=`.

<details>
<summary><strong>Tests asserting this choice (24)</strong></summary>

`whole_sequence_identity_test::c_identity_prints_back_as_parsed`, `::c_identity_is_its_one_member_cis_allele`,
`::c_identity_is_the_predicted_protein_unchanged_on_its_own_protein`,
`::an_r_identity_serialised_as_a_statement_string_still_loads`, `::n_identity_does_not_parse`,
`::a_predicted_c_identity_does_not_parse`, `::c_identity_beside_a_change_is_refused`,
`::r_splicing_beside_a_change_parses`, `::c_identity_predicts_its_transcripts_protein_unchanged`,
`::c_identity_says_nothing_about_a_protein_its_transcript_does_not_encode`,
`::c_identity_on_a_transcript_without_a_cds_has_no_protein_consequence`,
`::c_identity_predicts_the_protein_unchanged_on_a_cds_open_at_its_start`, `::c_identity_has_no_r_spelling`,
`::c_identity_has_no_genomic_form`, `::c_identity_has_no_vrs_allele`, `::c_identity_on_a_coding_transcript_validates`,
`::c_identity_is_not_r_identity`, `::c_identity_is_its_own_protein_unchanged_confirmed`,
`::c_identity_is_not_another_protein_unchanged`, `::c_identity_is_not_one_base_unchanged`,
`::r_identity_on_a_transcript_without_a_cds_has_no_protein_consequence`, `::a_deserialised_g_identity_is_refused`;
`tests/test_mavehgvs_compliance.py`, `tests/test_whole_identity.py`.

</details>

______________________________________________________________________

### A cis allele projects member by member

> **`c.[a;b]` projects to the genome, and `g.[a;b]` to a transcript, one member at a time, by the rules a single change
> follows, and the result is a cis allele of the projections, still an allele when it has one member. Across strands the
> members are written in reverse. If any member fails to project, the allele does, and the error names the member.**

HGVS writes each member of an allele as it would be written alone, numbered against the reference: `c.[2376G>C;3103del]`
contains "two different changes, `c.2376G>C` and `c.3103del`". Nothing one member does moves another's position, so each
can be projected on its own, and the projections together describe the same chromosome. Projection keeps the description
as written, as it does for a single change ([no normalisation](#no-normalisation-before-projecting)): members that meet
are not merged, and a one-member allele stays one, `c.[7C>T]` becoming `g.[22C>T]`, not `g.22C>T`. Which spelling to
hand on is normalisation's question, not projection's.

The members' order is kept as the writer read it along their strand. HGVS lists members "in genomic order", and on a
minus-strand transcript that order runs the other way along the genome, so the projection reverses the list: an allele
written in order on the transcript is in order on the genome, and projecting it back returns the members as they were,
unless a duplication was rewritten as an insertion (below). The alternative, sorting by position, would write a
recommended order whatever the input, but it would reorder members the writer placed, and the round trip would return
them in another order.

All or nothing follows from what an allele is. A chromosome carrying two changes, one of which has no genomic form, is
not described by the genomic form of the other, so returning the members that did project would describe a different
allele. The error is the failing member's own, an `UnsupportedOperation` for an `r.` member across an exon junction or
an insertion at one, a `PositionOutsideSequenceError` for a position past the last exon, wrapped with the member and its
place in the allele, so a caller can still match on why. A member that projects to a form the target cannot hold fails
the same way: an `r.` change across an exon junction has
[no genomic form](#a-range-across-an-exon-junction-is-the-genomic-range), and neither has an allele containing one.

One member reads differently alone. A duplication inserts its copy "directly 3' of the original copy", on the strand it
is written on, and on the other strand 3' is the other side. Alone that does not matter: a copy beside the original
makes the same sequence on either side of it. Beside an insertion it does. On `NR_XR.1`, `n.[22_23insA;23_25dup]` puts
the A before the copied `AGG` and the copy after it. Projected one at a time, the duplication is `g.26_28dup`, whose
copy goes between g.28 and g.29, and the insertion is `g.28_29insT`, between the same two bases: two insertions at one
junction, whose order the genome's description cannot say, though the transcript's could. So a duplication whose
projected form would insert where another member inserts is written as the insertion it is, at the junction it uses
where it was written: `g.25_26insCCT`. An insertion of bases known only by their count, `insN[5]`, meets a copy as one
of spelled-out bases does. The insertion written can itself land where another duplication's projected form would
insert, so the rewriting repeats until no duplication meets an insertion; which members are rewritten does not depend on
the order they are written in. The same holds from the genome to a minus-strand transcript. A duplication with nothing
inserted at its junction stays a duplication. Projected back, a rewritten duplication comes back as the insertion, not
as a duplication: the same sequence, another spelling. Where a duplication or an insertion in such an allele has an
uncertain position, whether the copy meets the insertion cannot be told, so the projection across strands is refused
rather than guessed.

**Example** (`NM_X.1` is `GGGGG` `ATG AAA CTG GCC TAT CGC TAA` `CCGTATAAGTAAGG` at genomic index 10 of `NC_X.1`, so c.7
is g.22; `NR_XR.1` reads the same forty bases of `NC_X.1` on the minus strand, so n.23 is g.28 and n.29 is g.22, and
`NM_XR.1` is `NR_XR.1` with its CDS from n.4; `NM_S.1` is `NM_X.1` with exon 1 ending at c.5 and a ten-base intron after
it in `NC_S.1`, so c.4 is g.19 and c.6 is g.31):

| Input                                     |     | Output                                                                            | Note                                              |
| :---------------------------------------- | :-: | :-------------------------------------------------------------------------------- | :------------------------------------------------ |
| `NM_X.1:c.[7C>T;13T>G]`                   | `→` | `NC_X.1:g.[22C>T;28T>G]`                                                          |                                                   |
| `NC_X.1:g.[22C>T;28T>G]`                  | `→` | `NM_X.1:c.[7C>T;13T>G]`                                                           |                                                   |
| `NR_XR.1:n.[23A>C;29G>A]`                 | `→` | `NC_X.1:g.[22C>T;28T>G]`                                                          | the minus strand reverses the members             |
| `NC_X.1:g.[22C>T;28T>G]`                  | `→` | `NM_XR.1:c.[20A>C;26G>A]`                                                         | and back                                          |
| `NM_S.1:c.[4A>T;6A>T]`                    | `→` | `NC_S.1:g.[19A>T;31A>T]`                                                          | members in two exons                              |
| `NM_S.1:c.[5+2T>A;7C>T]`                  | `→` | `NC_S.1:g.[22T>A;32C>T]`                                                          | an intronic member, carried as given              |
| `NM_X.1:c.[7C>T]`                         | `→` | `NC_X.1:g.[22C>T]`                                                                | one member, still an allele                       |
| `NM_X.1:c.[7C>T;13T>G]`                   | `→` | `NM_X.1:r.[7c>u;13u>g]`                                                           |                                                   |
| `NR_XR.1:n.[23_25dup;29G>A]`              | `→` | `NC_X.1:g.[22C>T;26_28dup]`                                                       | nothing inserted beside the copy                  |
| `NR_XR.1:n.[22_23insA;23_25dup]`          | `→` | `NC_X.1:g.[25_26insCCT;28_29insT]`                                                | the copy written where the transcript puts it     |
| `NC_X.1:g.[25_26insA;26_28dup]`           | `→` | `NM_XR.1:c.[19_20insAGG;22_23insT]`                                               |                                                   |
| `NR_XR.1:n.[26_28dup;22_23insA;23_25dup]` | `→` | `NC_X.1:g.[25_26insCCT;28_29insT;22_23insTGG]`                                    | the second copy meets the first, rewritten        |
| `NM_S.1:r.[4a>u;5_6del]`                  | `→` | `UnsupportedOperation`, member 2, `NM_S.1:r.5_6del`: spans an exon junction       |                                                   |
| `NM_S.1:c.[4_6=;7C>T]`                    | `→` | `NC_S.1:g.[19_31=;32C>T]`                                                         | a range across the exon junction, intron included |
| `NM_S.1:c.[5_6insT;7C>T]`                 | `→` | `UnsupportedOperation`, member 1, `NM_S.1:c.5_6insT`: inserts at an exon junction |                                                   |
| `NM_X.1:c.[7C>T;*20del]`                  | `→` | `PositionOutsideSequenceError`, member 2, `NM_X.1:c.*20del`: past the last exon   |                                                   |

- **Others:** biocommons 1.5.7 does not parse cis alleles; VariantValidator and ClinVar not checked.
- **Spec (agrees; silent on a duplication whose side of the original the strands disagree on):**
  [alleles](https://hgvs-nomenclature.org/stable/recommendations/DNA/alleles/): an allele is "a series of variants on
  one chromosome", each member written as alone, listed "in genomic order";
  [duplication](https://hgvs-nomenclature.org/stable/recommendations/DNA/duplication/): "a copy of one or more
  nucleotides is inserted directly 3' of the original copy". Writing a duplication as an insertion where the strands
  disagree on its side is weaver's reading; the specification does not address it.

<details>
<summary><strong>Tests asserting this choice (31)</strong></summary>

`cis_projection_test::members_project_to_the_genome_one_by_one`, `::members_project_from_the_genome_one_by_one`,
`::the_minus_strand_reverses_the_members_on_the_genome`, `::the_minus_strand_reverses_the_members_on_the_transcript`,
`::members_in_different_exons_project_to_each`, `::a_member_in_an_intron_projects_as_given`,
`::a_one_member_allele_stays_an_allele`, `::a_coding_allele_is_respelled_in_rna_and_back`,
`::a_non_coding_allele_is_respelled_in_rna_and_back`, `::an_rna_allele_projects_to_the_genome`,
`::every_transcript_over_the_members_gets_the_allele`, `::a_minus_strand_duplication_alone_stays_a_duplication`,
`::a_minus_strand_duplication_beside_an_insertion_is_written_as_the_insertion`,
`::a_genomic_duplication_beside_an_insertion_is_written_as_the_insertion_on_a_minus_strand_transcript`,
`::a_coding_minus_strand_duplication_beside_an_insertion_is_written_as_the_insertion`,
`::an_rna_minus_strand_duplication_beside_an_insertion_is_written_as_the_insertion`,
`::an_insertion_of_a_length_beside_a_duplication_is_met_like_one_of_bases`,
`::a_rewritten_duplication_can_meet_the_next_whatever_the_order_written`,
`::a_rewritten_genomic_duplication_can_meet_the_next`,
`::a_rewritten_duplication_written_in_another_order_meets_the_next`,
`::an_uncertain_duplication_beside_an_insertion_across_strands_is_refused`,
`::an_uncertain_transcript_duplication_beside_an_insertion_is_refused`,
`::a_copy_of_the_genomes_first_base_has_no_junction_before_it`,
`::a_member_that_fails_to_project_fails_the_allele_and_is_named`,
`::a_member_stating_bases_across_a_junction_states_the_genomic_range`,
`::a_member_inserting_at_a_junction_fails_the_allele`, `::a_member_outside_every_exon_fails_the_allele`;
`a_cis_allele_projected_to_the_genome_and_back_is_itself`,
`a_duplication_beside_an_insertion_makes_the_same_exon_on_the_genome`,
`a_cis_allele_in_transcript_order_projects_in_genomic_order` (properties); `tests/test_cis_phased.py`.

</details>

## Normalisation

Normalisation shifts insertions and deletions to their 3'-most equivalent position on the strand of the sequence the
description is written on, rewrites tandem insertions as duplications, and strips redundant reference bases.

### Shift 3', cyclically over repeats

> **A deletion, duplication or insertion is shifted as far 3' as the reference keeps matching it cyclically, on the
> strand of the sequence the description is written on.** On a transcript the shift stays within one exon
> ([below](#a-shift-stops-at-an-exon-junction)); a delins is first reduced to the edit it is
> ([below](#a-delins-is-reduced-before-it-is-shifted)).

An insertion that repeats the bases immediately before it becomes a duplication, and an insertion that slides has its
bases rotated by how far it moved. An insertion does not slide past the last base of the sequence, after which HGVS has
no position to name; one read there, from SPDI or VRS, is a delins of that base, or the duplication it is, and one
written there is refused
([A position past the end of its sequence is an error](#a-position-past-the-end-of-its-sequence-is-an-error)). A protein
is the exception: the position after its last residue is its stop, whether or not the provider serves it, so residues
read there are added before the stop, at the C-terminal end, and the specification writes that as an extension, a copy
of the last residues as much as any other
([a protein allele sees the stop](#a-protein-allele-sees-the-stop-and-a-lost-stop-has-none)).

**Example** (on `ACGT` repeated, and on the ten bases `TTCAGCAGTT`):

| Input                          |     | Output                       | Note                                          |
| :----------------------------- | :-: | :--------------------------- | :-------------------------------------------- |
| `NC_TEST.1:g.1012_1013insT`    | `→` | `NC_TEST.1:g.1012dup`        | repeats the T before it                       |
| `NC_TEST.1:g.1012_1013insACGT` | `→` | `NC_TEST.1:g.1997_2000dup`   | slides to the end of the repeat               |
| `NC_TEST.1:g.1012_1013insAA`   | `→` | `NC_TEST.1:g.1013_1014insAA` | slides one base past an A, still an insertion |
| `NM_PLUS0.1:n.12_13insT`       | `→` | `NM_PLUS0.1:n.12dup`         | n. and g. alike                               |
| `on TTCAGCAGTT:  g.3_5del`     | `→` | `g.6_8del`                   | the first CAG shifts onto the second          |
| `on GGGGGGGGG:   g.2_3insGA`   | `→` | `g.3_4insAG`                 | slid one base, so rotated by one              |
| `on TTCAGCAGTT:  g.9_10insTA`  | `→` | `g.9_10insTA`                | not `g.10_11insAT`, after the last base       |
| `on TTCAGCAGTT:  NC_…:9:T:TA`  | `→` | `g.10delinsTA`               | `g.10_11insA` is past the end                 |
| `on MAAAKL:      NP_…:6::Q`    | `→` | `p.Ter7GlnextTer1`           | added at the C-terminal end                   |

- **Agrees:** biocommons, VariantValidator and ClinVar.
- **Spec (agrees; differs at exon/intron borders and for a projected repeat):**
  [general, 3' rule](https://hgvs-nomenclature.org/stable/recommendations/general/);
  [insertion](https://hgvs-nomenclature.org/stable/recommendations/DNA/insertion/): "tandem duplications are described
  as a duplication, not an insertion". The rule "applies to ALL descriptions", and its one exception is the exon
  junction; weaver does not shift a transcript change across an exon/intron border either
  ([intronic positions](#intronic-positions-are-carried-as-given),
  [#87](https://github.com/populationgenomics/hgvs-weaver/issues/87)), nor write a repeat projected onto a sequence that
  differs from its source in the target's 3' form: `NM_DIFF.1:c.5dup` is not written `c.6dup`
  ([a repeat is projected as its whole run](#a-repeat-is-projected-as-its-whole-run)).

<details>
<summary><strong>Tests asserting this choice (11)</strong></summary>

`one_spelling_test::an_insertion_does_not_slide_past_the_last_base_of_the_sequence`,
`::an_spdi_insertion_after_the_last_base_reads_as_the_normalised_delins`,
`::an_spdi_insertion_after_the_last_base_that_repeats_it_reads_as_a_duplication`,
`::an_spdi_insertion_after_the_last_residue_reads_as_an_extension`;
`src/normalize.rs::deletion_shifts_3_prime_and_states_no_bases`,
`::insertion_that_repeats_preceding_bases_becomes_duplication`, `::a_slid_insertion_is_rotated`,
`::shift_5_mirrors_shift_3` (the `TTCAGCAGTT` deletion and the `GGGGGGGGG` insertion above, read from the 0-based ranges
those tests assert); `transcript_coordinates_test::normalize_converts_genomic_and_noncoding_insertions_to_duplications`;
`normalising_preserves_the_edited_sequence` and `ambiguous_range_is_sound_and_complete` (properties).

</details>

______________________________________________________________________

### A shift stops at an exon junction

> **On a transcript, a deletion, duplication or insertion shifts 3' only as far as the last base of the exon it is
> written in. No end of it moves into another exon.**

A `c.`, `n.` or `r.` description is normalised on the transcript's own sequence, which is spliced: the last base of one
exon and the first base of the next are neighbours there, but an intron separates them on the genome. Where the bases
either side of an exon junction are the same, the transcript cannot tell `c.4del` from `c.6del`, yet on the genome they
delete different bases, one in each exon. Shifting across the exon junction would rewrite the description as another
change.

The rule reaches every kind of edit that slides:

- An insertion does not slide onto the exon junction. Between the two exons, `c.5_6ins` names no single place on the
  genome: the end of one exon or the start of the next. An insertion written there is left as written, and has
  [no genomic form](#a-range-across-an-exon-junction-is-the-genomic-range).
- An insertion that repeats the bases before it becomes a duplication only when those bases lie in one exon. A
  duplication of bases from two exons would duplicate the intron with them
  ([the range it names](#a-range-across-an-exon-junction-is-the-genomic-range)).
- A deletion or duplication that already spans an exon junction may shift while each end stays in its exon. Each
  spelling covers the whole intron on the genome, and two spellings one base apart differ only in their first and last
  bases, which are the same base, so on the genome they are one change.
- The transcript's last base is the same kind of edge: an insertion does not slide past it.

A shift still crosses the start or the end of the CDS. HGVS gives no exception there, and within one exon the genome
change is the same either side.

An exon aligned to the genome with gaps ([above](#gapped-exons-are-projected-locally)) is one stretch to the shift,
which can therefore still cross a gap in its alignment, as it can cross a base where the record and the genome differ.

On the ClinVar sample, the descriptions this decides are `NM_000069.3:c.5042_5048delTTTCCAG` and
`NM_001354663.2:c.2449delA`. Each ends on the last base of an exon, the base across the exon junction repeats the
deletion's first base, and each normalises to itself, with the SPDI ClinVar gives; shifted into the next exon, the first
would delete the intron with it and the second would land 25 kb from ClinVar's position.

**Example** (exon 1 of `NM_J.1` ends at c.5; c.4, c.5 and c.6 are all A, c.3 and c.7 both G; c.5 is g.20 and c.6 is
g.31):

| Input                |     | Output               | Note                                                          |
| :------------------- | :-: | :------------------- | :------------------------------------------------------------ |
| `NM_J.1:c.4del`      | `→` | `NM_J.1:c.5del`      | `g.20del`, as `c.4del` is; `c.6del` would be `g.31del`        |
| `NM_J.1:c.4dup`      | `→` | `NM_J.1:c.5dup`      |                                                               |
| `NM_J.1:c.3_4insA`   | `→` | `NM_J.1:c.5dup`      | slides to the exon junction and duplicates the base before it |
| `NM_J.1:c.4_5insAC`  | `→` | `NM_J.1:c.4_5insAC`  | not `c.5_6insCA`, on the exon junction                        |
| `NM_J.1:c.5_6insAA`  | `→` | `NM_J.1:c.5_6insAA`  | written on the exon junction, so left as written              |
| `NM_J.1:c.6_7insAAA` | `→` | `NM_J.1:c.6_7insAAA` | not `c.4_6dup`, across two exons                              |
| `NM_J.1:c.3_6del`    | `→` | `NM_J.1:c.4_7del`    | spans the exon junction; each end stays in its exon           |
| `NM_J.1:r.4del`      | `→` | `NM_J.1:r.5del`      | r. and n. alike                                               |
| `NM_JM.1:c.4del`     | `→` | `NM_JM.1:c.5del`     | the minus strand alike                                        |

- **Agrees:** biocommons, run with its default of not crossing boundaries, on the deletion, the duplication, the
  insertion that becomes a duplication, `r.`, and both strands; ClinVar, on the two rows above.
- **Differs:** biocommons slides `c.4_5insAC` onto the exon junction as `c.5_6insCA`; refuses `c.5_6insAA` and
  `c.3_6del` as spanning an exon junction; and also stops a shift at the CDS start and end. VariantValidator not
  checked.
- **Spec (agrees at exon junctions; differs at exon/intron):**
  [numbering](https://hgvs-nomenclature.org/stable/background/numbering/): "the 3' rule is not applied when there is a
  deletion/duplication around exon/exon junctions with identical nucleotides flanking the junction, where shifting the
  variant 3' would place it in the next exon". Its NOTE adds that "this exception does not apply to a
  deletion/duplication around exon/intron and intron/exon junctions with identical nucleotides flanking the junction";
  weaver's shift stops at the end of the exon there too, since it reads the spliced transcript, which has no intron
  bases to shift into ([intronic positions](#intronic-positions-are-carried-as-given),
  [#87](https://github.com/populationgenomics/hgvs-weaver/issues/87)). The
  [deletion](https://hgvs-nomenclature.org/stable/recommendations/DNA/deletion/) page's example is
  `LRG_199t1:c.3921del`, "not described as c.3922del since this would shift the position of the variant to the next
  exon", and the [duplication](https://hgvs-nomenclature.org/stable/recommendations/DNA/duplication/) page's is
  `NC_000023.11(NM_004006.2):c.3921dup`, not `c.3922dup`. The specification names deletions and duplications only;
  holding insertions to the same line is weaver's reading of its reason. It gives no exception at the CDS bounds.

<details>
<summary><strong>Tests asserting this choice (25)</strong></summary>

`exon_junction_test::a_deletion_shifts_to_the_last_base_of_its_exon_and_no_further`,
`::a_deletion_normalised_short_of_the_junction_projects_where_it_was_written`,
`::a_duplication_shifts_to_the_last_base_of_its_exon_and_no_further`,
`::an_insertion_that_slides_to_the_junction_duplicates_the_last_base_of_its_exon`,
`::an_insertion_does_not_slide_onto_the_junction`, `::an_insertion_written_on_the_junction_is_left_as_written`,
`::an_insertion_is_not_rewritten_as_a_duplication_across_the_junction`,
`::a_deletion_spanning_the_junction_shifts_while_each_end_stays_in_its_exon`,
`::a_deletion_spanning_the_junction_shifts_no_further_than_its_start_can_stay_in_its_exon`,
`::a_duplication_spanning_the_junction_shifts_while_each_end_stays_in_its_exon`,
`::a_deletion_beside_the_junction_does_not_shift_to_span_it`,
`::an_insertion_does_not_slide_past_the_last_base_of_the_transcript`, `::a_shift_crosses_the_cds_start_within_one_exon`,
`::a_shift_crosses_the_cds_end_within_one_exon`, `::a_non_coding_deletion_stops_at_the_junction`,
`::a_non_coding_insertion_that_slides_to_the_junction_duplicates_the_last_base_of_its_exon`,
`::an_rna_deletion_stops_at_the_junction`,
`::an_rna_insertion_that_slides_to_the_junction_duplicates_the_last_base_of_its_exon`,
`::on_the_minus_strand_a_deletion_stops_at_the_junction`,
`::on_the_minus_strand_a_deletion_normalised_short_of_the_junction_projects_where_it_was_written`,
`::on_the_minus_strand_a_duplication_stops_at_the_junction`,
`::on_the_minus_strand_an_insertion_that_slides_to_the_junction_duplicates_the_last_base_of_its_exon`,
`::on_the_minus_strand_an_insertion_does_not_slide_onto_the_junction`;
`normalising_on_the_transcript_keeps_the_genomic_allele` and `normalising_beside_a_junction_keeps_the_genomic_allele`
(properties).

</details>

______________________________________________________________________

### A record with no genome placement is one stretch

> **A transcript record that its provider places on no genome is read on its own sequence. A shift on it runs across
> where its exon junctions would be, and an operation that needs the genome is refused.**

Some records that descriptions cite have a sequence and a CDS but no published place on any assembly: GenBank mRNAs such
as `U14680.1`, which about 3,700 ClinVar submissions on BRCA1 are written on, and constructs that carry a CDS. A
provider serves such a record without a placement, and weaver reads what the record itself can answer: whether a written
base is there, the change normalised, its protein consequence, and its `r.` form.

The exon junction rule ([above](#a-shift-stops-at-an-exon-junction)) exists so that a description stays one change on
the genome. An unplaced record has no genome for the description to disagree with, and nothing tells weaver where its
exon junctions are, so the record is one stretch and a shift runs to the end of the run it is in. Stopping at an exon
junction would need exon bounds the provider does not have; refusing every shift, since an exon junction could be
anywhere, would refuse every change that the 3' rule moves. If the record gains a placement, its descriptions normalise
as any placed transcript's do, and a shift that crossed an exon junction is then held to its exon.

Everything that needs the genome is refused with an error naming the missing placement, rather than answered from a
placement made up for the purpose: a projection, an SPDI or VRS form, equivalence, which compares on the genome, and
checking, normalising or translating an intronic position, which counts into an intron the record does not have.
Respelling one in `r.` reads nothing, and is answered.

A gene symbol can name such a record among its transcripts. Its readings there that need the genome are set aside, as
contradicted ones are
([a name that is not one sequence](#a-name-that-is-not-one-sequence-is-read-on-each-the-store-holds)), and the answer
comes from the gene's placed transcripts. The missing placement is the error only when nothing else answers: equivalence
where no other reading is equivalent, and `consistent_variants` where no reading is consistent, since an empty list
would say that none is.

**Example** (`NM_U.1` has the sequence of `NM_J.1` above, `ATGAA|AGGCCTGTAACC`, with no placement; both are transcripts
of `TEST`):

| Input             |     | Output                                       | Note                                                          |
| :---------------- | :-: | :------------------------------------------- | :------------------------------------------------------------ |
| `NM_U.1:c.4del`   | `→` | `NM_U.1:c.6del`                              | `NM_J.1:c.4del` stops at `c.5del`                             |
| `NM_U.1:c.5A>G`   | `→` | `NP_U.1:p.(Lys2Arg)`                         | the protein consequence                                       |
| `NM_U.1:c.5+1G>A` | `→` | `Unplaced`: "NM_U.1 has no genome placement" | from `validate` and `c_to_p`; `c.5+1del` from `normalize`     |
| `NM_U.1:c.5A>G`   | `→` | `Unplaced`                                   | from `c_to_g` and `to_spdi`                                   |
| `TEST:c.5+1G>A`   | `→` | `NM_J.1:c.5+1G>A`                            | `consistent_variants`; `NM_U.1` is a transcript of `TEST` too |

- **Agrees:** biocommons when told to cross exon boundaries (`cross_boundaries=True`), which shifts over the whole
  record; read in its normaliser's code.
- **Differs:** biocommons by default, which reads exon bounds from the transcript's alignment and refuses a transcript
  with none (`HGVSDataNotAvailableError`); read in its code. VariantValidator not checked.
- **Spec (silent):** [numbering](https://hgvs-nomenclature.org/stable/background/numbering/) holds a shift at an exon
  junction, and says nothing of a reference whose exon junctions are not known.

<details>
<summary><strong>Tests asserting this choice (21)</strong></summary>

`unplaced_transcript_test::a_deletion_shifts_across_where_a_junction_would_be`,
`::an_rna_deletion_shifts_across_where_a_junction_would_be`, `::a_repeat_at_the_records_count_normalises_on_the_record`,
`::an_exonic_change_is_validated_on_the_records_bases`, `::a_base_the_record_does_not_hold_is_invalid`,
`::a_coding_change_has_its_protein_consequence`, `::a_coding_change_has_its_rna_form`,
`::an_intronic_position_is_refused_for_want_of_a_placement`, `::an_intronic_position_is_not_normalised`,
`::an_intronic_position_has_no_protein_consequence`, `::a_coding_change_has_no_genomic_form`,
`::a_coding_change_has_no_form_on_a_named_genome`, `::an_rna_change_has_no_genomic_form`,
`::a_coding_change_has_no_spdi`, `::two_spellings_on_the_record_are_not_compared_without_the_genome`,
`::a_gene_symbols_intronic_change_is_read_on_its_placed_transcripts_alone`,
`::a_gene_symbols_change_no_placed_transcript_holds_is_unplaced_rather_than_inconsistent`,
`::a_gene_symbol_is_equivalent_to_the_genome_through_its_placed_transcript`,
`::a_gene_symbols_intronic_change_is_compared_on_its_placed_transcripts`;
`tests/test_unplaced_transcript.py::test_a_record_without_placement_keys_is_read_on_its_bases`,
`::test_projecting_an_unplaced_record_is_unsupported`.

</details>

______________________________________________________________________

### A delins is reduced before it is shifted

> **`normalize` drops the bases a delins shares with the reference at either end, and writes what remains as the edit it
> is: a substitution, deletion, insertion, duplication, inversion or delins. That edit is then normalised as usual,
> shifted 3' within its exon. A delins that changes a base at each end cannot slide, and stays where it is.**

One change has more than one spelling as a delins: `delCinsCA` and `insA` put the same A after the same C, and a delins
written over a wider range than the change says the same thing again. The 3' rule is stated for every description, and a
delins that is really an insertion has a 3'-most position like any insertion. Reducing first gives each change one
spelling. Deleted bases a delins writes are checked against the reference first
([below](#a-written-base-the-reference-lacks-is-an-error)), and are not written back
([below](#deletions-and-duplications-are-written-bare)).

On a transcript, the reduction respects the exons as a shift does ([above](#a-shift-stops-at-an-exon-junction)):

- A delins whose range spans an exon junction removes the intron on the genome. It keeps at least one base in each exon,
  so what it reduces to removes the intron too, and it is never rewritten as an inversion, which would turn the intron
  round instead.
- A delins inside one exon that reduces to an insertion at the edge of that exon would put the insertion on the exon
  junction, where it names no single place on the genome. It is written as a delins of the exon's base beside it
  instead, unless the insertion can sit one base further 5' inside the exon, where an insertion slid to the exon
  junction stops. biocommons writes both `c.4_5delinsAAC` and `c.6delinsCA` below as `c.5_6insC`, one spelling for two
  changes on either side of the intron.
- The last base of a genome is the same kind of edge: HGVS cannot name a position after it.

A position known only to lie in a range, `g.(3_4)`, names no one position to reduce or shift from, so a description with
one is left as written.

The sequence a description makes is unchanged: the property tests hold normalisation to the edited sequence, to the
genomic allele across exon junctions, and to one output for a change and a wider delins spelling it.

A delins is never slid as a delins. Sliding one with the rule for a deletion, while the base after the range repeats the
first deleted base, moves the inserted bases past that base and changes the sequence. Of the 429 delins in the
100,000-variant ClinVar sample, the 40 that rule would slide all change a base at each end and normalise to themselves,
and every delins normalises to the SPDI ClinVar gives.

**Example** (on `TTCAGCAGTT`, and on `NM_J.1`, where exon 1 ends at c.5, c.3 is G, c.4 to c.6 are A and c.7 is G; c.5 is
g.20 and c.6 is g.31):

| Input                   |     | Output                  | Note                                                     |
| :---------------------- | :-: | :---------------------- | :------------------------------------------------------- |
| `g.3delinsCGG`          | `→` | `g.3_4insGG`            | C becomes CGG: an insertion after the C                  |
| `g.3delinsCAA`          | `→` | `g.4_5insAA`            | the insertion, slid past the A at `g.4`                  |
| `g.6delinsCAG`          | `→` | `g.7_8dup`              | slid to the end of the CAG, which it repeats             |
| `g.2_5delinsT`          | `→` | `g.6_8del`              | TCAG becomes T: the CAG deleted, the 3'-most copy        |
| `g.3_5delinsCTG`        | `→` | `g.4A>T`                |                                                          |
| `g.3_4delinsTG`         | `→` | `g.3_4inv`              | CA becomes its reverse complement                        |
| `g.3_5delinsTT`         | `→` | `g.3_5delinsTT`         | a base changed at each end: it stays                     |
| `g.3_5delinsCAG`        | `→` | `g.3_5=`                |                                                          |
| `NM_J.1:c.3delinsGA`    | `→` | `NM_J.1:c.5dup`         | as `c.3_4insA` does                                      |
| `NM_J.1:c.4_5delinsAAC` | `→` | `NM_J.1:c.5delinsAC`    | `g.20_21insC`; `c.5_6insC` would be on the exon junction |
| `NM_J.1:c.6delinsCA`    | `→` | `NM_J.1:c.6delinsCA`    | `g.30_31insC`, after the intron                          |
| `NM_J.1:c.4_7delinsAG`  | `→` | `NM_J.1:c.5_6del`       | `g.20_31del` either way; each end stays in its exon      |
| `NM_J.1:c.5_6delinsAGA` | `→` | `NM_J.1:c.5_6delinsAGA` | removes the intron, which `c.5_6insG` would not          |

- **Agrees:** biocommons on every genomic row, `c.3delinsGA` included.
- **Differs:** biocommons writes `c.4_5delinsAAC` and `c.6delinsCA` as `c.5_6insC`, and refuses `c.4_7delinsAG` and
  `c.5_6delinsAGA` as spanning an exon junction. VariantValidator not checked.
- **Spec (agrees):** [deletion-insertion](https://hgvs-nomenclature.org/stable/recommendations/DNA/delins/): a delins is
  "a sequence change where, compared to a reference sequence, one or more nucleotides are replaced by one or more other
  nucleotides and which is not a substitution or inversion"; "by definition, when one nucleotide is replaced by one
  other nucleotide, the change is a substitution"; and "for all descriptions, the most 3' position possible of the
  reference sequence is arbitrarily assigned to have been changed (3'rule)". Keeping a delins on the exon junction's
  edge rather than writing an insertion there is weaver's reading of the exon/exon exception
  ([above](#a-shift-stops-at-an-exon-junction)).

<details>
<summary><strong>Tests asserting this choice (25)</strong></summary>

`one_spelling_test::a_delins_that_keeps_its_first_base_is_an_insertion`,
`::a_delins_that_is_an_insertion_is_shifted_3_prime`,
`::a_delins_that_is_an_insertion_repeating_the_bases_before_it_is_a_duplication`,
`::a_delins_that_keeps_its_last_base_is_an_insertion`, `::a_delins_that_is_a_deletion_is_shifted_3_prime`,
`::a_delins_that_changes_one_base_is_a_substitution`, `::a_delins_that_is_the_reverse_complement_is_an_inversion`,
`::a_delins_that_changes_a_base_at_each_end_stays_where_it_is`, `::a_delins_is_written_without_its_deleted_bases`,
`::a_delins_that_changes_nothing_is_an_identity`,
`::a_delins_reduced_to_an_insertion_after_the_last_base_keeps_the_last_base`,
`::a_change_with_an_uncertain_position_is_left_as_written`, `::a_change_with_uncertain_ends_is_left_as_written`;
`exon_junction_test::a_delins_that_is_an_insertion_shifts_to_the_last_base_of_its_exon_and_no_further`,
`::a_delins_reduced_to_an_insertion_at_the_end_of_its_exon_keeps_the_exons_last_base`,
`::a_delins_reduced_to_an_insertion_at_the_start_of_its_exon_keeps_the_exons_first_base`,
`::a_delins_spanning_the_junction_is_trimmed_while_each_end_stays_in_its_exon`,
`::a_delins_of_the_two_bases_either_side_of_the_junction_stays_where_it_is`,
`::on_the_minus_strand_a_delins_reduced_to_an_insertion_at_the_end_of_its_exon_keeps_the_exons_last_base`,
`::on_the_minus_strand_a_delins_that_is_an_insertion_stops_at_the_junction`,
`::a_delins_with_an_uncertain_position_is_left_as_written`; `a_change_and_a_wider_delins_spelling_it_normalise_alike`,
`normalising_preserves_the_edited_sequence`, `normalising_a_transcript_variant_twice_is_normalising_it_once` and
`normalising_beside_a_junction_keeps_the_genomic_allele` (properties).

</details>

______________________________________________________________________

### Deletions and duplications are written bare

> **`normalize` writes `c.306del`, not `c.306delC`, whether or not the edit moved. The same holds for every reference
> base an edit can state: a duplication's, an inversion's, the deleted part of a delins and an identity's all come out
> bare. A substitution keeps its base, which is part of how it is written. Parsing and the other operations keep what
> was written, except where projecting [states the target's bases](#a-projection-states-the-bases-of-the-target).**

A deletion written with its bases and one written without are one change, and `normalize` gives one change one spelling.
Written with their bases or without, `g.6_8delCAG` and `g.6_8del` would otherwise each be normalised output, two
spellings of one change. The reference holds the bases, so writing them adds nothing, and they are not filled in either.
For the same reason a range of one base is written as the base: `g.6_6dup` is `g.6dup`.

The bases are dropped only once they have been checked: a written base the reference lacks is an error in `normalize` as
everywhere else ([below](#a-written-base-the-reference-lacks-is-an-error)), so `g.3_5delAAA` over `CAG` is refused, not
rewritten as the deletion of `CAG`.

**Example** (on `TTCAGCAGTT`):

| Input                |     | Output              | Note                                         |
| :------------------- | :-: | :------------------ | :------------------------------------------- |
| `NM_TEST:c.4_5del`   | `→` | `NM_TEST:c.5_6del`  | bare, shifted along `NM_TEST`'s c.4_6, `GGG` |
| `g.3_5delCAG`        | `→` | `g.6_8del`          | shifted                                      |
| `g.6_8delCAG`        | `→` | `g.6_8del`          | not moved, and bare all the same             |
| `g.6_8del3`          | `→` | `g.6_8del`          | a count is not written either                |
| `g.6_8dupCAG`        | `→` | `g.6_8dup`          |                                              |
| `g.3_4invCA`         | `→` | `g.3_4inv`          |                                              |
| `g.3C=`              | `→` | `g.3=`              |                                              |
| `g.3_5CAG=`          | `→` | `g.3_5=`            |                                              |
| `g.3_5delCAGinsTT`   | `→` | `g.3_5delinsTT`     |                                              |
| `g.3_5delCAGinsN[2]` | `→` | `g.3_5delinsN[2]`   |                                              |
| `g.3_5delAAA`        | `→` | `ReferenceMismatch` | the AAA it writes is not there               |
| `g.3C>T`             | `→` | `g.3C>T`            | a substitution keeps its base                |

- **Agrees:** biocommons, as it prints by default (`max_ref_length` 0; it fills the bases into the value it returns), on
  every genomic row but two; VariantValidator on deletions and duplications, not checked on the rest.
- **Differs:** biocommons, run with `validate=False`, normalises `g.3_5delAAA` to `g.3_5del` rather than refusing it,
  and does not parse `delinsN[2]`.
- **Spec (agrees):** [deletion](https://hgvs-nomenclature.org/stable/recommendations/DNA/deletion/): "the recommendation
  is not to describe the variant as NC_000023.11:g.33344591delA, i.e., describe the deleted nucleotide sequence. This
  description is longer, it contains redundant information, and chances to make an error increases";
  [duplication](https://hgvs-nomenclature.org/stable/recommendations/DNA/duplication/), the same for `c.20dupT`;
  [substitution](https://hgvs-nomenclature.org/stable/recommendations/DNA/substitution/): "nucleotides that have been
  tested and found not changed are described as c.123=, g.4567_4569=". Inversions and delins are written bare in every
  example the specification gives.

<details>
<summary><strong>Tests asserting this choice (20)</strong></summary>

`src/normalize.rs::deletion_shifts_3_prime_and_states_no_bases`;
`one_spelling_test::a_deletion_that_does_not_move_is_written_without_its_bases`,
`::a_deletion_written_with_its_length_is_written_without_it`,
`::a_duplication_that_does_not_move_is_written_without_its_bases`, `::a_range_of_one_base_is_written_as_the_base`,
`::an_inversion_is_written_without_its_bases`, `::an_identity_of_one_base_is_written_without_it`,
`::an_identity_of_a_range_is_written_without_its_bases`, `::a_delins_is_written_without_its_deleted_bases`,
`::a_delins_of_a_number_of_bases_is_written_without_its_deleted_bases`, `::a_substitution_keeps_its_stated_base`,
`::a_deletion_stating_bases_the_reference_lacks_is_refused`,
`::a_delins_whose_deleted_bases_the_reference_lacks_is_refused`,
`::a_delins_of_a_number_of_bases_whose_deleted_bases_the_reference_lacks_is_refused`,
`::an_inversion_stating_bases_the_reference_lacks_is_refused`,
`::an_identity_stating_a_base_the_reference_lacks_is_refused`, `::one_base_stated_over_two_is_refused`;
`transcript_coordinates_test::mitochondrial_variants_share_the_genomic_implementation`;
`stating_the_bases_an_edit_replaces_does_not_change_its_normalised_spelling` (properties);
`tests/test_api.py::test_normalization`.

</details>

______________________________________________________________________

### A repeat resolves to its whole run

> **`c.10AC[3]` means every existing copy of the unit from c.10 becomes three copies, so its allele and protein
> consequence cover the entire tandem run.**

In HGVS, the bracketed count states the total number of repeat units in the run rather than a replacement of a single
unit (matching 386 of 394 repeat rows in the ClinVar sample on SPDI, versus 0 if resolved over a single unit).

**Example** (`NC_REP.1` is `TTTTT GCCATT GCCATT GCCATT AAAAA…`; all four are one allele):

```text
NM_REP_MINUS.1:c.78AATGGC[4]
NC_REP.1:g.6GCCATT[4]           →  the same canonical allele: the run of three becomes four
NC_REP.1:g.18_23dup
NC_REP.1:g.23_24insGCCATT
```

- **Agrees:** ClinVar, on those rows.
- **Spec (agrees):** [repeated sequences](https://hgvs-nomenclature.org/stable/recommendations/DNA/repeated/): the
  bracketed number "represents the total count of repeat units".

<details>
<summary><strong>Tests asserting this choice (4)</strong></summary>

`transcript_coordinates_test::repeat_on_the_minus_strand_projects_to_its_whole_run`;
`protein_allele_test::substitution_insertion_delins_dup_and_repeat_resolve_on_the_protein`;
`equivalence_cases_test::test_analogous_repeat_equivalence`, `::test_multi_unit_repeat_equivalence`.

</details>

______________________________________________________________________

### A repeat spells out at most ten million bases

> **A repeat whose copies would be longer than 10,000,000 bases, or residues for a protein repeat, is a
> `ValidationError` naming the count, the unit and the cap, refused before any copy is built by every operation that
> reads it: resolving it, its canonical allele, SPDI and VRS, equivalence, normalisation and projection, a count the
> target's run grows past the cap included.**

This is a limit of the implementation, not a reading of HGVS. weaver resolves a repeat to the bases its copies spell
out, so the cost of a description is the length of its alternate, not of its text: `NM_REV.1:c.5A[2147483647]` is thirty
bytes and would cost gigabytes. Real expansions are far below the cap: a DMPK CTG expansion of a few thousand copies is
about 12 kb. A representation of a repeat that does not spell out its copies would remove the limit. The cap is
`MAX_REPEAT_ALTERNATE` in `hgvs-weaver/src/edits.rs`.

**Example** (`NC_000098.1` holds two A at g.15_16, and `NM_FWD.1`'s c.5_6 are those two):

| Input                         |     | Output                      | Note                   |
| :---------------------------- | :-: | :-------------------------- | :--------------------- |
| `NC_000098.1:g.15A[10000000]` | `→` | `NM_FWD.1:c.5_6A[10000000]` |                        |
| `NC_000098.1:g.15A[10000001]` | `→` | `ValidationError`           | 10,000,001 copies of A |
| `NM_FWD.1:c.10CAG[3333334]`   | `→` | `ValidationError`           | 10,000,002 bases       |

- **Others:** not checked.
- **Spec (silent):** the nomenclature sets no limit on a repeat's count.

<details>
<summary><strong>Tests asserting this choice (16)</strong></summary>

`repeat_projection_test::a_repeat_over_the_cap_has_no_allele`, `::a_repeat_over_the_cap_has_no_spdi`,
`::a_repeat_over_the_cap_has_no_vrs`, `::a_repeat_over_the_cap_is_not_normalised`,
`::a_repeat_over_the_cap_is_not_judged`, `::a_repeat_over_the_cap_is_not_projected_to_the_transcript`,
`::a_repeat_over_the_cap_is_not_projected_to_the_genome`, `::a_count_the_genome_grows_past_the_cap_is_refused`,
`::a_repeat_at_the_cap_has_an_allele`, `::a_repeat_at_the_cap_projects_to_the_genome`,
`::a_repeat_at_the_cap_projects_to_the_transcript`, `::the_cap_counts_the_bases_of_a_longer_units_copies`,
`::copies_of_a_longer_unit_within_the_cap_are_answered`, `::the_largest_count_is_refused_at_the_cap`;
`protein_allele_test::a_protein_repeat_over_the_cap_has_no_allele`, `::a_protein_repeat_at_the_cap_has_an_allele`.

</details>

______________________________________________________________________

### Members of a cis allele that meet are written as one change

> **Normalising a cis allele merges the members that meet, and on `c.` the members in one codon, and writes each group
> as the one change it makes, or, where the group makes the reference, as the identity of the bases its members name; it
> repeats until no two of the results meet. Statements are set aside first: identity members, and every set of one or
> more members that together make the reference, no smaller set of them doing so, whose span holds no base another
> member names and which shares no member with another such set, two that share one making the allele an ambiguous
> description; each is written as an identity and grouped with nothing. A member that meets no other is normalised
> alone, as a single change is. Identities that overlap or touch in one exon are written as one. Nothing is merged
> across an exon junction, and no shift crosses one or enters a positional identity. Where the allele cannot be written
> so without saying something else, `normalize` raises rather than answer.**

`normalize` produces the preferred spelling for interchange: what weaver hands to other tools, and what string matching
uses. Parsing, validating, projecting and comparing keep the form as written, and weaver
[does not normalise before projecting](#no-normalisation-before-projecting). Merging is for the readers of that
spelling. Consumers that match strings converge only on preferred forms. Tools that read members one at a time
mispredict, which is the specification's reason for the delins. Members that touch are read differently by readers with
other conventions for applying them, and a merged change is read one way. A caller who wants the structure as written, a
combinatorial screen recording that a position was wild type in a given combination, does not call `normalize`.

Normalising the members one at a time can break the allele. A member's 3' shift stops at the first base that differs
from what it moves over, and a neighbour may change that base, or sit inside the run the member moves along. On
`TTCAGCAGTT`, `g.[3_5del;7A>T]` is a valid allele, but its deletion shifted alone becomes `g.6_8del`, which contains
g.7, and `g.[6_8del;7A>T]` is [refused as an overlap](#overlapping-members-of-a-cis-allele-need-one-reading). On
`NM_X.1`, the deletion of an A in `c.[4del;7C>A]` stops at c.7, a C, which the other member makes an A: shifted one at a
time the allele is `c.[6del;7C>A]`, two members that together make what `c.7del` makes.

Grouping once, on the members as written, is not enough either, because what a group becomes can reach a member it did
not reach before. On `TCTCT`, the first two deletions of `g.[1del;2del;5del]` touch and together delete `TC`, which
justifies over the whole run and is written 3'-most as `g.4_5del`; the third, grouped with nothing, stays `g.5del`. The
result, `g.[4_5del;5del]`, is an overlap. On `CTCTT`, `g.[1del;2del;4del]` grouped once is `g.[3_4del;5del]`, which
makes the right sequence, but whose two members touch, so normalising it again gives `g.3_5del`.

So weaver normalises by what the members do together, and keeps going until nothing changes:

1. The [overlap rule](#overlapping-members-of-a-cis-allele-need-one-reading) is checked on the members as written.
1. Identical members other than insertions and duplications are one edit written twice, and are kept once.
1. Statements are set aside: every identity member, and every set of one or more members that together make the
   reference, no proper subset of it doing so, and whose span, from the first base its members name to the last, lies in
   one exon and holds no base another member names. A single member can be such a set, `c.9_12inv` where c.9_12 is its
   own reverse complement. Such a set is written as the identity of the bases its members name. Two such sets that share
   a member make the allele an [ambiguous description](#an-ambiguous-description-is-an-error-that-lists-its-readings):
   which pair cancels decides where the statement sits, and each choice is a reading. What is set aside is a barrier, as
   any identity is (below).
1. A change that agrees with an identity on some of its bases is cut where the identity stands, and the identity kept:
   `c.[7=;7_8delinsCG]` is written `c.[7=;8T>G]`. The overlap rule accepts such an allele; only `normalize` writes it
   this way. It is cut only when it lies in one exon and no other change shares a base with it or inserts inside it,
   other than one that says again what it says of those bases, `c.7C>T` beside `c.7_9delinsTTA`; otherwise the identity
   is part of how the members read together, and the change is left as written, as any member written across a statement
   is. A part that, cut, changes nothing is dropped; a change every part of which changes nothing makes the reference,
   and states the bases it names. Members that share bases across a statement, which could only be written as one change
   over it, are refused with `UnsupportedOperation`: `c.[6=;6_7delinsAG;5_6delinsTA]`.
1. Each member has an extent: the bases it is written over, together with its fully justified region, the region its
   [canonical allele](#the-canonical-allele-is-fully-justified) spans, everywhere it could equally be written. An
   insertion is written over no base: its extent is the empty interval at its junction, which touches the bases on
   either side.
1. Two members meet when their extents overlap or touch, with no unchanged base between them. On `c.`, two members also
   meet when their regions share a codon of the CDS. Two members in different exons never meet, nor do two groups whose
   members lie in different exons, and a member written across an exon junction lies in two and meets nothing. Two
   members written over a common base, or inserting at one junction, always meet: what they make there is one
   replacement.
1. Members that meet are merged into a group. A group is applied to the reference and what it makes is written as one
   change: the bases it shares with the reference at both ends are trimmed, and the remainder is a delins unless it
   reduces to a deletion, insertion, duplication, substitution or inversion, by the rule a description
   [read back](#reading-back-gives-the-normalised-description) from VRS or SPDI follows, shifted 3' as a single change
   is. The group's extent is the justified region of that change. A group with no remainder makes the reference, and is
   written as the identity of the bases its members name (below).
1. Groups are judged again by the same test, and groups that meet are merged. Each round merges every set of groups
   joined by meeting, directly or through another, so the result does not depend on the order they are looked at. This
   repeats until no two groups meet; it ends, because each round merges.
1. A member in a group of its own is normalised as a single change is: a deletion, duplication or insertion is
   [shifted 3'](#shift-3-cyclically-over-repeats), a substitution is left as written, and a delins is
   [reduced before it is shifted](#a-delins-is-reduced-before-it-is-shifted).
1. Identities, written or left by a group that makes the reference, that overlap or touch within one exon are written as
   one.

The result makes the sequence the allele makes, states the bases it states, passes the overlap rule, and normalising it
again changes nothing. Where the form `normalize` would write does not read back as the allele does, on any of the first
three, or, for a transcript allele, would make something else on the genome, it refuses with `UnsupportedOperation`
rather than hand on another allele: an error, not a guess.

The bases an allele is read as stating, which equivalence compares, are the ones this rule writes, so a reading of the
allele and its normalised description agree on them.

Touching counts because of where a shift stops: once the neighbour has changed the base that stopped it, the member's
change could run on, as the deletion in `c.[4del;7C>A]` runs on into c.7. Regions that only touch share no base, so the
overlap test alone would leave that allele as two members. The specification says the same of consecutive bases: they
"are described as deletion/insertion (delins) variants".

An extent holds the bases a member is written over because a substitution or delins left as written still occupies them.
On `ACACCCCGC`, `g.[4del;7_9delinsCGG]` deletes a C from the run g.4_7 and changes g.9: the delins, trimmed to what it
alters, is `g.9C>G`, which does not touch the run. Judged by that, the two would stay apart, the deletion would shift to
`g.7del`, and `g.[7del;7_9delinsCGG]` is an overlap. Judged by the delins as written, g.7_9, they meet and are written
`g.7_9delinsGG`.

The rejected alternative groups once and skips a shift that would create an overlap. It avoids the overlap, but leaves a
change short of its 3' position because of where its neighbour sits: on `TCTCT`, `g.[1del;2del;5del]` would become
`g.[1_2del;5del]`, the deletion of `TC` written at the 5' end of the run it could be written anywhere in, where the same
deletion alone is written at the 3' end.

The codon is for the tools that read the description. weaver's own protein consequence is read from the codons all the
members leave ([the cis allele entry](#a-cis-allele-is-the-sequence-its-members-make)), so `c.[4A>T;6A>T]` is
`p.(Lys2Tyr)` however it is written. A tool that predicts member by member reads `c.4A>T` as `p.(Lys2Ter)` and `c.6A>T`
as `p.(Lys2Asn)`, the conflict the delins page writes its exception against; written `c.4_6delinsTAT`, the description
gives that tool the right answer too. Members one base apart in two codons, `c.[6A>T;8T>G]` in codons 2 and 3, stay
apart, as the same page says. Grouping runs across both conditions: in `c.[4A>T;6A>T;7C>G]` the first two share a codon
and the third touches the second, so all three are one change.

The codon is a property of the coding sequence, so it applies only to `c.` members inside the CDS. A `g.` or `n.`
member, or one in a UTR or an intron, has none. A `g.` allele and its `c.` projection can therefore normalise to
different shapes, `g.[19A>T;21A>T]` staying two members while `c.[4A>T;6A>T]` becomes one delins. Equivalence compares
the sequences, so the two are still the same change.

Two details of the codon condition:

- **A member's codons come from its justified region**, not from the bases it is written over. A deletion in a run that
  crosses a codon boundary is otherwise in whichever codon it is written in: in `NM_X.1`'s `CTG GCC`, `c.9del` and
  `c.10del` are one deletion, and with `c.12C>T` in codon 4, read by the bases they are written over, `c.[10del;12C>T]`
  would become `c.10_12delinsCT` while `c.[9del;12C>T]` stayed two members. The justified region, c.9_10 for either
  spelling, groups both.
- **An insertion that cannot move** has an empty region. One inside a codon, between its first and second or second and
  third base, belongs to that codon, and one between two codons belongs to neither. `c.[4A>T;5_6insG]` becomes
  `c.4_5delinsTAG`; `c.[5A>T;6_7insG]` stays two members.

Nothing is merged across an exon junction, whether the members touch there or share a codon the exon junction splits. A
merged change would span the exon junction, and a `c.` change across an exon junction
[projects over the intron](#a-range-across-an-exon-junction-is-the-genomic-range): it deletes the intron, which the
members did not. It would also hide where each change is. On `NM_S.1`, which is `NM_X.1` with exon 1 ending at c.5,
`c.[4A>T;6A>T]` projects to two substitutions, `g.[19A>T;31A>T]`, and `c.4_6delinsTAT` to `g.19_31delinsTAT`, a
different genome; `c.[5A>T;6A>T]`, which touch across the exon junction, stay two members, while `c.[6A>T;7C>G]`, both
in exon 2, become `c.6_7delinsTG`. The same holds for `r.`, which normalises as its `c.` or `n.` spelling, and to which
the codon rule applies as it does to `c.`. A member written across an exon junction already names the intron on the
genome, so it is merged with nothing, is normalised alone, and stops a neighbour's shift where it ends up:
`c.[4del;5_6inv]` stays as written rather than move the deletion into the inversion. Where another member shares a base
with it, so that the two can only be written as one change, `normalize` refuses the allele with `UnsupportedOperation`
rather than write a change across the exon junction. The allele still reads, and an ambiguity among such members still
lists its readings.

No shift crosses an exon junction either, as [a single change's does not](#a-shift-stops-at-an-exon-junction), and a
member's justified region stops there too. Shifted across it, `c.4del` in `NM_S.1`'s `AA|A` would become `c.6del`, which
the [genome comparison](#a-cis-allele-is-the-sequence-its-members-make) judges a different change, g.31 deleted rather
than g.19. Inside an allele the crossing shift would move a deletion to the other exon, `c.[4del;7C>A]` becoming
`c.[6del;7C>A]`, which normalises again to `c.7del`, or onto a neighbour, `c.[4del;6A>T]` becoming `c.[6del;6A>T]`, an
overlap. Stopped at the exon junction, they are `c.[5del;7C>A]` and `c.[5del;6A>T]`. Like an identity, the exon junction
bounds the duplication test too. An insertion's shift stops before the exon junction itself, so normalisation never
writes an insertion on one: `c.4_5insAC` stays `c.4_5insAC`, where one place further it would be `c.5_6insCA`, which
projects to either side of the intron. A duplication's shift stops at the exon's last base, as a deletion's does
([the exon junction entry](#a-shift-stops-at-an-exon-junction)), and that is allowed inside an allele too:
`c.[4dup;6A>T]` is written `c.[5dup;6A>T]`. The copy goes on the exon junction, but directly 3' of the base it copies,
so on the genome it is `g.20dup`, and no reader can put it in the other exon. An insertion written on an exon junction,
`c.5_6insC`, names no single place on the genome and
[has no genomic form](#a-range-across-an-exon-junction-is-the-genomic-range); it is left as written and merged with
nothing. An intronic member's extent is computed on the genome, where it has bases. One that meets no other member there
is carried as given, as a single intronic change is, and the exonic members are normalised on the transcript:
`c.[7C>T;5+2T>A;4del]` on `NM_S.1` becomes `c.[5del;5+2T>A;7C>T]`, and `c.[5+1G>C;13T>G]` stays as written. An intronic
member and the members it meets on the genome are merged there, trimmed to what they alter, and written back in
transcript coordinates with intronic offsets: `c.[5A>T;5+1G>C]` is `c.5_5+1delinsTC` and `c.[5+2T>A;5+3A>G]` is
`c.5+2_5+3delinsAG`. The result is not shifted, as a single intronic change is not. It is spelled as an exonic group is:
an insertion of a copy of the bases beside it is their duplication, `c.[6-4dup;6-3dup]` on `NM_S.1`, whose intron ends
`TCCAG`, being `c.6-4_6-3dup`; a set of members that makes the reference is set aside as the identity of the bases it
names, `c.[6-5_6-4insC;6-4del]` being `c.6-5_6-4=` and `c.[5+4delinsA;5+5G>A]` being `c.[5+4=;5+5G>A]`; and an `n.`
allele on a coding transcript is written in `n.`. What the exonic members are written as can reach an intronic member
none of them reached, `c.[3del;4_5del;5+2T>A]` becoming `c.5_5+2del`, so this repeats until nothing changes. A group is
placed where trimming the bases its members are written over leaves it, so two spellings of one deletion in an intronic
run can be written at two places, as two single intronic changes can. An identity is kept as written and joins no group,
and an intronic edit written twice is written once, as the edit it makes.

A transcript allele whose members all project to the genome is read there too, and its normalised form has to make the
same genome. One with no reading on the genome is refused, though it reads on the transcript: on `NM_S.1`,
`c.[5_6delinsAC;3_5dup;3_5=]` replaces g.20 to g.31,
[the range c.5_6 numbers](#a-range-across-an-exon-junction-is-the-genomic-range), and copies g.18 to g.20, so the two
share g.20. An allele with a member that has no genomic form, an insertion at an exon junction or a position known only
to lie in a range, is normalised on the transcript alone.

A positional identity, `c.6=`, is a barrier: it is merged with no change, and no shift enters it, since it says those
bases are as they were. Identities that overlap or touch are written as one, `c.[7_9=;8=]` as `c.7_9=` and
`c.[7_9=;10=]` as `c.7_10=`, since they state the same bases either way; `c.[10=;20=]` stays two members, and so does
`c.[5=;6=]` on `NM_S.1`, whose two bases are in different exons and would, written `c.5_6=`, name the intron between
them. An identity written across an exon junction, `c.4_6=` there, already names the bases either side of the intron,
and what it says of the intron is the projection's question, not normalisation's: it is kept as written and merged with
no other identity, and a member agreeing with it is not cut where it stands. Nothing reaches across an identity either:
a justified region, a group and the test that turns an insertion into a duplication all stay on one side, so
`c.[4A>T;5=;6A>T]` stays three members although c.4 and c.6 share a codon. `c.[4del;6=]` becomes `c.[5del;6=]`, the
deletion stopping at c.5, and `c.[4del;5=]` stays as written. A member that cannot be applied, a copy number or an
uncertain position, is left as written too, in its place among the others, and no shift enters what it reaches for or
inserts where it may insert, which the overlap rule would refuse.

An identity's edge is not an exon junction. An insertion on an exon junction names no single place on the genome, so a
single change's shift stops a base short of one and one written there stays; an insertion beside an identity names one
place, between the last stated base and the next. So an insertion in an allele is placed within the stretch between the
identities either side of it: from its 5'-most place there it slides 3' as far as the stretch allows, onto an identity's
edge if it gets there, and is the duplication of the bases before it where it copies them and none of them is stated.
Every spelling of one insertion is then one: on `ACAACAACAACAA`, `g.[8_12=;12_13insA]` and `g.[8_12=;13dup]` are both
`g.[8_12=;13dup]`, and `g.[3_4insA;5_7=]`, `g.[4_5insA;5_7=]` and `g.[4dup;5_7=]` are all `g.[4dup;5_7=]`. Slid onto an
exon junction or past the last base it stops a base short, as a single change's does. A duplication written over stated
bases is still left as written, since no shift enters an identity: `g.[8_12=;12dup]` stays, though it makes and states
what `g.[8_12=;13dup]` does. Reading it as the insertion it is changes which bases it names, which decides where members
that cancel state bases, so that spelling is the one place one change keeps two normal forms.

The result is not a canonical form. `c.[5A>G;9G>T]` stays two members, and `c.5_9delinsGACTT`, which makes the same
sequence, stays one delins, because a delins that changes a base at each end
[stays where it is](#a-delins-is-reduced-before-it-is-shifted). Equivalence compares sequences, so neither spelling is a
different change; a normalised string is not a key to compare by. The rejected alternative splits the whole difference
from the reference into blocks of changed bases, which would be canonical. It needs an alignment rule to say which bases
an insertion or deletion changes, and it would alter how a single change normalises, `c.5_9delinsGACTT` becoming
`c.[5A>G;9G>T]`, away from the end-trimming biocommons and VRS do.

`normalize` writes the members in order of position along the sequence the allele is written on, as the alleles page
lists them "in genomic order", whatever order they were written in. When every member falls into one group, the result
is the plain description, `c.7_8delinsTG`, not the one-member allele `c.[7_8delinsTG]`.

A group that makes the reference is written as what it states. `c.[4_5insA;5del]` inserts an A and deletes the A after
it; on `NM_X.1`, whose c.4_6 is `AAA`, the members pass the overlap rule and together make the reference. What remains
is a statement that the bases the members are written over, c.4 and c.5, are unchanged, which is how
[equivalence reads it](#a-cis-allele-is-the-sequence-its-members-make), so `normalize` writes `c.4_5=`, and `to_vrs`,
merging them on the genome, renders the reference Allele over those bases. The statement is about the sequence: c.4 and
c.5 read as the reference does, with nothing between them, which is what the members make. It is not a claim that no
member touched them; read as members of one allele, `c.[4_5=;5del]` would be contradictory, but normalisation replaces
the members with the statement rather than writing it beside them.

A member names the positions written in it: a range every base in it, an insertion its two flanks, a duplication the
bases it copies, and a repeat the [whole run](#a-repeat-resolves-to-its-whole-run) it resolves to. There is no widening
over a run the members sit in: `c.4_6=` would claim c.6, which neither member names. So the statement depends on where
the members were written. On the same run, `c.[5_6insA;6del]` is `c.5_6=`, a different statement from `c.4_5=`, where
the equivalent changes written at different places in a run are one change; that follows from comparing statements by
what they name. Whether members cancel depends on the reference, not the text: on `TTTTTTTTTT`, `g.[4_5insA;5del]` makes
`TTTTATTTTT`, which is `g.5T>A`.

A single description can make the reference as well, and is written as the same statement. On `NM_X.1`, c.9_12 is
`GGCC`, its own reverse complement, so `c.9_12inv` is `c.9_12=`; `c.7_9delinsCTG` is `c.7_9=`; and `c.4A[3]`, three
copies of the A that c.4_6 already holds, names the run and is `c.4_6=`. The statement is written only where it states
on the genome what the description does. A run or range across an exon junction would name the intron, so `c.4A[3]` over
`AA|A` stays as written. A transcript repeat can state more on the genome than its run on the transcript: on the minus
strand the genome [counts the copies before the written start](#a-repeat-is-projected-as-its-whole-run), and on either
strand an intron can continue a run past its exon's edge, with whole copies or by completing one the exon begins. Such a
repeat stays as written too: `c.5A[2]` where c.4_6 is `AAA` on the minus strand, since `c.5_6=` would not state c.4,
which the repeat states on the genome; and `c.6GT[1]` where exon 1 ends `GTG` and its intron opens with T, since the
genome's run is two copies, the second straddling the edge, and `c.6_7=` would state only the first. Telling this case
apart reads the genome, which normalising a transcript description otherwise does not need. Such a repeat in an allele
is a statement, and stops a shift, as any member that makes the reference is, and is written the same way, whether it
meets other members or not: `c.[2T>C;5A[2]]` and `c.[5A[2];6A[1]]` stay as written, as does `c.[6GT[2];9+3A>C]`, whose
intronic member the genome's run touches, and `c.[2T>C;6GT[2];8=]` is `c.[2T>C;6GT[2]]`, the identity inside its run
stating nothing it does not. Where the identity its run joins states on the genome all that the repeat does, the
identity is written instead: in `c.[4=;5A[2]]`, `c.4=` states the copy the genome counts before c.5, so the allele is
`c.4_6=`.

Cancelling members beside a change keep their statement as an identity member, since the statement is part of the allele
([the cis allele entry](#a-cis-allele-is-the-sequence-its-members-make)): `c.[4_5insA;5del;13T>G]` becomes
`c.[4_5=;13T>G]`, and `c.[4_5insA;5del;6A>T]` becomes `c.[4_5=;6A>T]`, although its three members would otherwise meet
in one group whose change, trimmed, is `c.6A>T` alone. That is why statements are found before anything is grouped: a
group's sequence does not record which of its members cancelled. A statement written beside a change is written as one
with any identity it meets, `c.[4_5insA;5del;6=]` becoming `c.4_6=`.

A set of cancelling members is a statement only when its span holds no base another member names. That is what lets the
rest of the allele be written on its own: the members set aside change nothing where any other member acts, so what
remains makes the allele's sequence. Two cases fall outside. A set around another change states nothing, and its members
stay with the change: in `c.[4del;5A>T;6_7insA]` the deletion and the insertion cancel, but c.5, which the substitution
changes, lies between them, and the allele is `c.4A>T`. Its effect is `c.4A>T` whichever way it is read, and nothing it
says is lost. Two sets that share a member make an ambiguous description: in `c.[3_4insA;5del;6_7insA]` the deletion
cancels either insertion, and which one is not written. Paired with the first, it states c.3 to c.5 and leaves the
second insertion, `c.[3_5=;6dup]`; paired with the second, it states c.5 to c.7 and leaves the first, which stops at the
statement, `c.[4dup;5_7=]`. Both make the allele's sequence, and they state different bases, so the allele is an
`AmbiguousDescriptionError` with the two as its readings rather than `c.6dup`, which would drop a statement the allele
makes either way. Whether a set qualifies depends only on the members, not on the order they are written or looked at,
and the search is confined to members that meet, since members whose extents do not meet change different places and
cannot cancel each other.

The rejected alternatives were to drop a group that makes the reference, which loses the one thing its members still
say, and to refuse an allele that makes the reference, which would also refuse `c.[10=;20=]` and `c.[7_9=;8=]`,
statements with one reading. `validate` passes such an allele when its stated bases are right.

`to_vrs` does not take this spelling. It projects the allele to the genome and merges there only the members that must
be one Allele to say what the allele does: those that overlap, touch, or would shift into each other. No codon groups
members on the genome, so `c.[4A>T;6A>T]` and its projection `g.[19A>T;21A>T]` are one block of two Alleles, with one
identifier, though `normalize` writes the first `c.4_6delinsTAT`. Each Allele is then fully justified, as VRS places
one, and a delins is not split at the bases it leaves unchanged: `c.4_6delinsTAT` is one Allele, as other VRS producers
keep it. The merging matters: on `GAAAAAG`, `g.[2del;4A>T]` makes `GATAAG` and `g.[6del;4A>T]` makes `GAATAG`; their
deletions both justify over g.2_6, so rendered member by member, as ga4gh.vrs does, they give one block for two
different alleles. Merged first, they are `g.3_4delinsT` and `g.4_5delinsT`, two different Alleles. weaver's rendering
differs from a block of members translated one at a time wherever members meet, and that is where such a block can lose
this information.

A positional identity in the allele bounds the justification. Normalisation keeps a change apart from the bases an
identity names, and no shift enters them, since the identity says they are as they were; a change's region of ambiguity
in the allele stops there too. So each change is justified only as far as the identities either side of it, and changes
whose Alleles then share a base, or where one inserts at a point the other holds or borders, are one Allele; all the
changes that meet so, directly or through another, are merged at once, since one pair merged and written at its own
minimal spelling can move past a third change it meets. Justified past the identity, two changes either side of it in
one run would each span the run, and the block would no longer say which comes first: on `ACAACAACAACAA`, where `CAA`
repeats from g.2, `g.[12_13insA;1_3dup;8_12=]` and `g.[8_12=;12dup;13delinsACAA]` make different sequences and were one
block. Bounded, the first is a copy of `CAA` before g.8 and an A after g.12, and the second one Allele of the two
changes after g.12. On `GCGGGCGGGCGGGCGGGCGGG`, `g.[1_2=;8_9insG;1_4dup;11_12inv]` is one Allele of the three changes
after the identity, `g.13_14insGCCCG` read back, and not that of `g.10_11insCCGGC`. An Allele justified short of its
whole run is not what ga4gh.vrs makes of the change alone, so in such a block weaver's identifier for that member
differs from the one the change has alone; the block's identifier is the key, and it now names one allele.

A protein allele is rendered the same way on its protein, which it is not projected from. Each change is justified
between the identities beside it; changes whose Alleles then share a residue or an insertion point, or touch with no
residue between them left as it was, are one Allele of the change they make together, and an allele that is then one
change is that change's Allele, not a block: `p.[Lys2Asn;Leu3Pro]` has the identifier of `p.Lys2_Leu3delinsAsnPro`. A
change written twice is one change, as the allele is read. Changes that together leave the protein as it is,
`p.[Ala4del;Ala5dup]`, are refused with `UnsupportedOperation`: a nucleotide allele writes them as the identity of what
they name, but a protein allele is not yet read as stating those residues, so that Allele would name a statement
equivalence does not find in the allele. On `MKLAAAYRQ`, `p.[Ala4del;Ala6Gly]` deletes an Ala from the run and changes
the last. Justified one at a time the deletion spans the run, and the block does not say which residues each member
names: read back, the deletion is written 3'-most, `p.Ala6del`, beside a change to the residue it deletes, and the
allele is refused. Merged, it is the Allele of `p.Ala5_Ala6delinsGly`, which makes `MKLAGYRQ` as the allele does. Two
deletions in the run, `p.[Ala4del;Ala5del]`, were two identical Alleles, read back as one deletion; merged, they are
`p.Ala5_Ala6del`.

`from_vrs` reads a `CisPhasedBlock` back the same way: each member is trimmed to its minimal edit, every position of
that edit within the member's justified location is considered, and a combination of positions is a reading when the
overlap rule accepts it, every member makes its own change, and it states only what the block's reference Alleles state.
Where every reading makes one sequence, that is the answer, normalised as one allele by this rule. A block's members are
fully justified one at a time (ga4gh.vrs 2.3.1's translator justifies each Allele, and its block normalisation only
sorts them by digest), and justified locations can overlap where the edits do not: the deletion of `g.[3_5del;7A>T]` on
`TTCAGCAGTT` is justified over g.3_8, which holds g.7. VRS 1.3's `Haplotype` was "a set of non-overlapping Allele
members"; 2.0.1's `CisPhasedBlock` drops the condition. Read back one at a time, the members are either
`g.[6_8del;7A>T]`, an overlap weaver refuses, or overlapping justified spans, which are not a description; grouping is
the only reading that returns an answer. Of the deletion's positions g.3_5, g.4_6, g.5_7 and g.6_8, the first two pass
beside `g.7A>T` and both make `TTCTGTT`, so the block reads back as `g.4_7delinsT`. A block whose members' minimal edits
can be placed in ways that make different sequences, as a ga4gh.vrs block for either `GAAAAAG` allele above can, is
[ambiguous](#an-ambiguous-description-is-an-error-that-lists-its-readings), and reading it back gives both; with several
such sets, every combination of their readings is listed. A block no position reads, a deletion of g.2 beside `g.2A>T`,
is contradictory, a `ValidationError`.

Every member makes its own change: two members placed as one edit would be read once, and a reading that drops a member
is not the block. On `GAAAAAG`, two identical Alleles deleting an A from the run delete two, `g.5_6del`, and in a run of
twenty-five As two deletions and an insertion of an A make `g.25del`. Two insertions at one point are the exception:
placed as one, they are one copy written twice or two copies, and the block reads back as
[that ambiguity](#overlapping-members-of-a-cis-allele-need-one-reading). A reading states nothing a member does not: a
deletion and an insertion placed side by side would cancel and state the bases between them, which the block does not.

weaver's own blocks need the same reading. `NM_X.1:c.[9_12inv;3_8del]` renders as an identity over c.9_12, whose `GGCC`
is its own reverse complement, beside a deletion justified up to it; read back one at a time, the deletion would be
placed at its 3'-most spelling alone, on c.9. Placed together it reads back as `NC_X.1:g.[18_23del;24_27=]`. Where some
readings render as the block's own Alleles, as one weaver wrote does, only those count, an insertion of the bases before
it written as their duplication for this, as `normalize` writes it: so `g.[1dup;2_12dup;6_10=]` on `CGCCTAGTTGGTAAG`
reads back as itself, not as another allele of the same sequence with another identifier. The positions tried together
are those of members whose locations overlap or touch, every combination of them, and a set with more than 16,384
combinations is refused with `UnsupportedOperation` rather than tried; a protein block is read member by member, each
placed 3'-most within its own location rather than along the whole protein, so that a change weaver justified short of
an identity comes back short of it, and its members written in residue order as a nucleotide block's come back in genome
order, whatever order the block lists them in. A block weaver wrote reads back as an allele with its identifier, and the
same sequence and statements as the allele, though not always in the spelling `normalize` writes: changes `to_vrs` made
one Allele come back as one change, `g.[8_12=;12dup;13delinsACAA]` as `g.[8_12=;13delinsAACAA]`.

**Example** (`NM_X.1` and `NC_X.1` as in [the cis allele entry](#a-cis-allele-is-the-sequence-its-members-make); c.4_12
reads `AAACTGGCC`, codons 2 to 4, and c.4 is g.19; `NM_S.1` is `NM_X.1` with exon 1 ending at c.5, so c.4_9 reads
`AA|ACTG` across the exon junction):

```text
                                  makes
on TTCAGCAGTT:
X:g.[3_5del;7A>T]                 TTCTGTT      →  X:g.4_7delinsT       one at a time: g.[6_8del;7A>T], an overlap
block of g.3_8 → CAG, g.7 → T      TTCTGTT      →  X:g.4_7delinsT       from_vrs: the deletion placed at g.3_5 or g.4_6
X:g.[4A>T;6_8del]                 TTCTGTT      →  X:g.4_7delinsT
X:g.4_7delinsT                    TTCTGTT      →  X:g.4_7delinsT
on TCTCT:
X:g.[1del;2del;5del]              TC           →  X:g.3_5del           grouped once: g.[4_5del;5del], an overlap;
                                                                       skipping that shift: g.[1_2del;5del]
on CTCTT:
X:g.[1del;2del;4del]              CT           →  X:g.3_5del           grouped once: g.[3_4del;5del], whose members touch
on AAATAAAA:
X:g.[1_3del;4del;6A>T]            ATAA         →  X:g.2_6delinsT       grouped once: g.[4_7del;6A>T], an overlap
on ACACCCCGC:
X:g.[4del;7_9delinsCGG]           ACACCCGG     →  X:g.7_9delinsGG      by the trimmed delins: g.[7del;7_9delinsCGG]

                                  c.4_12 becomes
NM_X.1:c.[7C>T;8T>G]              AAATGGGCC    →  NM_X.1:c.7_8delinsTG     the members touch
NM_X.1:c.[4del;7C>A]              AAATGGCC     →  NM_X.1:c.7del            one at a time: c.[6del;7C>A]
NM_X.1:c.[7C>A;7_8insC]           AAAACTGGCC   →  NM_X.1:c.6dup            one at a time: c.[7C>A;7dup]
NM_X.1:c.[4A>T;6A>T]              TATCTGGCC    →  NM_X.1:c.4_6delinsTAT    one codon
NM_X.1:c.[4A>T;6A>T;7C>G]         TATGTGGCC    →  NM_X.1:c.4_7delinsTATG   one codon, then touching
NM_X.1:c.[6A>T;8T>G]              AATCGGGCC    →  NM_X.1:c.[6A>T;8T>G]     two codons, c.7 unchanged between
NM_X.1:c.[4A>T;5_6insG]           TAGACTGGCC   →  NM_X.1:c.4_5delinsTAG    the insertion is inside codon 2
NM_X.1:c.[5A>T;6_7insG]           ATAGCTGGCC   →  NM_X.1:c.[5A>T;6_7insG]  the insertion is between codons 2 and 3
NC_X.1:g.[19A>T;21A>T]            TATCTGGCC    →  NC_X.1:g.[19A>T;21A>T]   no codon on g.
NM_X.1:c.[5A>G;9G>T]              AGACTTGCC    →  NM_X.1:c.[5A>G;9G>T]     c.6_8 unchanged between
NM_X.1:c.5_9delinsGACTT           AGACTTGCC    →  NM_X.1:c.5_9delinsGACTT  the same sequence, another string
NM_X.1:c.[10del;12C>T]            AAACTGCT     →  NM_X.1:c.10_12delinsCT   the deletion in codon 4, as written
NM_X.1:c.[9del;12C>T]             AAACTGCT     →  NM_X.1:c.10_12delinsCT   written in codon 3; its region, c.9_10, reaches codon 4

                                  c.4_9 becomes
NM_S.1:c.[5A>T;6A>T]              ATTCTG       →  NM_S.1:c.[5A>T;6A>T]     they touch across the junction
NM_S.1:c.[4A>T;6A>T]              TATCTG       →  NM_S.1:c.[4A>T;6A>T]     codon 2 is split by the intron
NM_S.1:c.[6A>T;7C>G]              AATGTG       →  NM_S.1:c.6_7delinsTG     both in exon 2
NM_S.1:c.[4del;7C>A]              AAATG        →  NM_S.1:c.[5del;7C>A]     the deletion stops at the junction
NM_S.1:c.[4del;6A>T]              ATCTG        →  NM_S.1:c.[5del;6A>T]     the same
NM_S.1:c.4_5insAC                 AACAACTG     →  NM_S.1:c.4_5insAC        not onto the junction, c.5_6insCA
NM_S.1:c.[4dup;6A>T]              AAA|TCTG     →  NM_S.1:c.[5dup;6A>T]     the copy against c.5: g.20dup
NM_S.1:c.[5=;6=]                  AA|ACTG      →  NM_S.1:c.[5=;6=]         identities in two exons stay apart
NM_S.1:c.[6-4dup;6-3dup]          TCCCCAG      →  NM_S.1:c.6-4_6-3dup      the intron's end; not shifted
NM_S.1:c.[5+4delinsA;5+5G>A]      GTAAA        →  NM_S.1:c.[5+4=;5+5G>A]   c.5+4 written back: a statement
NM_X.1:c.[4del;6=]                AACTG        →  NM_X.1:c.[5del;6=]       no shift enters c.6
on ACAACAACAACAA:
X:g.[8_12=;12_13insA]             …CAAACA      →  X:g.[8_12=;13dup]        past the identity's edge
X:g.[4_5insA;5_7=]                ACAAACA…     →  X:g.[4dup;5_7=]          against the identity, a copy of g.4
X:g.[8_12=;12dup]                 …CAAACA      →  X:g.[8_12=;12dup]        it copies a stated base: left as written
on GAAAAAG:
X:g.[2del;4A>T]                   GATAAG       →  X:g.3_4delinsT           both deletions justify over g.2_6
X:g.[6del;4A>T]                   GAATAG       →  X:g.4_5delinsT
block of g.2_6 → AAAA, g.4 → T     GATAAG or GAATAG  →  ambiguous: X:g.3_4delinsT | X:g.4_5delinsT

                                  c.*1_*5 becomes
NM_X.1:c.[*1C>A;*3G>T]            ACTTA        →  NM_X.1:c.[*1C>A;*3G>T]   no codon outside the CDS

                                  c.4_12 becomes; c.13 is outside it
NM_X.1:c.[4_5insA;5del]           AAACTGGCC    →  NM_X.1:c.4_5=            the bases the members name
NM_X.1:c.[4_5insA;5del;13T>G]     AAACTGGCC    →  NM_X.1:c.[4_5=;13T>G]    the cancelling group keeps its statement
NM_X.1:c.[4_5insA;5del;6=]        AAACTGGCC    →  NM_X.1:c.4_6=            the two statements touch
NM_X.1:c.[4_5insA;5del;6A>T]      AATCTGGCC    →  NM_X.1:c.[4_5=;6A>T]     the statement is found before grouping
NM_X.1:c.[4del;5A>T;6_7insA]      TAACTGGCC    →  NM_X.1:c.4A>T            the cancelling pair surrounds c.5: no statement
NM_X.1:c.[3_4insA;5del;6_7insA]   AAAACTGGCC   →  ambiguous: c.[3_5=;6dup] | c.[4dup;5_7=]
NM_X.1:c.[9_12inv;13T>G]          AAACTGGCC    →  NM_X.1:c.[9_12=;13T>G]   one member is the statement
NM_X.1:c.[10=;20=]                AAACTGGCC    →  NM_X.1:c.[10=;20=]       two statements, apart
NM_X.1:c.[7_9=;8=]                AAACTGGCC    →  NM_X.1:c.7_9=
NM_X.1:c.[7_9=;10=]               AAACTGGCC    →  NM_X.1:c.7_10=           statements that touch are one
NM_X.1:c.[5_6insA;6del]           AAACTGGCC    →  NM_X.1:c.5_6=            written elsewhere in the run, another statement
NM_X.1:c.9_12inv                  AAACTGGCC    →  NM_X.1:c.9_12=           GGCC is its own reverse complement
NM_X.1:c.7_9delinsCTG             AAACTGGCC    →  NM_X.1:c.7_9=
NM_X.1:c.4A[3]                    AAACTGGCC    →  NM_X.1:c.4_6=            the run it resolves to
on TTTTTTTTTT:
X:g.[4_5insA;5del]                TTTTATTTTT   →  X:g.5T>A                 here the members change a base
```

- **Differs:** a block assembled from members each translated by ga4gh.vrs 2.3.1, whose translator fully justifies an
  Allele by default and whose `normalize.py::_normalize_cis_phased_block` only sorts members by digest, makes
  `g.[2del;4A>T]` and `g.[6del;4A>T]` on `GAAAAAG` one block; weaver merges meeting members first and renders two
  Alleles.
- **Others:** biocommons 1.5.7 does not parse cis alleles; mavehgvs, VariantValidator and ClinVar not checked.
- **Spec (differs on one point):**
  [deletion-insertion](https://hgvs-nomenclature.org/stable/recommendations/DNA/delins/): "changes involving two or more
  consecutive nucleotides are described as deletion/insertion (delins) variants"; "two variants separated by one or more
  nucleotides should be described individually and not as a "delins""; and the exception, "two variants separated by one
  nucleotide, together affecting one amino acid, should be described as a "delins"", which "prevents tools predicting
  the consequences of a variant to make conflicting and incorrect predictions". Grouping by extent until nothing
  changes, the codon rule's reach to members further apart in one codon, and keeping exons apart are weaver's reading.
  The departure: merging can write a delins where the page would describe changes separately, by touch through a
  justified region and by the codon rule, which also merges changes that do not "together affect one amino acid", as a
  frameshift does not (`c.[9del;12C>T]` becomes `c.10_12delinsCT`). `g.[4del;7_9delinsCGG]` on `ACACCCCGC` becomes
  `g.7_9delinsGG`, though `g.[7del;9C>G]` makes the same sequence with an unchanged base between. Merging the members
  that meet is what keeps normalisation sequence-preserving and idempotent, so weaver merges.

<details>
<summary><strong>Tests asserting this choice (138)</strong></summary>

`cis_phased_test::members_that_meet_no_other_normalise_alone_and_validate_one_by_one`,
`::a_single_variant_that_makes_the_reference_is_its_statement`, `::members_in_one_run_are_written_as_one_change`,
`::members_justified_over_one_run_are_merged_before_either_is_shifted`,
`::an_extent_holds_the_bases_a_member_is_written_over`, `::touching_members_are_one_delins`,
`::an_allele_merged_whole_is_a_plain_variant`, `::a_group_can_reduce_to_a_deletion`,
`::a_group_can_reduce_to_a_duplication`, `::members_with_an_unchanged_base_between_stay_apart`,
`::members_in_one_codon_are_one_delins`, `::members_one_base_apart_in_two_codons_stay_apart`,
`::grouping_runs_across_touch_and_codon`, `::a_genomic_allele_has_no_codon`, `::members_outside_the_cds_have_no_codon`,
`::an_insertion_inside_a_codon_joins_it`, `::an_insertion_between_two_codons_joins_neither`,
`::a_deletion_across_two_codons_groups_by_its_region`, `::members_in_a_codon_split_by_an_intron_stay_apart`,
`::members_touching_across_a_junction_stay_apart`, `::members_touching_in_one_exon_beside_a_junction_are_one_change`,
`::a_deletion_in_an_allele_stops_at_its_exons_last_base`, `::a_duplication_in_an_allele_stops_at_its_exons_last_base`,
`::a_shift_stops_short_of_an_identity`, `::a_change_against_an_identity_does_not_move`,
`::an_insertion_after_an_identity_is_written_3_prime_most_beyond_it`,
`::an_insertion_before_an_identity_copying_the_base_before_it_is_its_duplication`,
`::members_are_written_in_order_of_position`, `::a_non_coding_allele_is_normalised_on_its_transcript`,
`::an_rna_allele_is_normalised_as_its_coding_spelling`,
`::a_cancelling_allele_is_the_identity_of_the_bases_its_members_name`,
`::members_that_cancel_on_one_reference_change_a_base_on_another`,
`::a_cancelling_group_beside_a_change_leaves_an_identity`,
`::cancelling_members_that_would_meet_a_change_are_still_a_statement`,
`::cancelling_members_around_a_change_are_part_of_it`,
`::a_single_member_that_makes_the_reference_beside_a_change_is_a_statement`,
`::a_change_is_cut_at_an_agreeing_identity`, `::a_part_cut_at_an_identity_that_changes_nothing_is_dropped`,
`::a_change_every_part_of_which_agrees_with_the_reference_is_a_statement`,
`::a_cut_member_that_makes_the_reference_states_its_bases_beside_a_change`, `::identities_that_meet_are_written_as_one`,
`::a_cancelling_group_beside_an_identity_is_written_as_one_statement`, `::identities_apart_stay_apart`,
`::an_identity_across_a_junction_is_not_merged_with_one_inside_an_exon`, `::identities_in_two_exons_stay_apart`,
`::members_sharing_bases_across_an_exon_junction_are_refused`,
`::members_sharing_bases_across_an_exon_junction_still_read`,
`::a_member_across_an_exon_junction_stops_a_neighbours_shift`,
`::members_beside_a_member_across_an_exon_junction_do_not_shift_onto_it`,
`::a_redundant_member_agreeing_with_a_cut_change_does_not_stop_the_cut`,
`::an_intronic_member_a_merged_change_reaches_joins_it`,
`::a_change_cut_at_an_identity_states_nothing_a_restating_member_changes`,
`::a_transcript_allele_is_not_written_as_another_genome`,
`::a_transcript_allele_with_a_member_inserting_at_a_junction_normalises_on_the_transcript`,
`::a_transcript_allele_with_an_uncertain_member_normalises_on_the_transcript`,
`::an_ambiguity_across_an_exon_junction_lists_its_readings`,
`::a_member_without_a_sequence_is_kept_as_written_in_its_place`,
`::a_merged_change_is_not_written_where_unstated_bases_are_inserted`,
`::an_intronic_member_apart_from_the_exons_is_kept_as_written`,
`::a_splice_site_member_that_meets_nothing_is_kept_as_written`,
`::an_allele_with_a_splice_site_member_renders_as_a_block`,
`::an_intronic_member_and_an_exonic_member_it_meets_are_one_change`, `::an_intronic_change_is_not_shifted`,
`::intronic_members_on_the_minus_strand_are_one_change`, `::an_rna_allele_with_intronic_members_is_written_in_rna`,
`::intronic_members_that_meet_are_one_change`, `::an_intronic_member_written_twice_is_one_member`,
`::an_intronic_edit_written_two_ways_is_written_once_whatever_the_order`, `::an_identity_joins_no_intronic_group`,
`::an_exonic_member_sharing_bases_with_an_intronic_group_joins_it`, `::an_intronic_group_can_be_written_in_the_exon`,
`::a_tandem_copy_in_an_intronic_group_is_a_duplication`,
`::a_tandem_copy_in_an_intronic_group_on_the_minus_strand_is_a_duplication`,
`::an_intronic_group_that_makes_the_reference_is_the_identity_of_its_bases`,
`::an_intronic_member_that_makes_the_reference_beside_a_change_is_a_statement`,
`::a_non_coding_allele_on_a_coding_transcript_writes_its_intronic_group_back`,
`::members_sharing_bases_across_a_statement_are_refused`, `::normalising_an_ambiguous_allele_raises_with_its_readings`,
`::normalising_a_contradictory_allele_raises`, `::normalising_an_allele_whose_readings_are_not_listed_raises`,
`::members_justified_over_one_run_render_as_the_allele_they_make`,
`::a_block_whose_justified_members_overlap_reads_back_as_the_allele_they_make`,
`::a_block_whose_members_can_be_placed_to_make_two_sequences_is_ambiguous`,
`::an_allele_whose_rendered_members_overlap_round_trips_through_vrs`,
`::a_block_whose_members_change_one_base_two_ways_is_contradictory`,
`::an_allele_reads_back_from_its_block_as_it_normalises`,
`::an_ambiguous_block_lists_the_readings_of_every_ambiguous_set`,
`::identical_members_of_a_block_each_make_their_change`,
`::a_block_of_changes_in_a_run_reads_back_as_the_change_they_make`,
`::alleles_making_different_sequences_across_an_identity_have_different_vrs_identifiers`,
`::alleles_across_an_identity_read_back_from_their_blocks`,
`::changes_meeting_after_an_identity_render_as_the_one_change_they_make_together`,
`alleles_with_one_vrs_identifier_say_one_thing` (property); `::an_ambiguity_carries_its_readings` and
`::cancelling_sets_that_share_a_member_stay_ambiguous_beside_many_other_statements`, the ambiguity of two sets that
share a member, which reading the allele already refuses;
`vrs_round_trip_test::a_protein_block_reads_back_in_residue_order`,
`::to_vrs_refuses_a_protein_allele_inserting_twice_at_one_point`,
`::to_vrs_refuses_a_protein_allele_changing_one_residue_two_ways`,
`::a_protein_block_changing_one_residue_two_ways_does_not_read_back`,
`::a_protein_block_inserting_twice_after_the_last_residue_does_not_read_back`,
`::a_protein_deletion_in_a_run_beside_a_change_to_its_last_residue_reads_back`,
`::a_protein_duplication_in_a_run_beside_a_change_to_its_last_residue_reads_back`,
`::two_protein_deletions_in_one_run_read_back_as_both`,
`::a_protein_member_meeting_none_stays_its_own_member_of_the_block`,
`::a_protein_deletion_in_a_run_beside_an_identity_reads_back_short_of_it`,
`::a_protein_duplication_in_a_run_beside_an_identity_reads_back_short_of_it`,
`::a_protein_allele_that_is_one_change_renders_as_its_allele`,
`::spellings_of_one_protein_allele_beside_an_identity_have_one_vrs_identifier`,
`::protein_changes_that_touch_render_as_the_one_change_they_make`, `::a_protein_change_written_twice_renders_once`,
`::a_protein_duplication_written_twice_renders_once`, `::a_protein_insertion_copying_a_stated_residue_reads_back`,
`::to_vrs_refuses_protein_changes_that_together_leave_the_protein_as_it_is`;
`repeat_projection_test::a_repeat_that_makes_the_reference_is_left_as_written_where_the_genome_counts_more`,
`::a_repeat_that_makes_the_reference_is_left_as_written_where_the_intron_continues_its_run`,
`::a_repeat_that_makes_the_reference_is_left_as_written_where_the_intron_completes_a_copy`,
`::a_repeat_that_makes_the_reference_inside_a_plus_strand_exon_normalises_without_the_genome`;
`cis_phased_test::a_repeat_member_the_intron_continues_with_whole_copies_is_left_as_written`,
`::a_repeat_member_whose_genome_run_touches_an_intronic_member_is_left_beside_it`,
`::a_repeat_member_the_intron_completes_a_copy_of_is_left_as_written`,
`::a_repeat_member_whose_genome_run_starts_before_it_on_the_minus_strand_is_left_as_written`,
`::a_repeat_member_whose_runs_agree_is_its_statement`,
`::a_repeat_member_is_its_statement_where_an_identity_beside_it_states_the_rest_of_its_run`,
`::a_repeat_member_is_written_beside_an_identity_that_does_not_state_its_run`,
`::a_repeat_member_that_meets_an_identity_inside_its_run_is_left_as_written`,
`::repeat_members_that_meet_on_the_minus_strand_are_left_as_written`,
`::a_repeat_member_inside_an_identity_across_a_junction_is_left_as_written_once`;
`exon_junction_test::a_repeat_at_its_own_count_across_the_junction_is_not_written_as_an_identity`;
`a_single_variant_that_makes_the_reference_normalises_to_its_statement`, `normalising_a_cis_allele_keeps_its_sequence`,
`normalising_a_cis_allele_twice_is_normalising_it_once`, `normalising_a_cis_allele_keeps_its_stated_bases`,
`normalising_a_cis_allele_does_not_depend_on_member_order`,
`normalising_a_transcript_cis_allele_keeps_its_genomic_sequence`, `a_cis_allele_read_back_from_vrs_makes_its_sequence`,
`the_generated_alleles_mostly_normalise` and `the_generated_transcript_alleles_are_mostly_read` (properties);
`tests/test_cis_phased.py::test_an_allele_normalised_to_one_change_comes_back_as_a_plain_variant`.

</details>

## Protein consequences

Protein consequences are read from codons, not from a diff of two protein strings. The rules that follow all bear on
where the stop is. The unit-test examples below use the coding sequence `ATG AAA CTG GCC TAT CGC TAA` (Met Lys Leu Ala
Tyr Arg Ter) followed by a 3'UTR, and their `c.` spellings are read from the 0-based ranges the tests assert.

### The declared CDS end is the stop

> **The reference protein ends where the transcript record declares the CDS ends, when that codon really is a stop; only
> a loosely marked CDS end falls back to the first stop in the translation.**

A selenocysteine `TGA` inside the CDS is therefore not a stop.

**Example** (SEPN1 has selenocysteine codons at 127 and 462; a toy CDS `ATG AAA TGA CTG TAA` reads Met Lys Sec Leu Ter):

| Input                  |     | Output                      | Note                                         |
| :--------------------- | :-: | :-------------------------- | :------------------------------------------- |
| `NM_020451.2:c.943G>A` | `→` | `NP_065184.2:p.(Gly315Ser)` | weaver                                       |
|                        | `→` | `NP_065184.2:p.?`           | biocommons, seeing two in-frame stops        |
| `toy c.10C>G`          | `→` | `p.Leu4Val`                 | codon 4 is after the TGA and still residue 4 |

- **Differs:** biocommons.
- **Not checked:** VariantValidator.
- **Spec (silent):** none; the nomenclature assumes the reference protein is known.

<details>
<summary><strong>Tests asserting this choice (2)</strong></summary>

`src/protein.rs::a_selenocysteine_codon_is_not_the_stop`; `real_transcripts_test::biocommons_real_transcript_cases`
(MULTISTOP01, a recorded difference).

</details>

______________________________________________________________________

### The protein is read as its record writes it

> **The codon the record annotates as the start codon is read as Met, whatever it is, and a selenocysteine `TGA` before
> the stop as Sec, so a predicted description names the residues the protein record has and the protein a coding change
> leaves is the record with the change made.**

Residue 1 is set by the initiator tRNA, Met-tRNAi, the only tRNA that can start translation, so the first residue of
every protein is Met whichever codon it pairs with. Which codon is the start is a curated fact about each transcript,
recorded by the transcript model; nothing about the codon itself decides it. Some transcripts start at a codon other
than `ATG`: WT1's `NM_000378.6` and VEGFA's `NM_001025366.3` at a `CTG`, and residue 1 of `NP_000369.4` is Met. Read
codon by codon, the transcript would start with Leu. The protein a coding change leaves would then disagree with the
record at residue 1, so a frameshift ClinVar writes `p.Leu299fs` would not begin it, and a description naming `Leu1`
would not read back on the record. A selenoprotein's in-frame `TGA` is the same case: the record writes `U`, the stop
rule ([above](#the-declared-cds-end-is-the-stop)) already reads past it, and a change there is a change of `Sec3`, not
of `Ter3`. In the protein a change leaves, a `TGA` is Sec where the change leaves the sequence as it was: before the
change, or after an in-frame change. That is read from the two sequences rather than from where the change is written,
so every spelling of one change reads alike, and a copy of the Sec codon is Sec. A `TGA` the change makes is a stop, so
`TGA>TAA` is `p.(Sec3Ter)`.

The rule takes the transcript model's word for where translation starts and does not second-guess the codon. A change
that leaves the first codon as it is leaves Met. A change to the first codon cannot change residue 1, which is Met
whatever the codon; it changes whether and where translation starts, which is not predicted, so on a `CTG` start
`c.1C>T` is `p.(Met1?)`, as `c.1A>T` is on an `ATG` start
([changes to the start codon](#a-change-to-the-start-codon-is-an-unknown-change-from-met1)).

**Example** (a toy CDS `CTG AAA CTG GCC TAT CGC TAA` whose record is `MKLAYR`; one with `TGA` at codon 3, `MKUAYR`):

| Input                |     | Output                                               |
| :------------------- | :-: | :--------------------------------------------------- |
| `CTG start c.6dup`   | `→` | protein left `MKTGLSLTV`, not `LKTGLSLTV`            |
| `CTG start c.1C>T`   | `→` | `p.(Met1?)`                                          |
| `CTG start c.1_3=`   | `→` | `p.(Met1=)`                                          |
| `TGA at 3  c.12dup`  | `→` | protein left `MKUALSLTV`, not `MK*ALSLTV`            |
| `TGA at 3  c.7T>C`   | `→` | `p.(Sec3Arg)`, not `p.(Ter3Arg)`                     |
| `TGA at 3  c.8G>A`   | `→` | `p.(Sec3Ter)`                                        |
| `TGA at 3  c.7_9dup` | `→` | `p.(Sec3dup)`, as `c.9_10insTGA`                     |
| `AAA start c.6dup`   | `→` | protein left `MKTGLSLTV`: the annotated start is Met |

- **Others:** not checked.
- **Spec (silent):** none on a start that is not `ATG`; the nomenclature numbers the initiating Met as residue 1.

<details>
<summary><strong>Tests asserting this choice (19)</strong></summary>

`equivalence_test::a_non_aug_start_predicts_the_protein_the_record_names`,
`::a_selenoprotein_predicts_the_protein_the_record_names`,
`::a_change_to_a_non_aug_start_codon_is_an_unknown_change_from_met1`,
`::a_non_aug_initiator_unchanged_is_met1_unchanged`, `::a_non_aug_start_has_a_protein_allele`,
`::an_aaa_annotated_start_reads_as_met`, `::a_change_at_a_selenocysteine_is_named_at_sec`,
`::a_change_at_a_selenocysteine_is_its_prediction_confirmed`, `::a_selenocysteine_unchanged_is_named_at_sec`,
`::a_stop_made_of_a_selenocysteine_codon_is_a_stop`, `::a_stop_inserted_over_a_selenocysteine_codon_ends_the_protein`,
`::a_selenocysteine_after_an_in_frame_deletion_stays_one`,
`::a_codon_deleted_before_a_selenocysteine_in_any_spelling_is_a_deletion`,
`::a_delins_that_rewrites_a_selenocysteine_codon_as_itself_keeps_it`,
`::a_duplicated_selenocysteine_codon_is_a_selenocysteine`,
`::a_selenocysteine_codon_inserted_after_its_copy_is_the_same_duplication`,
`::a_frameshift_from_a_non_aug_start_is_the_frameshift_written_without_its_length`,
`::a_frameshift_past_a_selenocysteine_is_the_frameshift_written_without_its_length`,
`::a_non_aug_start_codon_made_atg_is_an_unknown_change_from_met1`.

</details>

______________________________________________________________________

### A frameshift that starts at the stop is an extension

> **When the first changed residue is the stop, the protein is extended, not shifted.**

An out-of-frame deletion or insertion in the stop codon that leaves every preceding amino acid intact extends the
C-terminal end of the protein to the next in-frame stop and is written as an extension (`extTerN`) rather than a
frameshift (agreeing with ClinVar on five stop-codon indels in the 100,000-variant sample).

**Example** (ATM; and the toy CDS with 3'UTR `CCG TAT AA`):

| Input                          |     | Output                              | Note                                              |
| :----------------------------- | :-: | :---------------------------------- | :------------------------------------------------ |
| `NM_000051.3:c.9170_9171delGA` | `→` | `NP_000042.3:p.(Ter3057PheextTer4)` |                                                   |
| `toy c.20_21del`               | `→` | `p.Ter7SerextTer2`                  | the AA of the stop TAA goes: extension            |
| `toy c.17_18del`               | `→` | `p.Arg6LeufsTer4`                   | two bases earlier, Arg6 changes first: frameshift |

- **Agrees:** biocommons and ClinVar.
- **Spec (agrees):** [extension](https://hgvs-nomenclature.org/stable/recommendations/protein/extension/): "the variant
  extends the amino acid sequence at the C-terminal end and is therefore by definition an extension".

<details>
<summary><strong>Tests asserting this choice (3)</strong></summary>

`src/protein.rs::a_frameshift_in_the_stop_codon_is_an_extension`, `::stop_loss_is_an_extension_to_the_next_stop`;
`real_transcripts_test::biocommons_real_transcript_cases` (EXT01 to EXT06).

</details>

______________________________________________________________________

### Residues added before a kept stop are an extension

> **A change that adds residues after the last one is an extension, whether it loses the stop codon or leaves it to be
> read again after them. One that keeps the stop and changes only residues before it is that change, and a stop codon
> rewritten as a stop is no change.**

An insertion before the stop, written 3'-most, puts its residues after the last one, so the protein is the reference
extended at its C-terminal end, which HGVS describes as an extension whether the residues came from an insertion, a
duplication or a lost stop. Reading it so also makes one protein one description: `toy c.19T>C`, which loses the stop,
and `c.18_19insCAACCG`, which keeps it, make the same protein and are both `p.Ter7GlnextTer2`.

Whether the stop is kept is read from the two sequences, not from where the edit is written, so every spelling of one
change reads alike. A stop codon outside the bases that differ is kept, and one a deletion cuts is kept if the deletion
can be placed wholly before it along the repeat it lies in. Otherwise the bases that differ, and only those, are
aligned, a substitution costing one and a run of inserted or deleted bases its length and two more for opening it; the
stop is kept when an alignment that costs no more matches its codon to a stop codon read in frame. A change that keeps
it is described by what it does before the stop; what it does to the 3'UTR, in frame or not, is no change to the
protein. Both limits matter for a deletion that runs from the CDS through the stop into the 3'UTR: with unit costs, or
with bases the edited transcript shares with the reference in the alignment, the deletion could be read as several
scattered around the stop codon, matched to a stop the 3'UTR brings into frame, and `NM_001110792.2:c.1077_*29del` read
as a change before a kept stop rather than the frameshift it is. A replacement that puts a stop codon where the
reference's was keeps it, as a stop codon rewritten as a stop does.

The alignment is kept to a band of diagonals around the bases the change adds or removes, widened until no cheapest
alignment can lie outside it, so the answer is exact; a 4,200-base inversion over the stop of a 15 kb CDS takes about
100 ms, a 10,000-base one about 550 ms. A change whose band would need more than 2^28 pairs of bases aligned is refused
with an error that says so, rather than read as keeping or losing the stop.

**Example** (CDS `ATG CTG TTT GTA TTG TGT CGT CTT TAA`, Met Leu Phe Val Leu Cys Arg Leu Ter; and the toy CDS with 3'UTR
`CCG TAG`):

| Input                           |     | Output                  | Note                                                   |
| :------------------------------ | :-: | :---------------------- | :----------------------------------------------------- |
| `c.21_22insTTGTCT`              | `→` | `p.Ter9SerextTer2`      | Ser Leu follow Leu8, written 3'-most                   |
| `toy c.18_19insCAA`             | `→` | `p.Ter7GlnextTer1`      | as `c.19_21delinsCAATAA` and `c.19_*3delinsCAATAA`     |
| `toy c.18_19insCAACCG`          | `→` | `p.Ter7GlnextTer2`      | as `c.19T>C`, which loses the stop                     |
| `toy c.13_18dup`                | `→` | `p.Ter7TyrextTer2`      | not `p.Tyr5_Arg6dup`                                   |
| `toy c.16_21delinsTGGTAA`       | `→` | `p.Arg6Trp`             | TAA rewritten as TAA                                   |
| `toy c.16_*3delinsTGGTAA`       | `→` | `p.Arg6Trp`             | and the 3'UTR's CCG deleted                            |
| `toy c.16_21delinsGGCTAAC`      | `→` | `p.Arg6Gly`             | `c.[16C>G;*2dup]`: the frame shifts only past the stop |
| `toy c.16_21delinsGGCGCTAACTAA` | `→` | `p.Arg6delinsGlyAlaAsn` | as `c.16_17delinsGGCGCTAA`, the same sequence          |

- **Agrees:** biocommons, which writes `toy c.18_19insCAA` as `p.(Ter7GlnextTer1)`, `c.21_22insTTGTCT` as
  `p.(Ter9SerextTer2)` and `toy c.13_18dupTATCGC` as `p.(Ter7TyrextTer2)`.
- **Differs:** ClinVar, which writes residues inserted before the stop as an insertion between the last residue and the
  stop, e.g. `NP_112205.2:p.Ala453_Ter454insGluAla`, and residues duplicated before it as a duplication,
  `p.Tyr5_Arg6dup` for `toy c.13_18dup`; equivalence grades each spelling against the extension as the same protein.
- **Not checked:** VariantValidator.
- **Spec (agrees):** [insertion](https://hgvs-nomenclature.org/stable/recommendations/protein/insertion/): "insertions
  extending the full-length amino acid sequence at the C-terminal end with one or more amino acids are described as an
  Extension"; [duplication](https://hgvs-nomenclature.org/stable/recommendations/protein/duplication/): "duplications
  extending the amino acid sequence at the C-terminal end with one or more amino acids are described as an Extension".

<details>
<summary><strong>Tests asserting this choice (15)</strong></summary>

`src/protein.rs::an_insertion_before_the_last_residue_that_repeats_it_is_an_extension`,
`::residues_inserted_before_a_kept_stop_are_an_extension_however_the_edit_ends`,
`::residues_duplicated_before_the_stop_are_an_extension`,
`::an_in_frame_change_that_rewrites_the_stop_as_a_stop_keeps_it`,
`::a_change_on_both_sides_of_a_kept_stop_is_the_change_before_it`,
`::a_delins_written_through_a_stop_it_writes_back_is_the_change_before_it`,
`::a_change_whose_differing_bases_run_to_thousands_is_decided_exactly`, `::the_band_costs_what_the_whole_table_does`,
`::one_deletion_through_the_stop_is_not_read_as_several_that_keep_it`,
`::a_band_that_needs_more_than_the_limit_is_refused`;
`open_cds_test::a_closed_cds_predicts_duplicating_its_last_residue`;
`equivalence_test::residues_inserted_before_the_stop_written_as_clinvar_does_are_the_extension_weaver_predicts`,
`::residues_duplicated_before_the_stop_written_as_a_duplication_are_the_extension_weaver_predicts`;
`one_edited_transcript_is_one_protein_consequence` and `in_frame_indels_describe_the_translated_protein` (properties).

</details>

______________________________________________________________________

### A deletion that brings the stop forward is a deletion

> **An in-frame deletion that reaches the last residue, so that the reference's own stop is read where the first deleted
> residue was, is written as the deletion of those residues, not as the nonsense substitution of the first.**

Both name the same protein. The deletion says what the change is, an in-frame deletion of those codons, where `Ter`
could be written for many different coding changes that end the protein at that residue. The HGVS deletion page writes a
deletion that introduces an immediate stop as nonsense; this one introduces none, but brings the reference's stop
forward, so the page does not settle it. A stop the change makes is still nonsense
([below](#a-stop-formed-inside-inserted-bases-is-a-delins-ending-in-ter)), and equivalence grades the nonsense spelling
of a deletion like this as the same protein.

**Example** (the toy CDS with 3'UTR `CCG TAG`; a CDS `ATG CAG CAG CAG TAG`, Met Gln Gln Gln Ter):

| Input                     |     | Output           | Note                                               |
| :------------------------ | :-: | :--------------- | :------------------------------------------------- |
| `toy c.16_18del`          | `→` | `p.Arg6del`      | not `p.Arg6Ter`                                    |
| `toy c.13_18del`          | `→` | `p.Tyr5_Arg6del` | not `p.Tyr5Ter`                                    |
| `toy c.13_21delinsTATTAA` | `→` | `p.Arg6del`      | the same as `c.16_18del`, written through the stop |
| `c.4_6del`                | `→` | `p.Gln4del`      | one Gln of the run, written 3'-most at the last    |

- **Agrees:** ClinVar, which writes the deletion form in all 153 such rows of its in-frame coding indels.
- **Differs:** biocommons, which writes `toy c.13_18delTATCGC` as `p.(Tyr5Ter)` and `toy c.16_18delCGC` as
  `p.(Arg6Ter)`.
- **Not checked:** VariantValidator.
- **Spec (silent):** the [deletion](https://hgvs-nomenclature.org/stable/recommendations/protein/deletion/) page's
  "deletions on the DNA or RNA level that introduce an **immediate** translation termination (stop) codon, are described
  as a nonsense variant" covers a stop the deletion introduces, not the reference's stop brought forward.

<details>
<summary><strong>Tests asserting this choice (7)</strong></summary>

`src/protein.rs::a_deletion_that_brings_the_stop_forward_is_a_deletion`,
`::a_delins_written_through_a_stop_it_writes_back_is_the_change_before_it`, `::a_selenocysteine_codon_is_not_the_stop`;
`open_cds_test::a_closed_cds_predicts_deleting_its_last_residue`,
`::a_closed_cds_predicts_an_allele_that_deletes_its_last_residue`;
`test_regressions::a_deletion_in_a_run_before_the_stop_is_a_deletion_of_its_last_residue`;
`equivalence_test::a_deletion_reaching_the_stop_written_as_nonsense_is_the_deletion_weaver_predicts`.

</details>

______________________________________________________________________

### A stop lost after an earlier change is a frameshift

> **An in-frame change that loses the stop is an extension only when the stop is the first residue it changes. One that
> changes a residue before the stop and reads on into the 3'UTR is a frameshift from that residue, `fsTer?` when no stop
> follows; one that makes a stop of its own is a delins ending in Ter, whose deleted range ends at the last residue the
> protein has.**

An extension names the stop and nothing before it: `p.(Ter10GluextTer?)` says residues 1 to 9 are the reference's. When
the change also alters residue 9, writing the extension drops that change, and the description no longer names the
protein the transcript makes. A delins cannot carry it either: it is a change between the start and the stop, and a tail
of unknown length has no delins spelling. The HGVS delins and frameshift pages settle the case with a frameshift, which
names the first changed residue and counts on to the next stop, so every residue it names as the reference's is one the
protein has. A stop the change makes among its own bases is the rule
[below](#a-stop-formed-inside-inserted-bases-is-a-delins-ending-in-ter); its deleted range covers the codons the
differing bases touch, and ends at the last residue the protein has, as HGVS's own `p.(Asn47delinsSerSerTer)` does: a
protein record carries no residue for its stop, so a range ending at `Ter7` does not read back on it. A change whose
first difference is the stop is still the extension, wherever the change starts.

The extension page orders its forms, "prioritisation: (1) extension, (2) frameshift or deletion-insertion", and a lost
stop might seem to make every such change an extension. The order chooses among descriptions that are each correct. An
extension claims every residue before the stop unchanged, so it is not a correct description of a change that also
alters an earlier one, and the order never reaches it.

**Example** (the toy CDS with 3'UTR `CCG TAG`, or `CCG TAT AAG TAA GG` for the inversion; and a CDS
`ATG GCT GAA CAA CCA CTT TCT GAA GCT TAA`, Met Ala Glu Gln Pro Leu Ser Glu Ala Ter, with 3'UTR `GGC CGG CCG GC`):

| Input                        |     | Output                                   | Note                                                   |
| :--------------------------- | :-: | :--------------------------------------- | :----------------------------------------------------- |
| `toy c.16_21delinsCGCCAA`    | `→` | `p.Ter7GlnextTer2`                       | Arg6 rewritten as itself: the stop is the first change |
| `toy c.16_21delinsTGGCAA`    | `→` | `p.Arg6TrpfsTer4`                        | Arg6 is Trp, and the stop Gln                          |
| `toy c.16_21del`             | `→` | `p.Arg6ProfsTer2`                        | not `p.Arg6_Ter7delinsProTer`                          |
| `toy c.4_*2inv`              | `→` | `p.Lys2_Arg6delinsGlyTer`                | not `p.Lys2_Pro8delinsGlyTer`, Pro8 being read-through |
| `toy c.16_*3delinsTGGCAATAA` | `→` | `p.Arg6delinsTrpGlnTer`                  |                                                        |
| `c.26_28delinsTTG`           | `→` | `p.Ala9ValfsTer?`                        | not `p.Ter10GluextTer?`, which drops Ala9Val           |
|                              | `→` | `p.(Ala9_Ter10delinsValGluGlyArgProXaa)` | biocommons                                             |

- **Differs:** biocommons, which lists the read-through residues in a delins and ends it in `Xaa` when no stop follows,
  and writes `toy c.16_21del` as `p.(Arg6Pro)`.
- **Not checked:** VariantValidator, ClinVar.
- **Spec (agrees):** [deletion-insertion](https://hgvs-nomenclature.org/stable/recommendations/protein/delins/):
  "deletion-insertion variants on the DNA or RNA level that … start N-terminal (5') of and including the translation
  termination (stop) codon, are described as frameshift";
  [frameshift](https://hgvs-nomenclature.org/stable/recommendations/protein/frameshift/): "deletions starting 5' of and
  including the translation termination (stop) codon are described as frameshift"; an extension is a change "extending
  the full-length amino acid sequence at the C-terminal end".

<details>
<summary><strong>Tests asserting this choice (7)</strong></summary>

`src/protein.rs::an_in_frame_change_from_before_the_stop_that_loses_it_is_a_frameshift`,
`::an_in_frame_change_that_loses_the_stop_and_finds_no_other_is_a_frameshift_of_unknown_length`,
`::an_in_frame_change_over_the_stop_names_no_residue_past_it`,
`::a_lost_stop_reads_alike_however_many_3_prime_utr_bases_the_edit_spells`, each failing before this choice;
`::an_in_frame_change_that_loses_only_the_stop_is_an_extension_wherever_it_starts`;
`a_coding_variant_is_at_least_as_equivalent_as_its_prediction` and `one_edited_transcript_is_one_protein_consequence`
(properties).

</details>

______________________________________________________________________

### A stop formed inside inserted bases is a delins ending in Ter

> **Translation ends before the new frame reads a single reference base, so the change is a delins ending in Ter, not a
> frameshift. Its deleted range covers the codons the bases that differ touch, wherever the edit is written to end.**

**Example** (the toy CDS; and a two-codon CDS `AAA GGG`):

| Input                      |     | Output                    | Note                                                    |
| :------------------------- | :-: | :------------------------ | :------------------------------------------------------ |
| `toy c.4_12delinsCTGTAA`   | `→` | `p.Lys2_Ala4delinsLeuTer` | in frame                                                |
| `toy c.4_12delinsCTGTAAGG` | `→` | `p.Lys2_Ala4delinsLeuTer` | 9 bases out, 8 in: the frame breaks, but after the stop |
| `NM_1.1:c.4_5delinsTAG`    | `→` | `NP_1.1:p.(Gly2Ter)`      | not `p.Gly2fsTer1`                                      |

- **Others:** not checked.
- **Spec (agrees):** [frameshift](https://hgvs-nomenclature.org/stable/recommendations/protein/frameshift/): "variants
  which introduce an immediate translation termination (stop) codon are described as nonsense variant", not a
  frameshift.

<details>
<summary><strong>Tests asserting this choice (3)</strong></summary>

`src/protein.rs::a_stop_inside_the_inserted_bases_is_a_delins_not_a_frameshift`,
`::a_stop_the_edit_makes_ends_a_delins_over_the_codons_that_differ_however_it_is_spelled`;
`equivalence_cases_test::an_immediate_stop_from_a_delins_is_nonsense_not_a_frameshift`.

</details>

______________________________________________________________________

### In-frame changes are written 3'-most

> **The shared tail is trimmed, so an in-frame deletion or insertion is written at its 3'-most equivalent residues.**

**Example** (CDS `ATG AAA AAA CTG TAA`, Met Lys Lys Leu Ter):

| Input      |     | Output      | Note                                                |
| :--------- | :-: | :---------- | :-------------------------------------------------- |
| `c.4_6del` | `→` | `p.Lys3del` | the first Lys codon is deleted; the second is named |
| `c.4_6dup` | `→` | `p.Lys3dup` |                                                     |

- **Differs:** ClinVar, in spelling: it writes `Xxx_Yyyins…` at the 3' end of a run where weaver writes `dup`, and
  one-letter repeat forms such as `p.490PRS[1]`; 170 rows in 100,000 are the same protein in another spelling, and
  equivalence judges them Analogous.
- **Spec (agrees):** [protein deletion](https://hgvs-nomenclature.org/stable/recommendations/protein/deletion/): "the
  most C-terminal position possible of the reference sequence is arbitrarily assigned to have been changed".

<details>
<summary><strong>Tests asserting this choice (3)</strong></summary>

`src/protein.rs::in_frame_deletion_and_duplication_take_the_3_prime_position`;
`protein_insertions_are_written_3_prime_most` and `in_frame_indels_describe_the_translated_protein` (properties).

</details>

______________________________________________________________________

### A change to the start codon is an unknown change from Met1

> **A change that alters the start codon is `p.(Met1?)`, unless it deletes the whole CDS from the 5'UTR or leaves no
> codon to read: `c.1A>G` is `p.(Met1?)`, not `p.(Met1Val)`. Whether the first codon changed is read from the sequences,
> the edited transcript's first codon against the reference's, not from where the edit is written, save for the three
> cases listed below.**

Residue 1 is not read from its codon: the initiator tRNA brings Met whichever codon it pairs with
([the protein is read as its record writes it](#the-protein-is-read-as-its-record-writes-it)), so a change to the start
codon cannot change residue 1. What it changes is whether translation starts there, and if not, where. It may leave the
same protein, made less efficiently; a protein starting at a downstream Met, `p.Leu2_Met124del`; one starting upstream,
an N-terminal extension or a delins; or none, `p.0?`. Which happens cannot be read from the sequence, so the
nomenclature writes `p.(Met1?)`, a change from Met1 on of which nothing more is said, and rules out the alternative: "Do
not use descriptions like `p.Met1Thr`, this is for sure **not** the consequence of the effect on protein translation". A
substitution at Met1 would also contradict the initiator rule: a `CTG` start reads as Met, so `ATG>CTG` written
`p.(Met1Leu)` would read one codon at residue 1 as Met on one transcript and as Leu on another.

The question is asked of the sequences so that every spelling of one change reads alike, as the other rules about
residues are ([the protein is read as its record writes it](#the-protein-is-read-as-its-record-writes-it)). It follows
that:

- a `CTG` start made `ATG` is a change to the start codon, though both read as Met: translation may now start elsewhere,
  or more often;
- an edit whose result leaves the first three bases as they were is not one, and is predicted as usual: an identity,
  `p.(Met1=)`; a delins that writes the codon back as itself, `p.(Met1=)`; an insertion between `c.3` and `c.4`,
  `p.(Met1_Met2insGly)`;
- an edit written from the 5'UTR, or from `c.1` with the change before it, is read on its 3'-most spelling, found from
  the two sequences ([edits outside the CDS](#edits-outside-the-cds-are-statements)):
  - if that spelling lies wholly in the 5'UTR the change is `p.?`: `c.-1_1delinsCA` is `c.-1T>C`, and `c.-1_1insGCC` and
    `c.1delinsGCCA` are one insertion before the ATG, which leaves the codon as it was;
  - if it starts in the CDS the change is read on the codons: `c.-1_4delinsTATGA` is `c.4C>A`, and `c.-1_1insATA` is an
    insertion inside the codon, which becomes `ATA`, so `p.(Met1?)`;
  - if it still starts upstream and reaches into the CDS, it changes the first codon, `p.(Met1?)`, as `c.-3_4del` does,
    unless the edited sequence still holds that codon at the same distance from the transcript's start or from its end:
    then the change alters the 5'UTR and leaves the codon in place, and is `p.?` as any 5'UTR change is.
    `c.-3_13delinsAGGATGAAACTGGCCG` on `NM_X.1` changes c.-3 and c.13 and keeps the ATG between them, so it is `p.?`, as
    the allele `c.[-3G>A;13T>G]` is ([the cis allele entry](#a-cis-allele-is-the-sequence-its-members-make));
  - three are read by where they are written: a deletion from the 5'UTR of the whole CDS, `p.0?`; an edit whose bases
    are not spelled out, `c.-3_4delinsN[10]`, which cannot be placed; and one that changes nothing, which has no
    spelling to move to;
- one that leaves no codon where the protein first changes is `p.?`, as it is anywhere in the CDS
  ([edits outside the CDS](#edits-outside-the-cds-are-statements));
- a 5'UTR change that makes a new upstream start, which the nomenclature writes `p.(Met1ext-5)`, is not predicted
  ([#88](https://github.com/populationgenomics/hgvs-weaver/issues/88)).

`p.(Met1?)` names no protein sequence, so a change to the start codon has no protein allele and no predicted protein. In
equivalence it is its own prediction confirmed ([below](#a-prediction-is-bracketed-as-hgvs-writes-it)), an Identity
verdict with `p.Met1?`; against a description that changes the protein from residue 1, such as the `p.Met1Val` ClinVar
writes, it is Analogous: the statement says a change starts at Met1 and that one does
([a description that says nothing matches nothing](#a-description-that-says-nothing-matches-nothing)).

`p.Met1?` read from text is the same statement weaver writes: an unknown change from `Met1` on, not a substitution of
`Met1` by an unknown residue, which would be `p.Met1Xaa`, the commitment the nomenclature declines to make. The
bracketed `p.(Met1?)` is the same statement as a prediction, so what `c_to_p` writes reads back as the value it built.
The statement names one residue, certain: `p.Met1_Arg3?` and `p.(Met1)?` do not parse.

**Example** (`NM_0001.3` starts `ATG ATG CAT`; the `CTG` start is the toy CDS `CTG AAA CTG GCC TAT CGC TAA`):

| Input                                  |     | Output                                                                 | Note                                       |
| :------------------------------------- | :-: | :--------------------------------------------------------------------- | :----------------------------------------- |
| `NM_0001.3:c.1A>G`                     | `→` | `NP_0001.1:p.(Met1?)`                                                  |                                            |
| `NM_0001.3:c.2del`                     | `→` | `NP_0001.1:p.(Met1?)`                                                  |                                            |
| `NM_0001.3:c.1_2delinsCT`              | `→` | `NP_0001.1:p.(Met1?)`                                                  |                                            |
| `NM_0001.3:c.2_3insT`                  | `→` | `NP_0001.1:p.(Met1?)`                                                  |                                            |
| `NM_0001.3:c.1_3delinsATG`             | `→` | `NP_0001.1:p.(Met1=)`                                                  | the codon written as itself                |
| `NM_0001.3:c.3_4insGGG`                | `→` | `NP_0001.1:p.(Met1_Met2insGly)`                                        | after the codon                            |
| `NM_0001.3:c.2_3insG`                  | `→` | `NP_0001.1:p.(Met2AspfsTer?)`                                          | inside the codon, but leaves it: `c.3dup`  |
| `NM_0001.3:c.1_*62del`                 | `→` | `NP_0001.1:p.?`                                                        | nothing left to translate                  |
| `NM_W.1:c.-1_1delinsCA`                | `→` | `NP_W.1:p.?`                                                           | as `c.-1T>C`                               |
| `NM_W.1:c.-1_4delinsTATGA`             | `→` | `NP_W.1:p.(Arg2Ser)`                                                   | as `c.4C>A`                                |
| `NM_W.1:c.1delinsGCCA`                 | `→` | `NP_W.1:p.?`                                                           | as `c.-1_1insGCC`                          |
| `NM_W.1:c.-1_1insATA`                  | `→` | `NP_W.1:p.(Met1?)`                                                     | 3'-most, an insertion in the codon         |
| `NM_W.1:c.-1delinsTA`                  | `→` | `NP_W.1:p.(Met1?)`                                                     | written upstream, 3'-most in the codon     |
| `NM_X.1:c.-3_13delinsAGGATGAAACTGGCCG` | `→` | `NP_X.1:p.?`                                                           | the 5'UTR changed, the ATG in place        |
| `CTG start c.1C>A`                     | `→` | `p.(Met1?)`                                                            | CTG made ATG: still a start-codon change   |
| `NM_007199.2:c.1A>G`                   | `→` | `NP_009130.2:p.(Met1?)`                                                | biocommons and VariantValidator: `p.Met1?` |
| `c.1A>G  against  p.Met1?, p.(Met1?)`  | `→` | **Identity**                                                           |                                            |
| `c.1A>G  against  p.Met1Val`           | `→` | **Analogous**                                                          |                                            |
| `parse NP_W.1:p.(Met1?)`               | `→` | the unknown change from Met1 that c_to_p builds for `NM_W.1:c.-3_4del` |                                            |
| `parse NP_W.1:p.Met1?`                 | `→` | the same, stated                                                       |                                            |

- **Agrees:** biocommons (INITMET01 in its test table) and VariantValidator write `p.Met1?`, unbracketed
  ([a prediction is bracketed as HGVS writes it](#a-prediction-is-bracketed-as-hgvs-writes-it)). biocommons reads the
  `?` of `p.Met1?` as a substitution to an unknown residue (its grammar table); weaver reads it as the statement.
- **Differs:** ClinVar writes a change to the start codon as a substitution, `p.Met1Thr`, `p.Met1Val`, or as a
  frameshift, `p.Met1fs`: 128 rows in the 100,000-variant sample, none as `p.Met1?`.
- **Spec (agrees):** [protein substitution](https://hgvs-nomenclature.org/stable/recommendations/protein/substitution/):
  `p.(Met1?)` when "the consequence, on the protein level, of a variant affecting the translation initiation codon can
  not be predicted", and "Do not use descriptions like `p.Met1Thr`, this is for sure **not** the consequence of the
  effect on protein translation".

<details>
<summary><strong>Tests asserting this choice (30)</strong></summary>

`mapping_test::a_substitution_in_the_atg_start_codon_is_an_unknown_change_from_met1`,
`::a_frameshift_in_the_start_codon_is_an_unknown_change_from_met1`,
`::a_two_base_delins_inside_the_start_codon_is_an_unknown_change_from_met1`,
`::an_insertion_inside_the_start_codon_is_an_unknown_change_from_met1`,
`::a_delins_that_rewrites_the_start_codon_as_itself_leaves_met1_unchanged`,
`::an_insertion_inside_the_start_codon_that_leaves_it_is_a_frameshift_from_met2`,
`::an_insertion_after_the_start_codon_is_predicted_as_an_insertion`,
`::a_deletion_from_the_start_codon_to_the_end_of_the_transcript_is_an_unknown_effect`;
`statements_test::a_change_written_into_the_cds_that_leaves_it_is_its_5_utr_spelling`,
`::a_change_written_from_the_5_utr_that_leaves_it_is_its_cds_spelling`,
`::an_insertion_before_the_cds_written_from_c1_is_a_5_utr_change`,
`::an_insertion_before_the_cds_whose_3_prime_spelling_is_in_the_start_codon_changes_it`,
`::a_change_written_upstream_whose_3_prime_spelling_is_in_the_start_codon_changes_it`,
`::an_upstream_insertion_of_unspelled_bases_is_an_unknown_effect`,
`::a_delins_of_unspelled_bases_into_the_cds_is_an_unknown_change_from_met1`;
`cis_phased_test::a_5_utr_member_beside_a_cds_change_and_the_delins_they_make_are_one_unknown_effect`,
`::a_delins_shortening_the_5_utr_beside_a_cds_change_is_an_unknown_effect`;
`equivalence_test::a_change_to_a_non_aug_start_codon_is_an_unknown_change_from_met1`,
`::a_non_aug_start_codon_made_atg_is_an_unknown_change_from_met1`,
`::a_start_codon_change_is_identical_to_the_unknown_change_from_met1_stated`,
`::a_start_codon_change_is_identical_to_the_unknown_change_from_met1_predicted`,
`::a_start_codon_change_is_analogous_to_a_substitution_at_met1`;
`src/protein.rs::an_insertion_inside_the_first_codon_is_an_unknown_change_from_met1`,
`::a_lowercase_start_codon_written_back_as_itself_is_unchanged`;
`real_transcripts_test::biocommons_real_transcript_cases` (INITMET01); `snv_effect_follows_the_codon_table` and
`the_protein_allele_is_the_edited_translation` (properties);
`statements_test::a_predicted_p_met1_unknown_parses_to_what_the_mapper_builds`,
`::a_predicted_unknown_change_from_met1_prints_back_as_parsed`; `tests/test_api.py::test_c_to_p`.

</details>

______________________________________________________________________

### A first codon that does not initiate is read as any codon

> **A transcript model whose CDS is numbered from a codon at which translation does not initiate says so, and codon 1 is
> then read by the standard table: residue 1 is the codon's own residue, and a change to it is a substitution, deletion,
> insertion or delins like a change to any other codon. Residue 1 is not read as Met, and a change to codon 1 is not
> `p.(Met1?)`. Frame and `c.` numbering are as for any CDS.**

The two entries before this one take the transcript model's word that translation starts at the first codon: residue 1
is Met whatever the codon, and a change to the codon is `p.(Met1?)`. A sequence assayed in a multiplexed experiment is
often part of a protein, a domain or a stretch of residues, and MAVE-HGVS numbers its descriptions from the target's own
first base: `c.1` is the first base of a codon in frame, and the protein numbered from it starts at that codon's
residue. 1,589 of the 2,001 DNA targets in MaveDB do not start `ATG`. Read with an initiator, a target starting `GAT`
makes `c.1G>A` `p.(Met1?)` where MaveDB writes `p.Asp1Asn`, and every cis allele with a member in codon 1 collapses the
same way.

The provider says which case a CDS is with `cds_start_initiates`, true unless it says otherwise, so a provider that says
nothing gets the initiator. A CDS open at its 5' end ([above](#an-open-cds-end-numbers-no-position)) is a different
case: there the record lacks the start codon that numbering is defined from, so nothing is numbered; here the first
codon is where numbering is defined to start, and only the initiator is missing. An open start that initiates says two
contrary things, and the model is refused.

Translation does not start at codon 1, so it reaches codon 1 from upstream, through bases the record may not carry and
residues the protein record does not number. A change is placed on its 3'-most spelling, as from an initiator, and then:

- an insertion just before `c.1` adds residues before residue 1, which has none before it to write the insertion after,
  so residue 1 is replaced by the inserted residues and itself, `p.(Asp1delinsPheAsp)`; one of a length that is not a
  multiple of three shifts the frame from residue 1. Every spelling of one insertion reads alike: `TTT` and `GGT` before
  `GAT` are both read on the codons, though only the second has a 3'-most spelling inside codon 1. An insertion whose
  bases are not spelled out, `c.-1_1ins(10)`, cannot be read on the codons, and is the unknown change from residue 1,
  `p.(Asp1?)`;
- any other change wholly before `c.1` changes residues the protein record does not number, if any, and is `p.?`;
- a change from before `c.1` into codon 1 that does not leave the codon in place, `c.-1_2del` or `c.-1_4delinsN[10]`,
  moves the base the numbering starts from, so what follows is not known: it is the unknown change from residue 1,
  `p.(Asp1?)`, as `p.(Met1?)` is from an initiator.

**Example** (`NM_FRAG.1` is the CDS `GAT GCT GAA CAA CCA CTT TCT GAA GCT TAA`, Asp Ala Glu Gln Pro Leu Ser Glu Ala,
numbered from `GAT` without an initiator; `NM_INIT.1` is the same record with `GAT` its start codon; `NM_FRAGUTR.1` is
`NM_FRAG.1` with two bases before `c.1`):

| Input                                            |     | Output                              | Note                              |
| :----------------------------------------------- | :-: | :---------------------------------- | :-------------------------------- |
| `NM_FRAG.1:c.1G>A`                               | `→` | `NP_FRAG.1:p.(Asp1Asn)`             |                                   |
| `NM_FRAG.1:c.1_3delinsTGG`                       | `→` | `NP_FRAG.1:p.(Asp1Trp)`             |                                   |
| `NM_FRAG.1:c.1_3del`                             | `→` | `NP_FRAG.1:p.(Asp1del)`             |                                   |
| `NM_FRAG.1:c.1_3dup`                             | `→` | `NP_FRAG.1:p.(Asp1dup)`             |                                   |
| `NM_FRAG.1:c.1del`                               | `→` | `NP_FRAG.1:p.(Asp1MetfsTer?)`       |                                   |
| `NM_FRAG.1:c.1_3=`                               | `→` | `NP_FRAG.1:p.(Asp1=)`               |                                   |
| `NM_FRAG.1:c.[1G>A;7G>C]`                        | `→` | `NP_FRAG.1:p.[(Asp1Asn;Glu3Gln)]`   |                                   |
| `NM_FRAG.1:c.1_3delinsGGTGAT`                    | `→` | `NP_FRAG.1:p.(Asp1delinsGlyAsp)`    | `c.1_2insGTG`, in the codon       |
| `NM_FRAG.1:c.1_3delinsTTTGAT`                    | `→` | `NP_FRAG.1:p.(Asp1delinsPheAsp)`    | TTT before `c.1`                  |
| `NM_INIT.1:c.1G>A`                               | `→` | `NP_INIT.1:p.(Met1?)`               | the same bases, from an initiator |
| `NM_FRAGUTR.1:c.-1_1insTTT`                      | `→` | `NP_FRAGUTR.1:p.(Asp1delinsPheAsp)` |                                   |
| `NM_FRAGUTR.1:c.-1_1insT`                        | `→` | `NP_FRAGUTR.1:p.(Asp1Ter)`          | T GAT GCT reads TGA               |
| `NM_FRAGUTR.1:c.-1_1ins(10)`                     | `→` | `NP_FRAGUTR.1:p.(Asp1?)`            | bases not spelled out             |
| `NM_FRAGUTR.1:c.-1G>T`                           | `→` | `NP_FRAGUTR.1:p.?`                  |                                   |
| `NM_FRAGUTR.1:c.-1_2del`                         | `→` | `NP_FRAGUTR.1:p.(Asp1?)`            |                                   |
| `NM_FRAG.1:c.1G>A  against  NP_FRAG.1:p.Asp1Asn` | `→` | **Identity**                        |                                   |

- **Agrees:** MaveDB, on its DNA score sets whose target does not start `ATG`, served with `cds_start_initiates` false:
  of the 717 single variants and 357,956 cis alleles with a member in codon 1 that read as `p.(Met1?)` with an
  initiator, 656 and 351,516 agree. The rest differ in how MaveDB writes an allele, not in codon 1: a silent member as
  `p.=` (61 and 6,090), a member repeated once per base changed (274), and members after a stop or merged into one
  change (76).
- **Others:** not checked.
- **Spec (silent):** the HGVS nomenclature numbers from a start codon and does not describe a coding sequence without
  one. [MAVE-HGVS](https://www.mavedb.org/docs/mavehgvs/spec.html) agrees: it numbers positions "relative to the target
  sequence".

<details>
<summary><strong>Tests asserting this choice (3)</strong></summary>

`cds_start_codon_test` (every row above; the key as a provider writes it, read back, and refused as `null` or beside an
open start); `tests/test_cds_start_initiates.py`.

</details>

______________________________________________________________________

### Edits outside the CDS are statements

> **Edits outside the coding sequence, or spanning its boundaries, produce HGVS protein statements (`p.0?`, `p.(Met1?)`,
> `p.?`, `p.(=)`) rather than residue-level predictions.**

- **Deletion from the 5'UTR through the whole CDS:** `p.0?`. One from `c.1` is
  [a change to the start codon](#a-change-to-the-start-codon-is-an-unknown-change-from-met1).
- **Edit starting in the 5'UTR and changing the start codon:** `p.(Met1?)`.
- **Any other change that alters the 5'UTR:** `p.?`.
- **Edit entirely in the 3'UTR:** `p.(=)`.
- **Edit that leaves no codon where the protein first changes:** `p.?`.

A CDS numbered from a codon at which translation does not initiate reads the bases before it as its own entry says
([a first codon that does not initiate](#a-first-codon-that-does-not-initiate-is-read-as-any-codon)).

weaver does not commit to a consequence upstream: a 5'UTR change can create an upstream start, and weaver does not read
the edited 5'UTR to find one, so it says it does not know. Downstream of the stop codon nothing can change the protein,
so the prediction is no change, and no residue past the end of the protein is named. An edit that runs to the end of the
transcript can leave fewer than three bases after the last intact codon: translation runs off the edited transcript with
no stop and no residue to name at the first change, so weaver says nothing rather than read the missing codon as a stop.
Whether a change lies upstream, reaches into the CDS or starts in it is read from the sequences, on its 3'-most
spelling, not from where it is written. Placing it needs the bases, so an edit from the 5'UTR that starts before the
record's first base and has to be placed is refused rather than answered from its position. A deletion from the 5'UTR of
the whole CDS, an edit whose bases are not spelled out, a repeat of uncertain count among them, and one that changes
nothing are still read where they are written
([changes to the start codon](#a-change-to-the-start-codon-is-an-unknown-change-from-met1)).

These statements are about a change, and a change predicts the whole protein, every base it does not name taken as the
reference's: `c.*3G>A` leaves the protein as it is, `p.(=)`. An identity, `=`, is not a change but a statement, and
claims only what it covers: the residues whose whole codon it covers, wherever its ends lie, in a UTR or an intron.
`c.-2_3=` covers codon 1 and is `p.(Met1=)`, a statement about one residue where `p.(=)` would claim the whole protein,
and it is compared as that ([the comparison of silent statements](#judged-by-allele-and-by-the-protein-left-behind)); so
are `c.-2-1_3=`, from an intron in the 5'UTR, and `c.43_45+1=`. A residue whose codon it covers only in part is not
named, which keeps the statement to what was checked. One that covers every codon through the stop names every residue,
which is the whole protein, `p.(=)`, wherever it starts, as `c.=` does. An identity that covers no whole codon, in the
5'UTR, in an intron, in the 3'UTR or inside one codon, `c.1114=`, states bases and no residue, so it makes no statement
about the protein, and `c_to_p` refuses it with `NoProteinStatementError` rather than write one. HGVS has no `p.` form
for "no statement": `p.(=)` would claim the whole protein unchanged, and `p.?` that the protein is affected in an
unknown way; neither is what the description says. A codon whose uncovered bases are all wobble positions of a
fourfold-degenerate codon could also be called unchanged, since no base there could change its residue; weaver does not,
because reading the codon table to name a residue the description never reached costs more than it says. A conversion is
not counted as an identity here: intronic or upstream it stays `p.?`. weaver does not model a conversion's bases (it
parses to an edit with none, printed `=`), so inside the codons one is still read as silent; that is an open defect, not
a choice.

**Example** (`NM_X.1` has a five-base 5'UTR and a fourteen-base 3'UTR):

| Input                      |     | Output                    | Note                                                        |
| :------------------------- | :-: | :------------------------ | :---------------------------------------------------------- |
| `NM_X.1:c.-3G>A`           | `→` | `NP_X.1:p.?`              | entirely upstream                                           |
| `NM_X.1:c.-3_2del`         | `→` | `NP_X.1:p.(Met1?)`        | reaches into the start codon                                |
| `NM_X.1:c.-5_*14del`       | `→` | `NP_X.1:p.0?`             | the whole CDS                                               |
| `NM_X.1:c.*3G>A`           | `→` | `NP_X.1:p.(=)`            | entirely downstream                                         |
| `NM_X.1:c.21A>G`           | `→` | `NP_X.1:p.(Ter7=)`        | the stop codon itself, silently                             |
| `NM_X.1:c.21_*1dup`        | `→` | `NP_X.1:p.(Ter7=)`        | across the stop, named up to it                             |
| `NM_X.1:c.10_*14del`       | `→` | `NP_X.1:p.?`              | residue 4 to the end of the transcript                      |
| `NM_W.1:c.-5_*15=`         | `→` | `NP_W.1:p.(=)`            | an identity of the whole transcript                         |
| `NM_W.1:c.45+1=`           | `→` | `NoProteinStatementError` | an intronic identity                                        |
| `NM_W.1:c.-2_3=`           | `→` | `NP_W.1:p.(Met1=)`        | an identity from the 5'UTR, at the codon it covers          |
| `NM_W.1:c.43_45+1=`        | `→` | `NP_W.1:p.(Arg15=)`       | an identity into an intron, at the codon it covers          |
| `NM_W.1:c.-2_2=`           | `→` | `NoProteinStatementError` | no whole codon covered                                      |
| `NM_W.1:c.5_6=`            | `→` | `NoProteinStatementError` | part of one codon                                           |
| `NM_W.1:c.*3=`             | `→` | `NoProteinStatementError` | in the 3'UTR                                                |
| `NM_W.1:c.1_90=`           | `→` | `NP_W.1:p.(=)`            | every codon through the stop                                |
| `NM_W.1:c.1_87=`           | `→` | `NP_W.1:p.(Met1_Val29=)`  | every codon but the stop                                    |
| `NM_000249.3:c.-7_*46del`  | `→` | `NP_000240.1:p.0?`        |                                                             |
| `NM_022051.2:c.-1_1insGCC` | `→` | `NP_071334.1:p.?`         | an insertion just before `c.1`: biocommons writes `p.Met1?` |

- **Agrees:** biocommons, on `p.0?` and on an edit that reaches into the start codon, which it writes `p.Met1?`,
  unbracketed (its own test table, INITMET03).
- **Differs:** biocommons writes an insertion just before `c.1` as `p.Met1?` (INITMET02); weaver reads it as the 5'UTR
  change it is, since every base of the CDS is left as it was, and writes `p.?`. A recorded difference.
- **Agrees:** VariantValidator, on `p.(=)` for the 3'UTR (older versions wrote `p.?`); ClinVar writes a 3'UTR change as
  silent at the stop, `p.Ter1648=`, which leaves the same protein; since silent statements are compared by the residues
  they name, that spelling is Different from weaver's `p.(=)`.
- **Differs:** ClinVar writes `Met1fs`, `Met1_Glu2insGly…`, committing to a consequence. For a substitution entirely in
  the 5'UTR VariantValidator writes `p.(=)` where weaver writes `p.?`; both are defensible.
- **Spec (agrees; differs on a 5'UTR change that creates an in-frame start; silent on an edit that leaves no codon where
  the protein changes):**
  [protein substitution](https://hgvs-nomenclature.org/stable/recommendations/protein/substitution/): `p.0?` "when you
  predict that no protein is produced"; `p.Met1?` as above. The
  [extension](https://hgvs-nomenclature.org/stable/recommendations/protein/extension/) page predicts a consequence where
  weaver writes `p.?`: asked "How should a variant in the 5'UTR be described that gives rise to a new translation
  initiation site?", it answers `c.-23A>T` with `p.(Met1ext-8)`, "indicating the predicted protein sequence is an
  N-terminal extension with 8 amino acids", and the substitution page glosses `p.Met1ext-5` as "a variant in the 5' UTR
  activates a new in-frame upstream translation initiation site". weaver does not look for a new start, and writes `p.?`
  for every change wholly upstream; predicting the extension, and what a 5'UTR change with no new start predicts, is
  [#88](https://github.com/populationgenomics/hgvs-weaver/issues/88).
- *Not checked:* biocommons, VariantValidator and ClinVar on an edit that leaves no codon where the protein changes.

<details>
<summary><strong>Tests asserting this choice (33)</strong></summary>

`stated_bases_test::c_to_p_of_an_edit_before_the_record_is_refused`;
`protein_allele_from_coding_test::edits_around_the_cds_start_are_statements`,
`::a_change_entirely_in_the_three_prime_utr_leaves_the_protein_unchanged`,
`::a_silent_change_across_the_stop_names_no_residue_past_it`,
`::an_edit_that_leaves_no_codon_where_the_protein_changes_says_nothing`,
`::statements_have_no_allele_and_a_wrong_protein_is_an_error`,
`::a_coding_variant_agrees_with_every_spelling_of_its_consequence`;
`open_cds_test::a_cds_with_no_stop_shifted_to_the_end_of_its_record_says_nothing`;
`real_transcripts_test::biocommons_real_transcript_cases` (WHOLEGENE01/02, INITMET02/03);
`statements_test::an_identity_across_the_whole_transcript_predicts_the_protein_unchanged`,
`::an_identity_from_the_5_utr_into_the_cds_is_silent_at_the_codons_it_covers`,
`::an_identity_ending_in_an_intron_is_silent_at_the_whole_codons_it_covers`,
`::an_identity_starting_in_an_intron_is_silent_at_the_whole_codons_it_covers`,
`::an_identity_from_an_intron_in_the_5_utr_is_silent_at_the_whole_codons_it_covers`,
`::an_identity_covering_no_whole_codon_makes_no_protein_statement`,
`::an_identity_inside_one_codon_makes_no_protein_statement`, `::one_base_unchanged_makes_no_protein_statement`,
`::an_identity_in_the_3_utr_makes_no_protein_statement`, `::an_identity_of_every_codon_predicts_the_protein_unchanged`,
`::an_identity_of_every_codon_but_the_stop_names_its_residues`, `::an_identity_in_the_5_utr_makes_no_protein_statement`,
`::an_intronic_identity_makes_no_protein_statement`; `test_regressions::test_regression_c_360_eq`;
`tests/test_no_protein_statement.py`; `statements_test::an_identity_across_the_whole_transcript_is_not_no_protein`,
`::an_identity_inside_the_codons_is_written_silently_at_its_residues`, `::an_intronic_conversion_is_an_unknown_effect`,
`::an_upstream_conversion_is_an_unknown_effect`; `equivalence_test::one_base_unchanged_is_not_its_residue_unchanged`,
`::an_identity_from_the_5_utr_into_the_cds_is_the_start_codon_unchanged`,
`::an_identity_from_the_5_utr_into_the_cds_is_not_the_whole_protein_unchanged`,
`::a_silent_change_in_the_stop_codon_is_the_stop_unchanged`, `::a_three_prime_utr_change_is_not_the_stop_unchanged`.

</details>

______________________________________________________________________

### A prediction is bracketed as HGVS writes it

> **A protein consequence predicted from a coding or RNA change is written in parentheses, `p.(Arg2Gly)`, as are the
> predicted statements `p.(=)` and `p.(Met1?)`; `p.?` and `p.0?` are written bare.**

The nomenclature marks a consequence that was predicted rather than observed by putting it in parentheses:
"`p.(Trp24Cys)` amino acid `Trp24` is predicted to change to a `Cys` (no experimental proof, e.g., based on DNA level
data)". Every protein description weaver writes from a `c.` or `r.` change is such a prediction, since weaver has seen
no protein. For a change the rule needs no exception. The statements are where the nomenclature's own spellings vary,
and weaver follows the spelling it gives each one rather than bracketing all of them:

- `p.(=)`: "no changes on the protein level are expected (RNA not analysed)", bracketed.
- `p.(Met1?)`: the start codon disrupted, its consequence unknown, bracketed on the substitution page.
- `p.?`: written bare even where it is the predicted consequence ("the predicted consequences of a deletion of exons 1
  to 2 … `p.?`"). What it says is that no prediction can be made, so there is nothing to bracket.
- `p.0?`: "can be used when you predict that no protein is produced"; the `?` is the hedge, and `p.(0?)` appears
  nowhere. It is what weaver writes for a deleted CDS and for `r.0` and `r.0?`: no RNA predicts no protein. The bare
  `p.0` is an observation, as in the alleles page's `p.[Ser86Arg];[0]`, linked there to "the absence of RNA (`r.0`)".
- `p.(?)`, which weaver parses but never writes: the alleles page writes it for "a variant expected but not yet
  identified", in prose beside the allele `p.[(Ser68Arg)];[?]`, so it is read as `p.?` predicted.

An identity that covers no whole codon makes no statement about the protein, and the nomenclature has no form for that:
`c_to_p` raises `NoProteinStatementError` rather than write `p.(=)` or `p.?`, each of which would claim something the
description does not ([edits outside the CDS](#edits-outside-the-cds-are-statements)).

A statement the nomenclature has no example for would take the parentheses, as a change does; there is none today. A
parsed description keeps the parentheses it was written with. A prediction's parentheses enclose the whole description;
those of an uncertain residue or range, `p.(Gln18)[(70_80)]`, belong to the position, so a description that opens with
one is not a prediction, and `p.((Gln18)[(70_80)])` is. A predicted protein allele, which `c_to_p` writes for a coding
allele whose prediction has more than one part, takes one pair inside the brackets around every member, as the protein
alleles page writes `p.[(Ser68Arg;Asn594del)]` and rules out `p.([Ser68Arg;Asn594del])`; the per-member spelling
`p.[(Lys2Asn);(Leu3Pro)]` is read as the same allele and written with one pair.

In equivalence a prediction is taken as its confirmation, so a prediction's parentheses are spelling and no other
parentheses are. Between two `p.` descriptions, `p.(Val600Glu)` and `p.Val600Glu` get an Identity verdict, as
`p.(Met1?)` and `p.Met1?`, `p.(=)` and `p.=`, and `p.(?)` and `p.?` do; so do the members of a protein allele,
`p.[(Lys2Asn);(Leu3Pro)]` and `p.[Lys2Asn;Leu3Pro]`. `r.(=)`, the RNA predicted unchanged, has an Identity verdict with
`r.=`, the RNA analysed and found unchanged, for the same reason, and a predicted RNA change, `r.(10c>g)`, is compared
as its `c.` spelling, which carries no prediction. The parentheses of an uncertain position say what is not known
([below](#an-uncertain-position-names-no-one-change)), and those of `r.(?)` are not a prediction but part of the
statement ([above](#mitochondrial-and-rna-descriptions-share-the-dna-machinery)), so neither is dropped. A coding change
is compared with a `p.` description as its prediction is
([judged by allele and by the protein left behind](#judged-by-allele-and-by-the-protein-left-behind)), so the same holds
there: `c.-3_4del` has an Identity verdict with both `p.(Met1?)` and `p.Met1?`, as `c.10C>G` has with `p.(Arg4Gly)`,
`p.Arg4Gly` and `p.R4G`.

**Example:**

| Input                     |     | Output                       | Note                                         |
| :------------------------ | :-: | :--------------------------- | :------------------------------------------- |
| `NM_W.1:c.10C>G`          | `→` | `NP_W.1:p.(Arg4Gly)`         |                                              |
| `NM_W.1:c.-3_4del`        | `→` | `NP_W.1:p.(Met1?)`           | biocommons writes `p.Met1?`                  |
| `NM_W.1:c.*5T>A`          | `→` | `NP_W.1:p.(=)`               |                                              |
| `NM_W.1:c.-3C>A`          | `→` | `NP_W.1:p.?`                 |                                              |
| `NM_W.1:c.-3_*2del`       | `→` | `NP_W.1:p.0?`                |                                              |
| `NM_W.1:r.0`              | `→` | `NP_W.1:p.0?`                |                                              |
| `NM_X.1:c.[13T>G;10_12=]` | `→` | `NP_X.1:p.[(Ala4=;Tyr5Asp)]` | one pair of parentheses, inside the brackets |

- **Differs:** biocommons writes the start codon `p.Met1?` (its test table, INITMET01/03). VariantValidator: not
  checked. The ClinVar sample writes no `p.Met1?`; it writes start-codon changes as substitutions or frameshifts.
- **Spec (agrees on what weaver writes; differs in equivalence):**
  [protein substitution](https://hgvs-nomenclature.org/stable/recommendations/protein/substitution/) for `p.(Trp24Cys)`,
  `p.(Met1?)` and `p.0?`; [uncertain](https://hgvs-nomenclature.org/stable/recommendations/uncertain/) for `p.(=)`,
  `p.?` and `p.0?`; [protein deletion](https://hgvs-nomenclature.org/stable/recommendations/protein/deletion/) for a
  predicted `p.?`; [protein alleles](https://hgvs-nomenclature.org/stable/recommendations/protein/alleles/) for `p.0`
  observed beside `r.0` and for `p.(?)`. Treating a prediction's parentheses as spelling in equivalence is a deliberate
  departure. The substitution page says "predicted consequences, i.e. without experimental evidence (no RNA or protein
  sequence analysed), should be given in parentheses", and "the description `p.=` means the **entire** protein coding
  region was analysed"; the uncertain page writes `r.(=)` for "no changes on the RNA level are expected (RNA not
  analysed)". To the specification a prediction and an observation are different claims. weaver takes a prediction as
  equivalent to its confirmation, since both name the same change and a search across descriptions wants the one to find
  the other. The departure covers a coding change against the `p.` it predicts as well as two `p.` descriptions:
  `c.1799T>A` has an Identity verdict with `p.Val600Glu`, as `p.(Val600Glu)` has.

<details>
<summary><strong>Tests asserting this choice (28)</strong></summary>

`statements_test::a_predicted_change_is_written_bracketed`, `::a_start_loss_is_predicted_bracketed_as_hgvs_writes_it`,
`::a_change_upstream_of_the_cds_is_an_unknown_effect_written_bare`,
`::predicted_p_unknown_is_the_unknown_effect_in_another_spelling`,
`::predicted_p_unknown_does_not_match_a_coding_change`,
`::a_3_utr_change_predicts_the_protein_unchanged_and_reparses_to_it`,
`::a_start_loss_is_the_parsed_predicted_unknown_change_from_met1`,
`::a_start_loss_is_the_unknown_change_from_met1_stated`;
`protein_allele_from_coding_test::edits_around_the_cds_start_are_statements` (`p.?`, `p.(Met1?)`, `p.0?`);
`rna_test::r_predicts_the_protein_like_c` (`r.0` to `p.0?`); `real_transcripts_test::biocommons_real_transcript_cases`
(INITMET01/03); `printed_reparse_test::a_change_at_an_uncertain_residue_is_not_a_prediction`,
`::a_change_over_an_uncertain_residue_range_is_not_a_prediction`,
`::a_predicted_change_at_an_uncertain_residue_keeps_both_brackets`, `::a_predicted_protein_allele`,
`::a_predicted_protein_allele_written_member_by_member`;
`cis_phased_test::a_predicted_protein_allele_is_written_with_its_parentheses_inside_the_brackets`,
`::a_predicted_protein_allele_parses_with_every_member_predicted`;
`equivalence_test::a_predicted_protein_change_is_its_confirmation`,
`::a_cis_allele_of_predicted_protein_changes_is_its_confirmation`,
`::a_coding_change_is_its_prediction_written_unbracketed`; `regression_test::test_braf_identity`;
`whole_sequence_identity_test::the_rna_predicted_unchanged_is_the_rna_found_unchanged`.

</details>

______________________________________________________________________

### Frameshift length counts to the first new stop

> **`fsTer N` counts residues from the first changed one to the first stop the new frame reaches; an immediate stop is a
> plain nonsense substitution.**

**Example** (the toy CDS with 3'UTR `CCG TAT AA`):

| Input            |     | Output            | Note                                                              |
| :--------------- | :-: | :---------------- | :---------------------------------------------------------------- |
| `toy c.17_18del` | `→` | `p.Arg6LeufsTer4` | CTA ACC GTA TAA, Leu Thr Val Ter: four residues counting the stop |
| `toy c.4A>T`     | `→` | `p.Lys2Ter`       | AAA → TAA, immediate                                              |
| `toy c.4A>C`     | `→` | `p.Lys2Gln`       |                                                                   |
| `toy c.6A>G`     | `→` | `p.Lys2=`         | AAA → AAG                                                         |

- **Others:** not checked.
- **Spec (agrees):** [frameshift](https://hgvs-nomenclature.org/stable/recommendations/protein/frameshift/): the stop
  position is counted "starting from the first changed amino acid as codon 1"; "the shortest frameshift variant possible
  contains `fsTer2`".

<details>
<summary><strong>Tests asserting this choice (4)</strong></summary>

`src/protein.rs::a_frameshift_in_the_stop_codon_is_an_extension`,
`::frameshift_reports_first_changed_residue_and_distance_to_stop`, `::substitutions_nonsense_and_silence`;
`snv_effect_follows_the_codon_table` (property).

</details>

______________________________________________________________________

### Protein alleles come from the coding change

> **From a `p.` description, only edits that name a sequence have an allele. From a coding change, every consequence but
> `p.(Met1?)`, `p.?` and `p.(=)` has one, because the edited transcript's translation is known; `p.0?`'s is the deletion
> of the whole protein.**

A frameshift's allele is the residues from the first change to the new stop. The translated CDS must be the protein the
provider serves; a difference is an annotation error and is reported as one. A silent change is the reference allele
over the codons the edit touched; a CDS deleted from the 5'UTR is the deletion of the whole protein.

**Example** (`NP_TEST.1` is `MKLAAAYRQ` and `NP_X.1` is `MKLAYR`; SPDI is `sequence:position:deleted:inserted`):

| Input                              |     | Output                                                                            | Note                               |
| :--------------------------------- | :-: | :-------------------------------------------------------------------------------- | :--------------------------------- |
| **from p.:** `NP_TEST.1:p.Lys2Ter` | `→` | `NP_TEST.1:1:KLAAAYRQ:`                                                           |                                    |
| `NP_TEST.1:p.Leu3fs`               | `→` | `UnsupportedOperation`: describes a consequence, not a sequence                   |                                    |
| **from c.:** `NM_X.1:c.4A>C`       | `→` | `NP_X.1:1:K:Q`                                                                    | the same allele as its `p.Lys2Gln` |
| `NM_X.1:c.5del`                    | `→` | a frameshift's allele, from Lys2 to the end of the protein                        |                                    |
| `NM_X.1:c.19T>C`                   | `→` | `NP_X.1:6::QPYK`                                                                  | stop loss, read into the 3'UTR     |
| `NM_X.1:c.-5_*14del`               | `→` | `NP_X.1:0:MKLAYR:`                                                                | the whole protein                  |
| `NM_X.1:c.-3_2del`                 | `→` | `UnsupportedOperation`: `p.Met1?` names no protein sequence                       |                                    |
| `with NP_X.1 served as MKLAYQ`     | `→` | `ValidationError`: the CDS does not translate to NP_X.1, differing from residue 6 |                                    |

- **Spec (agrees; silent on deriving a protein allele from a coding change):** VRS 2.0.1 defines an `Allele` on a
  protein `SequenceReference`; HGVS has no allele.

<details>
<summary><strong>Tests asserting this choice (5)</strong></summary>

`protein_allele_test::consequences_have_no_allele`;
`protein_allele_from_coding_test::consequences_without_a_p_sequence_still_have_an_allele`,
`::definite_changes_give_the_same_allele_by_either_route`,
`::statements_have_no_allele_and_a_wrong_protein_is_an_error`; `the_protein_allele_is_the_edited_translation`
(property).

</details>

## Consequence terms

`consequence_terms` states what a `c.` or `n.` description does to its transcript in the Sequence Ontology terms
Ensembl's Variant Effect Predictor reports, most severe first ([how it is designed](consequence_terms.md)). The tool
compared here is Ensembl VEP, release 116, as its public REST server answered over RefSeq transcripts for the
100,000-variant ClinVar sample, and as its code reads. The examples are on `NM_F.1`: a 5'UTR of six bases, the codons
`ATG AAA CTG GCC TAT CGC GAG CAG TAA` (c.1 to c.27) and a 3'UTR of ten, in three exons, c.-6 to c.7, c.8 to c.21 and
c.22 to c.\*10, with introns of forty bases.

### Terms are read from the change, at its 3'-most position in an exon

> **The terms of a change do not depend on how it is spelled. The change is the bases that differ between the reference
> and the edited sequence, once the bases a delins writes back are taken off. An insertion or deletion in a repeat is
> read at its 3'-most position inside its exon; in an intron or a flank it has terms only when every position gives the
> same ones; and where it can be written on either side of an exon border it has none. What the change does to the
> protein is read from the codons of the edited transcript, as `c_to_p` reads it.**

`c.4del`, `c.6del` and `c.4_5delinsA` take one A out of the same run of three, and an application can hold any of them.
Terms that followed the spelling would give one change a term in one form and another term, or a refusal, in the next.
So the terms follow the edit: the description is applied, the bases it writes back are set aside, and what is left is
located.

A change in a repeat still has several positions, and they can lie in different places. Inside an exon weaver already
has a rule for which one a description is written at, the 3' rule as far as the exon's last base
([a shift stops at an exon junction](#a-shift-stops-at-an-exon-junction)), and the protein consequence is read there
too, so the terms are read there. In an intron weaver carries a description as given
([intronic positions are carried as given](#intronic-positions-are-carried-as-given)) and has no position to prefer: the
terms are stated when all positions agree, and the change is refused as `PositionsDiffer` when they do not. A change
that can be written in the exon and in the intron beside it, or an insertion between the two, is refused as
`AcrossExonBorder` ([below](#consequence-terms-are-refused-where-they-depend-on-what-weaver-does-not-know)).

A range written from one exon into the next is the genomic range
([above](#a-range-across-an-exon-junction-is-the-genomic-range)), so a delins over it that writes the exon bases back is
the deletion of the intron. The bases of an intron and of a flank are the genome's, so reading the change needs the
genome the transcript is placed on.

Where translation starts decides how the protein is read. A change whose 3'-most position lies past the start codon is
read by its codons. One that reaches no further than the start codon and leaves the whole coding sequence in place is a
`5_prime_UTR_variant` ([below](#a-change-to-the-start-codon-is-start_lost-alone)). A change after which the record still
reads everything through the stop codon is a `3_prime_UTR_variant`, and `stop_retained_variant` is stated for a change
in the stop codon that leaves the protein and its stop as they were.

**Example:**

| Input                        |     | Output                                          | Note                                                         |
| :--------------------------- | :-: | :---------------------------------------------- | :----------------------------------------------------------- |
| `NM_F.1:c.4del`              | `→` | `frameshift_variant`, `splice_region_variant`   | read at c.6, the last A of the run, in the exon's last three |
| `NM_F.1:c.4_5delinsA`        | `→` | `frameshift_variant`, `splice_region_variant`   | the same change                                              |
| `NM_F.1:c.14_19delinsGTCGCG` | `→` | `missense_variant`                              | only c.14 changes; c.19 is beside the intron                 |
| `NM_F.1:c.7+4_7+6delinsCGC`  | `→` | `splice_donor_region_variant`, `intron_variant` | `+4` and `+6` change; the fifth base is written back         |
| `NM_F.1:c.7+9_7+10dup`       | `→` | `intron_variant`                                | every position of the copy is past the eighth base           |
| `NM_F.1:c.7+2_7+3insA`       | `→` | refused, `PositionsDiffer`                      | the A can go in after `+2`, `+3` or `+4`                     |
| `NM_F.1:c.21dup`             | `→` | refused, `AcrossExonBorder`                     | the exon ends in G and the intron starts with G              |
| `NM_F.1:c.21+1dup`           | `→` | refused, `AcrossExonBorder`                     | the same change                                              |
| `NM_F.1:c.6_8delinsACT`      | `→` | as `NM_F.1:c.7+1_8-1del`                        | c.6 and c.8 are written back; the intron is removed          |
| `NM_F.1:c.26_27insA`         | `→` | `3_prime_UTR_variant`                           | `TAA` then `A`: the stop codon is as it was                  |
| `NM_F.1:c.25_26insAG`        | `→` | `stop_retained_variant`                         | `TAA` becomes `TAG A`                                        |
| `NM_F.1:c.13_15dup`          | `→` | `inframe_insertion`                             | as the insertion that makes the same sequence                |
| `NM_020451.2:c.380G>A`       | `→` | `stop_gained`                                   | SEPN1's selenocysteine `TGA` made `TAA`                      |

- **Differs:** Ensembl VEP reads a change at the position its input gives. For an insertion or deletion in a repeat,
  that is another position than weaver's when the input is not 3'-most on the transcript, and for a duplication it can
  be the junction before the copied bases. The terms differ where one of the two positions is in the three exon bases
  beside an intron: 10 rows of the sample, and 412 of 1.2 million pairs when each variant is read on every transcript.
  VEP locates a delins over the whole range it is written on. On 3 rows of the sample, each a delins, its splice terms
  differ from weaver's for a cause the comparison does not establish
  ([the design's appendix](consequence_terms.md#differences-with-no-established-kind)). For the duplication
  `NM_000249.4:c.2271_*3dup`, which leaves the protein and its stop as they were, VEP states `inframe_insertion` and
  `coding_sequence_variant` and weaver `3_prime_UTR_variant`: 1 row.
- **Spec (agrees; silent on which position):** the nomenclature's
  [3' rule](https://hgvs-nomenclature.org/stable/recommendations/general/) gives a change in a repeat one description,
  and its [duplication](https://hgvs-nomenclature.org/stable/recommendations/DNA/duplication/) page has "a copy of one
  or more nucleotides are inserted directly 3' of the original copy of that sequence". The Sequence Ontology defines the
  terms by regions and does not say which position of a change in a repeat is the one to locate.

<details>
<summary><strong>Tests asserting this choice (17)</strong></summary>

`consequence_terms_test::every_spelling_of_one_change_has_the_same_answer`,
`::a_deletion_in_a_run_of_one_base_is_read_at_its_last_base`, `::the_same_deletion_written_at_the_runs_last_base`,
`::the_same_deletion_written_as_a_delins`,
`::a_delins_that_writes_one_changed_base_among_kept_ones_is_read_at_that_base`,
`::a_delins_in_an_intron_that_writes_the_fifth_base_back_leaves_it`,
`::a_delins_that_writes_the_stop_codon_back_between_two_changes_leaves_it`,
`::a_duplication_in_an_intron_whose_every_position_is_only_intronic`,
`::an_insertion_in_an_intron_that_could_be_written_in_two_windows`,
`::a_deletion_in_an_intron_that_could_be_written_on_the_donor_or_past_it`,
`::a_duplication_of_an_exons_last_base_that_the_intron_starts_with`,
`::the_same_duplication_written_on_the_introns_first_base`,
`::a_delins_over_an_exon_junction_that_writes_its_exon_bases_back_removes_the_intron`,
`::the_same_insertion_written_inside_the_stop_codon_is_in_the_3_utr`,
`::an_insertion_that_makes_the_stop_codon_another_stop_codon_is_stop_retained`,
`::a_duplication_of_a_codon_is_an_inframe_insertion`, `::a_selenocysteine_codon_made_a_stop_codon_is_stop_gained`.

</details>

______________________________________________________________________

### An insertion lies in a splice window when both bases beside it do

> **A run of changed bases lies in a splice window when it covers one of the window's bases. An insertion, which has no
> base of its own on the reference, lies in a window when both bases beside it are the window's, and in the
> polypyrimidine tract when either is. Beside the two bases of a splice site it is in the splice region and the intron,
> and not in the site.**

The windows are Ensembl's: the two bases of the donor and of the acceptor, the donor's fifth base, the third to the
sixth and the third to the eighth base of an intron, the third to the eighth and the third to the seventeenth before its
end, and the three exon bases beside an intron. `splice_region_variant` is stated only where none of the donor,
acceptor, fifth base and donor region terms is, and `intron_variant` only for a change that reaches past the two bases
of a site. An insertion between the donor's second base and the third base of the intron leaves both bases of the site
in place, so calling it a donor variant would claim a change that did not happen.

**Example:**

| Input                  |     | Output                                                                           |
| :--------------------- | :-: | :------------------------------------------------------------------------------- |
| `NM_F.1:c.7+2T>C`      | `→` | `splice_donor_variant`                                                           |
| `NM_F.1:c.7+5G>A`      | `→` | `splice_donor_5th_base_variant`, `intron_variant`                                |
| `NM_F.1:c.7+6T>C`      | `→` | `splice_donor_region_variant`, `intron_variant`                                  |
| `NM_F.1:c.7+8C>T`      | `→` | `splice_region_variant`, `intron_variant`                                        |
| `NM_F.1:c.8-3C>T`      | `→` | `splice_region_variant`, `splice_polypyrimidine_tract_variant`, `intron_variant` |
| `NM_F.1:c.8-17C>T`     | `→` | `splice_polypyrimidine_tract_variant`, `intron_variant`                          |
| `NM_F.1:c.7+1_7+2insA` | `→` | `splice_donor_variant`                                                           |
| `NM_F.1:c.7+2_7+3insC` | `→` | `splice_region_variant`, `intron_variant`                                        |
| `NM_F.1:c.7+2_7+6del`  | `→` | `splice_donor_variant`, `splice_donor_5th_base_variant`, `intron_variant`        |
| `NM_F.1:c.20A>T`       | `→` | `missense_variant`, `splice_region_variant`                                      |

- **Agrees:** Ensembl VEP, by its code (the intron effects of a transcript variation allele) and on every intronic
  substitution of the sample.
- **Spec (agrees; silent on insertions):** the Sequence Ontology's definitions, as Ensembl's
  [table of calculated consequences](https://www.ensembl.org/info/genome/variation/prediction/predicted_data.html) gives
  them: `splice_region_variant` is "within 1-3 bases of the exon or 3-8 bases of the intron".

<details>
<summary><strong>Tests asserting this choice (32)</strong></summary>

`consequence_terms_test::the_first_base_of_an_intron_is_the_splice_donor` to
`::the_eighteenth_last_base_of_an_intron_is_only_intronic` (fifteen positions);
`::a_deletion_over_the_donor_and_the_fifth_base_has_both_terms`;
`::an_insertion_between_the_two_donor_bases_is_the_splice_donor`,
`::an_insertion_after_the_two_donor_bases_is_in_the_splice_region`, `::an_insertion_inside_the_donor_region`,
`::an_insertion_before_the_two_acceptor_bases_is_in_the_splice_region`,
`::an_insertion_between_the_two_acceptor_bases_is_the_splice_acceptor`;
`::a_change_in_the_last_three_bases_of_an_exon_is_also_splice_region`,
`::a_change_in_the_first_three_bases_of_an_exon_is_also_splice_region`,
`::a_change_at_the_fourth_base_from_an_exon_border_is_not_splice_region`; the same on the minus strand (five);
`::every_substitution_beside_a_shank3_exon_has_its_windows_terms`,
`::every_substitution_beside_an_exon_of_shank3_turned_to_the_minus_strand_has_its_windows_terms`,
`::every_substitution_beside_an_hbb_exon_on_the_minus_strand_has_its_windows_terms`.

</details>

______________________________________________________________________

### A change to the start codon is start_lost alone

> **A change the protein reading finds to alter the start codon has one protein term, `start_lost`, whether it is a
> substitution, an insertion or a deletion. No frameshift or in-frame term is stated beside it. A change that reaches no
> further than the start codon and leaves the whole coding sequence as it was is a `5_prime_UTR_variant` and not
> `start_lost`, however it is written.**

The protein consequence of a change to the start codon is `p.(Met1?)`, a change from Met1 on of which nothing more is
said
([a change to the start codon is an unknown change from Met1](#a-change-to-the-start-codon-is-an-unknown-change-from-met1)):
translation may start elsewhere, or not at all. A frameshift term would say that the frame downstream of the start is
disrupted, which presumes translation still starts where it did. The change keeps its location terms.

Some changes can be written into the start codon and leave it standing. Before a start codon whose first base repeats
the base before it, `c.-1del` is also `c.1del`: by its 3'-most position it removes the A of `ATG`, and the edited record
reads `ATG` and the whole coding sequence all the same, one base nearer its start. Such a change is in the 5'UTR. A
change whose 3'-most position lies past the start codon is another matter: the record is unchanged through the start
codon, translation starts where it did, and the change is read by its codons. `start_retained_variant` is never stated:
a change that leaves the first codon as it was lies before it or after it.

**Example** (`NM_K.1` is `GCCA`, then `ATG AAA CTG TAA`, then `CCG`):

| Input              |     | Output                                        | Note                                             |
| :----------------- | :-: | :-------------------------------------------- | :----------------------------------------------- |
| `NM_F.1:c.1A>G`    | `→` | `start_lost`                                  |                                                  |
| `NM_F.1:c.2del`    | `→` | `start_lost`                                  |                                                  |
| `NM_F.1:c.-2_2del` | `→` | `start_lost`, `5_prime_UTR_variant`           |                                                  |
| `NM_K.1:c.-1del`   | `→` | `5_prime_UTR_variant`                         | `GCC ATG AAA`: the coding sequence is as it was  |
| `NM_K.1:c.-1dup`   | `→` | `5_prime_UTR_variant`                         | as `c.-1_1insA` and `c.1dup`                     |
| `NM_F.1:c.-2_1del` | `→` | `5_prime_UTR_variant`                         | as `c.-3_-1del`                                  |
| `NM_K.1:c.1_3dup`  | `→` | `inframe_insertion`                           | `ATG ATG AAA`: a residue after the first         |
| `NM_F.1:c.-2_5dup` | `→` | `frameshift_variant`, `splice_region_variant` | the copy goes in after c.5, past the start codon |

- **Differs:** Ensembl VEP states `frameshift_variant`, `start_lost` and `start_retained_variant` together for a
  one-base deletion in the start codon (`NC_000013.11:g.32316461del` on `NM_000059.4`), and an in-frame term beside
  `start_lost` for an in-frame one, so its most severe term for a frameshift there is `frameshift_variant`: 7 rows of
  the sample. For `c.1dup` before a start codon that follows an A, which leaves the coding sequence in place, it states
  the same three terms and weaver `5_prime_UTR_variant`: no row of the sample, 2 pairs when each variant is read on
  every transcript. Its code has the rule weaver follows: an insertion or deletion has not altered the start when the
  edited sequence still ends with the whole coding sequence (`VariationEffect.pm`, `_ins_del_start_altered`).
- **Spec (agrees; silent on other terms beside it):** the Sequence Ontology's `start_lost` is "a codon variant that
  changes at least one base of the canonical start codon".

<details>
<summary><strong>Tests asserting this choice (13)</strong></summary>

`consequence_terms_test::a_substitution_in_the_start_codon_is_start_lost`,
`::a_deletion_inside_the_start_codon_is_start_lost`,
`::a_deletion_from_the_5_utr_into_the_start_codon_is_start_lost_in_the_5_utr`,
`::a_deletion_of_the_base_before_a_start_codon_that_begins_with_the_same_base`,
`::a_duplication_of_the_base_before_a_start_codon_that_begins_with_the_same_base`,
`::an_insertion_of_the_start_codons_first_base_before_it`, `::the_same_insertion_written_as_a_duplication_of_that_base`,
`::the_same_insertion_written_inside_the_start_codon`, `::on_the_minus_strand_the_same_insertion_is_in_the_5_utr`,
`::the_same_deletion_written_into_the_start_codon_is_in_the_5_utr`,
`::a_duplication_of_the_start_codon_adds_a_residue_after_it`,
`::a_duplication_from_the_5_utr_into_the_coding_sequence_past_the_start_codon`,
`::every_coding_substitution_of_shank3_has_its_codons_term`.

</details>

______________________________________________________________________

### An insertion or deletion is named in frame by the bases it adds or removes

> **Bases added in a multiple of three are an `inframe_insertion` and bases removed in a multiple of three an
> `inframe_deletion`, whatever the codons at the junction then read. A delins that changes the length by a multiple of
> three is a `protein_altering_variant`. Any other change of length is a `frameshift_variant`.**

Three bases inserted inside a codon can change the residue the codon gave as well as add one. The Sequence Ontology's
`inframe_insertion` is defined by what is done to the coding sequence, and by that definition it holds either way.
Naming the change by its bases also gives every spelling of it one term, where a rule on the residues depends on which
codon the insertion is written in.

**Example:**

| Input                        |     | Output                     | Note                                  |
| :--------------------------- | :-: | :------------------------- | :------------------------------------ |
| `NM_F.1:c.15_16insGGG`       | `→` | `inframe_insertion`        | between two codons                    |
| `NM_F.1:c.16_17insAAA`       | `→` | `inframe_insertion`        | inside `CGC`, which becomes `CAA AGC` |
| `NM_F.1:c.14_16del`          | `→` | `inframe_deletion`         | across two codons                     |
| `NM_F.1:c.24_25insTGG`       | `→` | `inframe_insertion`        | a codon before the stop codon         |
| `NM_F.1:c.25_26insGGT`       | `→` | `inframe_insertion`        | the same sequence, written inside it  |
| `NM_F.1:c.13_15delinsGGGAAA` | `→` | `protein_altering_variant` | three bases replaced by six           |
| `NM_F.1:c.14del`             | `→` | `frameshift_variant`       |                                       |

- **Differs:** Ensembl VEP states `protein_altering_variant` for an insertion in frame that changes the residue of the
  codon it splits: 15 rows of the sample. For a delins that only adds residues it states `inframe_insertion` where
  weaver states `protein_altering_variant`: 2 rows. It agrees on deletions.
- **Spec (agrees):** the Sequence Ontology's `inframe_insertion` is "an inframe non synonymous variant that inserts
  bases into in the coding sequence".

<details>
<summary><strong>Tests asserting this choice (9)</strong></summary>

`consequence_terms_test::a_codon_inserted_before_the_stop_codon_is_an_inframe_insertion`,
`::the_same_codon_written_inside_the_stop_codon_is_an_inframe_insertion`,
`::an_insertion_of_a_codon_is_an_inframe_insertion`,
`::an_insertion_of_three_bases_inside_a_codon_is_an_inframe_insertion`,
`::a_duplication_of_a_codon_is_an_inframe_insertion`, `::a_deletion_of_a_codon_is_an_inframe_deletion`,
`::a_deletion_of_three_bases_across_two_codons_is_an_inframe_deletion`,
`::a_delins_that_adds_a_codon_is_protein_altering`, `::a_deletion_of_one_base_is_a_frameshift`.

</details>

______________________________________________________________________

### An insertion or deletion that makes a stop is also stop_gained

> **An insertion or deletion that ends the protein with a stop of its own making is `stop_gained` beside its
> `frameshift_variant` or in-frame term: the first changed residue is a stop, or the stop lies in the bases the edit
> adds. A stop that a shifted frame reads further on in the reference's bases belongs to the frameshift and is not
> `stop_gained`.**

weaver writes the protein consequence of a one-base deletion that turns the next codon into a stop as a nonsense change,
`p.(Tyr5Ter)`, as the nomenclature asks
([frameshift length counts to the first new stop](#frameshift-length-counts-to-the-first-new-stop)). The terms say the
same thing: the change is a `stop_gained`, and since its bases are not a multiple of three it is a `frameshift_variant`
too. `stop_gained` is the more severe term, so it is the first.

**Example:**

| Input                  |     | Output                              | Note                            |
| :--------------------- | :-: | :---------------------------------- | :------------------------------ |
| `NM_F.1:c.13_14insA`   | `→` | `stop_gained`, `frameshift_variant` | `TAT` becomes `TAA`             |
| `NM_F.1:c.14_15insGGG` | `→` | `stop_gained`, `inframe_insertion`  | `TAT` becomes `TAG GGT`         |
| `NM_F.1:c.14del`       | `→` | `frameshift_variant`                | the new frame's stop is further |

- **Differs:** Ensembl VEP states `frameshift_variant` alone for a frameshift whose first changed residue is a stop (248
  rows of the sample) and for one that writes residues and then a stop (10 rows). On these its most severe term is
  `frameshift_variant` and weaver's is `stop_gained`. It states `stop_gained` beside `frameshift_variant` where the
  second new residue is a stop, which weaver leaves to the frameshift: `NM_000440.3:c.1651_1652insCATG`,
  `p.(Lys551ThrfsTer2)`, 1 row. For an in-frame change whose first changed residue is a stop it states `stop_gained`
  alone, without the in-frame term: 4 rows.
- **Spec (agrees):** the Sequence Ontology's `stop_gained` is "a sequence variant whereby at least one base of a codon
  is changed, resulting in a premature stop codon".

<details>
<summary><strong>Tests asserting this choice (3)</strong></summary>

`consequence_terms_test::a_frameshift_whose_first_changed_residue_is_a_stop_is_also_stop_gained`,
`::an_inframe_insertion_that_makes_a_stop_is_also_stop_gained`, `::a_deletion_of_one_base_is_a_frameshift`.

</details>

______________________________________________________________________

### A change that loses the stop and changes no residue before it is stop_lost alone

> **A change after which the reference's stop is no longer read, and whose first changed residue is the stop itself, is
> `stop_lost`, whether a substitution, an insertion or a deletion makes it, and however it is spelled. No frameshift or
> in-frame term is stated beside it.**

The protein such a change leaves is the reference's with residues added at its end, which is what `stop_lost` says and
what the `p.` description writes as an extension
([a frameshift that starts at the stop is an extension](#a-frameshift-that-starts-at-the-stop-is-an-extension)). The
frame of the bases read past the old stop is new to the protein either way, so a frameshift term adds nothing true.
Because the protein reading works from the two sequences, an insertion written just before the stop codon and the same
bases written inside it have this one term.

**Example:**

| Input                |     | Output                             | Note                          |
| :------------------- | :-: | :--------------------------------- | :---------------------------- |
| `NM_F.1:c.25T>C`     | `→` | `stop_lost`                        | `TAA` becomes `CAA`           |
| `NM_F.1:c.26del`     | `→` | `stop_lost`                        |                               |
| `NM_F.1:c.24_25insT` | `→` | `stop_lost`                        | `CAG TAA` becomes `CAG TTA A` |
| `NM_F.1:c.25dup`     | `→` | `stop_lost`                        | the same sequence             |
| `NM_F.1:c.26_*2del`  | `→` | `stop_lost`, `3_prime_UTR_variant` |                               |

- **Differs:** Ensembl VEP states `frameshift_variant` for an insertion written before the stop codon that loses it: 2
  rows of the sample. It agrees on substitutions and on deletions inside the stop codon.
- **Spec (agrees):** the Sequence Ontology's `stop_lost` is "a sequence variant where at least one base of the
  terminator codon (stop) is changed, resulting in an elongated transcript".

<details>
<summary><strong>Tests asserting this choice (6)</strong></summary>

`consequence_terms_test::a_substitution_that_makes_the_stop_a_residue_is_stop_lost`,
`::a_deletion_inside_the_stop_codon_that_loses_it_is_stop_lost`,
`::a_deletion_into_the_stop_codon_that_leaves_the_last_residue_is_stop_lost`,
`::an_insertion_before_the_stop_codon_that_loses_it_is_stop_lost`,
`::the_same_insertion_written_as_a_duplication_in_the_stop_codon_is_stop_lost`,
`::a_deletion_from_the_stop_codon_into_the_3_utr_is_stop_lost_in_the_3_utr`.

</details>

______________________________________________________________________

### An intron of thirteen bases or fewer has no splice terms

> **A change in an intron of thirteen bases or fewer, or in the three exon bases beside one, is refused as
> `ShortIntron`. An intron of fourteen bases is read as any other.**

A RefSeq transcript whose record lacks a few bases of the genome can be placed with those bases as an intron. Ensembl
takes an intron of thirteen bases or fewer for such an artefact, which it calls a frameshift intron: it states no splice
term for a change in one, and reads the change as lying in the exon. The splice terms are Ensembl's, defined by its
windows, so a `splice_donor_variant` stated where Ensembl's own rules have no donor would not mean what the term means
in its answers. Nor does weaver know that the intron is an artefact, so it does not read the change as exonic either.

**Example** (`NM_S.1` is `NM_F.1`'s record placed with a first intron of thirteen bases and a second of fourteen):

| Input              |     | Output                                                        | Note                               |
| :----------------- | :-: | :------------------------------------------------------------ | :--------------------------------- |
| `NM_S.1:c.7+1G>A`  | `→` | refused, `ShortIntron`                                        |                                    |
| `NM_S.1:c.6A>C`    | `→` | refused, `ShortIntron`                                        | two bases before the short intron  |
| `NM_S.1:c.21+1G>A` | `→` | `splice_donor_variant`, `splice_polypyrimidine_tract_variant` | fourteen bases: `+1` is also `-14` |

- **Differs:** Ensembl VEP skips the splice terms of an intron whose last base is at most twelve after its first
  (`BaseTranscriptVariation.pm`, `abs($intron_end - $intron_start) <= 12`; `BaseTranscriptVariationAllele.pm`,
  `within_frameshift_intron`) and counts a change in it as within the coding sequence or the cDNA
  (`VariationEffect.pm`). The store's placements of the sample's transcripts hold no such intron: no row of the sample
  and no pair of the second comparison is refused for this.
- **Spec (silent):** the Sequence Ontology defines the splice terms by distance from an intron's ends and sets no least
  length for an intron.

<details>
<summary><strong>Tests asserting this choice (4)</strong></summary>

`consequence_terms_test::a_change_in_an_intron_of_thirteen_bases`,
`::a_change_in_the_exon_bases_before_an_intron_of_thirteen_bases`,
`::a_change_in_the_exon_bases_after_an_intron_of_thirteen_bases`,
`::an_intron_of_fourteen_bases_is_read_from_both_its_ends`.

</details>

______________________________________________________________________

### Consequence terms are refused where they depend on what weaver does not know

> **A change has no terms when it lies across an exon border or can be written on either side of one, removes a whole
> exon, has positions in an intron or a flank that differ in their terms, alters the 5'UTR and the coding sequence
> together and leaves the start codon, alters the stop codon so that the stop is lost and changes a residue before it,
> touches an alignment gap, is on a coding sequence that reads through a stop codon, depends on a start or stop codon
> the coding sequence lacks, lies more than 5,000 bases from the transcript, or is a cis allele. `consequence_terms`
> fails with `NoConsequenceTerms` and the reason; no term stands in for one that is not known. Every spelling of one
> change is refused alike.**

Each of these is a change weaver reads, projects and normalises. Its terms need something more. At an exon border they
follow from how the transcript is then spliced: a base inserted between an exon's last base and the intron, or a G
removed where the exon ends in G and the intron starts with G, is in the exon or in the intron, and the sequence does
not say which. At the stop codon, a count of bases that includes the stop or the 3'UTR says nothing about the frame of
the residues before it. At an alignment gap the transcript record and the genome disagree about which bases the exon
has, or about how far the change is from the exon's border. On a coding sequence that reads through a `TAG` or `TAA`,
the protein reading takes that codon for a stop in the edited sequence. A term stated anyway would look the same to a
caller as one that was read.

A refusal is no wider than what is not known. On a coding sequence that is open at one end, or declared to end at a
codon that is not a stop, a change in an intron, in the UTR at the other end or in a flank has its terms; a coding
change, a position numbered from the missing codon, and a change after a coding sequence whose end is not known do not.
A deletion in frame that can be written into the stop codon and leaves the stop read is an `inframe_deletion`.

A transcript model whose coding sequence does not lie in its record is not refused but an error, a `ValidationError`, as
is a position too large to count.

**Example** (`NM_GI.1` carries three bases the genome lacks, c.15 to c.17; `NM_LI.1` starts its second exon with three
such bases, c.8 to c.10; `NM_TT.1` is `GCC`, then `ATG AAA TAT TAA`, then `CCG`; `NM_RT.1`'s CDS is
`ATG AAA TAG CTG GCC TAA`; `NM_NS.1`'s is declared as `ATG AAA CTG GCC CCC`; `NM_OPEN.1` has a CDS open at its 3' end;
`NM_INT.1` has a first codon at which translation does not start):

| Input                           |     | Output                      | Note                                                            |
| :------------------------------ | :-: | :-------------------------- | :-------------------------------------------------------------- |
| `NM_F.1:c.6_7+2del`             | `→` | refused, `AcrossExonBorder` | exon and intron bases                                           |
| `NM_F.1:c.7_7+1insA`            | `→` | refused, `AcrossExonBorder` | between the exon's last base and the intron                     |
| `NM_F.1:c.7delinsCA`            | `→` | refused, `AcrossExonBorder` | the same insertion, written on the exon's last base             |
| `NM_F.1:c.7dup`                 | `→` | refused, `AcrossExonBorder` | the copy goes in at the border                                  |
| `NM_F.1:c.21del`                | `→` | refused, `AcrossExonBorder` | the exon ends in G and the intron starts with G                 |
| `NM_F.1:c.7_8insA`              | `→` | refused, `AcrossExonBorder` | between two exons: two places on the genome                     |
| `NM_F.1:c.6_8delinsGCT`         | `→` | refused, `AcrossExonBorder` | rewrites c.6 and removes the intron                             |
| `NM_F.1:c.*10dup`               | `→` | refused, `AcrossExonBorder` | the copy goes in after the transcript's last base               |
| `NM_F.1:c.8_21del`              | `→` | refused, `WholeExon`        |                                                                 |
| `NM_F.1:c.7+2_7+3insA`          | `→` | refused, `PositionsDiffer`  | after `+2` in the splice region, after `+3` in the donor region |
| `NM_F.1:c.-3_7delinsTCCATGAAAT` | `→` | refused, `AcrossStartCodon` | changes c.-3 and c.7 and writes the `ATG` back                  |
| `NM_F.1:c.23_26del`             | `→` | refused, `AcrossStopCodon`  | changes the last residue and removes a base of the stop         |
| `NM_F.1:c.23_25delinsTTC`       | `→` | refused, `AcrossStopCodon`  | changes the last residue and makes the stop `CAA`               |
| `NM_TT.1:c.7_9del`              | `→` | `inframe_deletion`          | also `c.9_11del`; the stop is still read                        |
| `NM_GI.1:c.15C>G`               | `→` | refused, `AlignmentGap`     |                                                                 |
| `NM_GI.1:c.14_15delinsGC`       | `→` | `missense_variant`          | only c.14 changes                                               |
| `NM_LI.1:c.11T>C`               | `→` | refused, `AlignmentGap`     | first base of the exon on the genome, fourth on the record      |
| `NM_RT.1:c.4A>G`                | `→` | refused, `ReadThroughStop`  |                                                                 |
| `NM_OPEN.1:c.14A>G`             | `→` | refused, `OpenCds`          |                                                                 |
| `NM_OPEN.1:c.7+1G>A`            | `→` | `splice_donor_variant`      | the missing stop codon has no part in it                        |
| `NM_INT.1:c.-1_1insGCC`         | `→` | refused, `OpenCds`          | the bases before the first codon may be coding                  |
| `NM_NS.1:c.10G>A`               | `→` | refused, `NoStopCodon`      | the CDS is declared to end at `CCC`                             |
| `NM_F.1:c.-6-5000del`           | `→` | `upstream_gene_variant`     |                                                                 |
| `NM_F.1:c.-6-5001del`           | `→` | refused, `BeyondFlank`      |                                                                 |
| `NM_F.1:c.[14A>G;15T>C]`        | `→` | refused, `CisAllele`        |                                                                 |

- **Differs:** Ensembl VEP states terms for each. For a deletion across an exon border it reports the windows the
  deletion overlaps with `coding_sequence_variant`, which names no effect on the protein. For a change that can be
  written on either side of a border it answers by the position its input gives. 19 rows of the sample are refused by
  weaver and answered by Ensembl, 17 of them at an exon border; of 1.2 million pairs when each variant is read on every
  transcript, 613 are refused at an exon border and 142 for positions that differ.
- **Spec (silent):** the Sequence Ontology defines terms, not when one applies to a change that spans several regions or
  has several positions.

<details>
<summary><strong>Tests asserting this choice (57)</strong></summary>

`consequence_terms_test::a_deletion_from_an_exon_into_its_intron`, `::a_deletion_from_an_intron_into_its_exon`,
`::an_insertion_between_an_exons_last_base_and_the_intron`,
`::the_same_insertion_written_as_a_delins_of_the_exons_last_base`,
`::an_insertion_between_the_last_base_of_one_exon_and_the_first_of_the_next`,
`::an_insertion_before_an_exons_first_base_written_as_a_delins_of_it`, `::a_duplication_of_an_exons_last_base`,
`::an_insertion_of_the_introns_first_base_at_the_border`,
`::the_same_insertion_written_as_a_duplication_of_the_introns_first_base`,
`::an_insertion_of_the_introns_last_base_before_it`,
`::the_same_insertion_written_as_a_duplication_of_the_introns_last_base`,
`::a_deletion_of_an_exons_last_base_that_the_intron_starts_with`, `::a_deletion_of_bases_of_two_exons`,
`::a_delins_over_an_exon_junction_whatever_bases_it_writes_back`, `::a_duplication_of_the_transcripts_last_base`,
`::a_duplication_of_a_whole_exon_and_bases_beside_it`, `::a_duplication_of_an_introns_first_two_bases`,
`::a_duplication_of_an_introns_last_bases`, `::a_deletion_of_exactly_one_exon`,
`::a_deletion_from_one_intron_to_the_next`,
`::an_insertion_that_could_be_written_5000_or_5001_bases_before_the_transcript`,
`::a_delins_from_the_5_utr_that_leaves_the_start_codon_and_changes_a_coding_base`,
`::a_deletion_from_the_5_utr_into_a_first_codon_that_does_not_initiate`,
`::a_frameshift_that_changes_the_last_residue_and_removes_a_base_of_the_stop_codon`,
`::a_frameshift_from_the_last_codon_through_the_stop_codon_into_the_3_utr`,
`::a_deletion_in_frame_that_changes_the_last_residue_and_loses_the_stop`,
`::a_delins_of_as_many_bases_that_changes_the_last_residue_and_loses_the_stop`,
`::a_deletion_of_the_last_codon_that_could_be_written_into_the_stop_codon`, `::a_base_the_genome_lacks`,
`::a_deletion_either_side_of_bases_the_transcript_lacks`, `::an_insertion_written_over_bases_the_genome_lacks`,
`::a_base_beside_an_exon_border_on_the_genome_and_not_on_the_record`,
`::the_same_change_written_as_a_delins_that_writes_such_a_base_back`,
`::a_coding_change_where_the_reference_reads_through_a_stop_that_is_not_tga`,
`::a_coding_change_on_a_cds_open_at_an_end`, `::a_position_numbered_from_the_open_end_of_a_cds`,
`::a_position_numbered_from_the_open_start_of_a_cds`, `::an_intronic_position_numbered_from_the_open_start_of_a_cds`,
`::a_change_before_a_first_codon_that_does_not_initiate`, `::an_intron_of_a_transcript_whose_cds_is_open_at_an_end`,
`::the_5_utr_of_a_transcript_whose_cds_is_open_at_its_other_end`,
`::the_flank_of_a_transcript_whose_cds_is_open_at_an_end`,
`::the_3_utr_of_a_transcript_whose_cds_is_open_at_its_other_end`,
`::the_5_utr_of_a_transcript_whose_cds_has_no_stop_codon`, `::an_intron_of_a_transcript_whose_cds_has_no_stop_codon`,
`::a_coding_change_on_a_cds_declared_to_end_at_a_codon_that_is_not_a_stop`,
`::a_change_after_a_cds_declared_to_end_at_a_codon_that_is_not_a_stop`, `::a_change_5001_bases_before_the_transcript`,
`::a_change_5001_bases_after_the_transcript`, `::an_insertion_with_a_base_5001_before_the_transcript_beside_it`,
`::a_deletion_whose_nearest_base_is_5000_before_the_transcript_is_upstream`, `::a_cis_allele`,
`::a_cds_declared_past_the_last_base_of_its_record`, `::a_cds_declared_to_end_before_it_starts`,
`::a_position_too_large_to_count_from_the_start_codon`, `::every_coding_substitution_of_shank3_has_its_codons_term` (the
bases GRCh38 lacks, and the three before them);
`tests/test_consequence_terms.py::test_a_refused_change_carries_its_description_and_the_refusal`.

</details>

## Validation and written bases

Validation checks that the bases, residues, positions, and reference kinds a description writes match the reference
before any operation resolves or compares the description.

### A written base the reference lacks is an error

> **The bases a description writes — a substitution's, those written after `del`, `dup` or `inv`, the deleted part of a
> `delins`, an identity's `c.5A=`, a repeat's unit, repeated over its range — and the residues a `p.` description names
> are compared with the reference they cite by every operation that reads the description against a sequence. Where they
> differ the answer is a `ReferenceMismatchError` naming the written and the reference's bases; `validate` is the same
> comparison answered as true or false.**

A written base is a claim about the reference. When it is not there, the description was written against another
version, on the other strand, at another position, or with a typo, and no reading of it is safe: using the reference's
base answers a question the author did not ask, and using the written one describes a sequence that does not exist. A
projection that quietly takes the reference's base is the worst of these: `c.316+5A>G` over a genomic G becomes `g.…=`,
which reads as "no change" rather than "wrong reference".

The comparison is one function on the edit, and resolving an edit to its bases, which projection, normalisation, the
canonical allele, SPDI, VRS and the protein consequence all do, runs it first. The paths that carry an edit without
resolving it call it too: an edit projected as given, an edit normalisation does not move, a `delins` of unknown bases,
a protein consequence that is a statement (`p.(=)` for a 3'UTR change, `p.?` for an intronic one). Residues have their
own comparison, through which every operation on a `p.` description locates it, so `p_to_c` needs the protein's sequence
as well as the transcript's; an SPDI's deletion has its own too. One operation reads no reference and checks nothing:
respelling between `c.` and `r.` letters.

Equivalence checks both descriptions before it compares them, including two spelled the same. Their text alone could say
they are equal, but a description the reference contradicts would then be equal to itself and an error against any other
spelling of the same change, an answer that turns on how the other side is written. A `p.` description on another
version of its accession, which equivalence reads on the first description's version, is checked on its own, so the
provider has to serve it. A gene symbol names each of its accessions in turn, each numbering its own sequence, so an
accession whose reference contradicts the description is set aside, and the description is refused only when every
accession does.

What a base is compared with is the sequence the position numbers:

- an exonic `c.`, `n.` or `r.` base, the transcript record: a `c.` position numbers the record, and where record and
  genome differ the record's base is the one to write. Projected, the edit is then written against the genome's own
  bases ([A projection states the bases of the target](#a-projection-states-the-bases-of-the-target)); that the two
  sequences differ is a property of the reference pair, not of the description;
- an intronic one, the genome, read on the transcript's strand: the record has no base there. A range with one end in an
  intron is read on the genome throughout, the only sequence holding every base it names;
- a `g.` or `m.` base, the genome; a `p.` residue, at either end of the interval or written by the edit, the protein,
  where `Ter` one past a sequence served without its stop is the stop.

A count (`del3`, `delins` with no bases) writes nothing, and an edit that writes nothing is not read for this. A base
written at an uncertain position is refused before anything is read
([An uncertain position names no one change](#an-uncertain-position-names-no-one-change)).

A repeat's range with its unit written claims copies of the unit over the range: the specification writes the range over
the repeated stretch (`g.123_191CAG[23]`). A range that runs past the run of its unit claims copies the reference lacks,
and the count, which is of the run, would leave the bases past it out of the change without saying so. A `p.` repeat
writes no unit in HGVS, whose range is the unit (`p.Arg65_Ser67[12]`); the parser also reads a unit after bare positions
(`p.2346GT[3]`), and that unit is held to the same rule by every operation, `validate` included.

**Example** (`NM_S.1` is spliced from `NC_S.1`, whose g.15 is c.9+1, a G; c.4 is A; the record has C at c.12 where the
genome has T; `NM_R.1` is the same record on the minus strand of `NC_R.1`; `NP_S.1` is `MKLAYR`; `NM_REV.1` is
`ATGAAACAGCAGCAGTTCTAAGG`, three CAG at c.7_15 and TTC at c.16_18):

| Input                                                                     |     | Output                   | Note                                   |
| :------------------------------------------------------------------------ | :-: | :----------------------- | :------------------------------------- |
| `validate` `NM_S.1:c.9+1G>A`                                              | `→` | `true`                   |                                        |
| `validate` `NM_S.1:c.9+1C>A`                                              | `→` | `false`                  | intronic, read on the genome           |
| `c_to_g   NM_S.1:c.9+1C>A`                                                | `→` | `ReferenceMismatchError` | expected C, found G on NC_S.1          |
| `c_to_g   NM_R.1:c.9+1G>A`                                                | `→` | `NC_R.1:g.36C>T`         | the transcript's strand                |
| `c_to_g   NM_S.1:c.12T>A`                                                 | `→` | `ReferenceMismatchError` | the genome's T is not the record's C   |
| `c_to_g   NM_S.1:c.12C>A`                                                 | `→` | `NC_S.1:g.27T>A`         | the record's C, written for the genome |
| `c_to_g   NM_S.1:c.4_6CTG[5]`                                             | `→` | `ReferenceMismatchError` | the unit is not there                  |
| `c_to_g   NM_REV.1:c.7_18CAG[2]`                                          | `→` | `ReferenceMismatchError` | `c.16_18` is not a fourth copy         |
| `c_to_p   NM_S.1:c.*3A>T`                                                 | `→` | `ReferenceMismatchError` | though the prediction reads no codon   |
| `g_to_c   NC_S.1:g.15C>A`                                                 | `→` | `ReferenceMismatchError` |                                        |
| `normalize, to_spdi, to_vrs, canonical_allele, equivalent  NC_S.1:g.6C>T` | `→` | `ReferenceMismatchError` |                                        |
| `to_vrs   NC_S.1:g.6_7delCCinsN[3]`                                       | `→` | `ReferenceMismatchError` |                                        |
| `from_spdi` `NC_S.1:5:C:T`                                                | `→` | `ReferenceMismatchError` | an SPDI deletion writes bases too      |
| `p_to_c, to_vrs, normalize  NP_S.1:p.Arg2Leu`                             | `→` | `ReferenceMismatchError` | residue 2 is Lys                       |
| `equivalent NM_S.1:c.12T>A, NM_S.1:c.12T>A`                               | `→` | `ReferenceMismatchError` | against its own spelling               |

- **Agrees:** biocommons (1.5.7) and VariantValidator refuse an exonic mismatch, `NM_000059.4:c.316A>G`, "Variant
  reference (A) does not agree with reference sequence (G)", and read MUC2's `NM_002457.5:c.12468G>A` against the
  record's C; biocommons checks the residues a `p.` interval names.
- **Differs (intronic):** biocommons does not check an intronic base: its validator refuses `NM_000059.4:c.316+5C>T` and
  `c.316+5G>T` alike ("Cannot validate sequence of an intronic variant"), and its `c_to_g` rewrites both to
  `NC_000013.11:g.32319330G>T` and `c.316+5A>G` to `g.32319330=`. VariantValidator reads the base on the genome as
  weaver does, but warns and corrects rather than refusing:
  `IntronBaseMismatchWarning … Variant reference (C) does not agree with reference sequence (G)`, then answers for
  `c.316+5G>T`.
- *Not checked:* ClinVar, whose descriptions do not test the choice: none of the 100,000 sampled writes a base its
  reference lacks.
- **Spec (agrees):** [general](https://hgvs-nomenclature.org/stable/recommendations/general/): a description is of the
  reference it cites; VRS 2.0.1 states an `Allele` over the sequence's own bases, which a mismatched description cannot
  reach.

<details>
<summary><strong>Tests asserting this choice (36)</strong></summary>

`stated_bases_test::validate_refuses_an_intronic_base_the_genome_does_not_carry`,
`::validate_refuses_the_genomes_base_where_the_record_differs`,
`::validate_reads_a_range_across_an_exon_boundary_on_the_genome`,
`::c_to_g_refuses_an_intronic_base_the_genome_does_not_carry`,
`::c_to_g_carries_an_intronic_base_on_the_transcripts_strand`,
`::c_to_g_refuses_an_exonic_base_the_record_does_not_carry`,
`::c_to_g_writes_the_genomes_base_where_the_record_differs`, `::c_to_g_refuses_a_repeat_unit_the_record_does_not_carry`,
`::validate_refuses_an_intronic_repeat_unit_the_genome_does_not_carry`,
`::c_to_p_refuses_a_three_prime_utr_base_it_predicts_no_change_from`,
`::g_to_c_refuses_an_intronic_base_the_genome_does_not_carry`,
`::normalize_refuses_a_substitution_whose_base_is_not_there`, `::spdi_refuses_a_base_the_genome_does_not_carry`,
`::to_vrs_refuses_a_base_the_genome_does_not_carry`, `::canonical_allele_refuses_a_base_the_genome_does_not_carry`,
`::to_vrs_refuses_deleted_bases_of_a_length_insertion_the_genome_does_not_carry`,
`::from_spdi_refuses_a_deletion_the_sequence_does_not_carry`, `::p_to_c_refuses_a_residue_the_protein_does_not_carry`,
`::normalize_refuses_a_residue_the_protein_does_not_carry`, and the file's other tests, one per operation;
`equivalence_test::a_stated_base_the_record_lacks_is_refused_against_its_own_spelling`,
`::a_stated_residue_the_protein_lacks_is_refused_against_its_own_spelling`,
`::an_allele_stating_a_base_the_record_lacks_is_refused_against_itself_in_another_order`,
`::a_member_at_an_uncertain_position_is_checked_against_its_own_spelling`,
`::a_protein_allele_stating_a_residue_the_protein_lacks_is_refused_against_itself`,
`::a_coding_change_on_a_gene_symbol_is_read_on_the_transcripts_that_hold_its_base`,
`::a_protein_change_on_a_gene_symbol_is_read_on_the_proteins_that_hold_its_residue`,
`::a_change_on_a_gene_symbol_no_transcript_holds_is_refused`;
`transcript_coordinates_test::validate_checks_stated_reference_through_transcript_coordinates`;
`repeat_projection_test::a_range_past_the_run_of_its_unit_is_refused`;
`protein_allele_test::validation_checks_the_named_and_stated_residues`,
`::a_range_past_the_run_of_its_unit_has_no_allele`, `::a_range_past_the_run_of_its_unit_does_not_validate`,
`::a_range_past_the_run_of_its_unit_is_not_normalised`;
`projection_reference_real_test::real_records_that_differ_from_the_genome_project_to_the_targets_bases` (the `validate`
cases); `tests/test_validate_stated_bases.py::test_a_base_the_genome_lacks_is_an_error_naming_the_genome`.

</details>

______________________________________________________________________

### A position past the end of its sequence is an error

> **A description that names a position its sequence does not have is refused by every operation that reads it, with a
> `PositionOutsideSequenceError` naming the sequence, the range and the sequence's length; `validate` answers false, as
> for a written base the sequence lacks. An insertion needs both its flanking bases, so one written after the last base
> is refused too. Positions are checked before bases: a written base past the end is reported as the position it is.**

A position past the end is not a slip that the nearest base can repair. Read as far as the sequence goes, a deletion
past the end deletes fewer bases than it says, and an insertion after the last base, rewritten as a delins of that base,
changes a base it never named: each becomes a different change without a word. This matters most on short references, an
amplicon in a saturation genome editing or deep mutational scanning experiment, where a trimming mistake upstream yields
positions just past the end.

The sequence a position is checked against is the one it numbers, as for written bases
([A written base the reference lacks is an error](#a-written-base-the-reference-lacks-is-an-error)): the genome for `g.`
and `m.`, the transcript record for an exonic `c.`, `n.` or `r.` position, the genome for an intronic one, the protein
for `p.`. A protein served without its stop has the stop one past its last residue, so an extension or a change at the
stop still reads, and the position after the stop is past the end. Projecting a transcript position past the last exon
is refused earlier, by the exon structure
([A position outside every exon is an error](#a-position-outside-every-exon-is-an-error)).

An uncertain position is held to the rule as an exact one is, in every coordinate system: each position it names, its
unknown `?` bounds aside, has to be on the sequence, so `g.(20_25)del` on a nine-base amplicon is refused as
`g.20_25del` is. It names no one base to read, so it states none
([An uncertain position names no one change](#an-uncertain-position-names-no-one-change)). A position before the first
base, which only an intronic offset or a 5'UTR position can name, is a `ValidationError`. Equivalence checks positions
as it checks written bases, before comparing, so a description is refused even against its own spelling.

weaver learns where a sequence ends from the provider's own answers, with no method added to it: a window that runs past
the end comes back short ([the data contract](#a-range-past-the-end-of-a-sequence-returns-the-bases-that-exist)).

SPDI and VRS place a change by interbase coordinates, which can name the point after the last base; an insertion read
there is not refused, and is written as HGVS can write it
([Shift 3', cyclically over repeats](#shift-3-cyclically-over-repeats)).

**Example** (`NC_000099.1` is the nine bases `TTGGGGCTT`; `NM_000099.1` is a 31-base record whose last base is c.\*5;
`NP_000099.1` is `MKLAYR`, served without its stop):

| Input                                 |     | Output                         | Note                                        |
| :------------------------------------ | :-: | :----------------------------- | :------------------------------------------ |
| `normalize` `NC_000099.1:g.9del`      | `→` | `NC_000099.1:g.9del`           | the last base                               |
| `normalize` `NC_000099.1:g.10del`     | `→` | `PositionOutsideSequenceError` | one past it                                 |
| `to_spdi   NC_000099.1:g.8_10del`     | `→` | `PositionOutsideSequenceError` | not `NC_000099.1:7:TT:`, two bases of three |
| `normalize` `NC_000099.1:g.8_9insA`   | `→` | `NC_000099.1:g.8_9insA`        |                                             |
| `normalize` `NC_000099.1:g.9_10insA`  | `→` | `PositionOutsideSequenceError` | not `g.9delinsTA`                           |
| `normalize` `NC_000099.1:g.20A>T`     | `→` | `PositionOutsideSequenceError` | not a mismatch against no base              |
| `validate` `NC_000099.1:g.20del`      | `→` | `false`                        |                                             |
| `c_to_p    NM_000099.1:c.*6del`       | `→` | `PositionOutsideSequenceError` | not `p.(=)`, the 3'UTR's prediction         |
| `validate` `NP_000099.1:p.Ter7Gln`    | `→` | `true`                         | the stop the protein is served without      |
| `normalize` `NP_000099.1:p.Gln8del`   | `→` | `PositionOutsideSequenceError` |                                             |
| `validate` `NC_000099.1:g.(20_25)del` | `→` | `false`                        | an uncertain range still names positions    |

- **Others:** not checked.
- **Spec (agrees):** [numbering](https://hgvs-nomenclature.org/stable/background/numbering/): "it is not allowed to
  describe variants in nucleotides beyond the boundaries of a reference sequence".

<details>
<summary><strong>Tests asserting this choice (27)</strong></summary>

`position_outside_sequence_test::a_deletion_of_the_last_base_normalises`,
`::normalize_refuses_a_deletion_one_past_the_last_base`, `::to_spdi_refuses_a_range_ending_one_past_the_last_base`,
`::an_insertion_between_the_last_two_bases_normalises`, `::normalize_refuses_an_insertion_after_the_last_base`,
`::a_stated_base_past_the_end_is_refused_for_its_position_not_its_base`,
`::validate_answers_false_for_a_deletion_wholly_past_the_end`,
`::c_to_p_refuses_a_three_prime_utr_position_past_the_records_end`,
`::a_protein_served_without_its_stop_has_the_stop_after_its_last_residue`,
`::normalize_refuses_a_protein_position_one_past_the_stop_it_is_served_without`,
`::an_uncertain_position_past_the_end_does_not_validate` (the rows above),
`::an_uncertain_range_reaching_past_the_end_is_not_normalised`,
`::to_vrs_refuses_an_uncertain_range_reaching_past_the_end`, `::a_copy_number_change_reaching_past_the_end_has_no_vrs`,
`::a_copy_number_count_over_a_range_past_the_end_has_no_vrs`,
`::an_allele_with_an_uncertain_member_past_the_end_does_not_validate`, and the file's other tests: the minus-strand
record, intronic, `m.`, `n.` and `r.` positions, and `canonical_allele`, `to_vrs`, `g_to_c` and `equivalent_level`;
`equivalence_test::a_residue_past_the_end_of_the_protein_is_refused_against_its_own_spelling`;
`reference_length_agrees_with_the_sequence`, `a_range_is_refused_exactly_when_it_runs_past_the_end` (properties);
`tests/test_position_outside_sequence.py::test_a_deletion_past_the_end_raises_an_error_naming_the_accession_and_its_length`.

</details>

______________________________________________________________________

### A description is read on a reference of its kind

> **A `p.` description names residues of a protein, and a `g.`, `m.`, `c.`, `n.` or `r.` description bases of a
> nucleotide sequence. Where the provider classifies the accession as the other kind, the description is refused with a
> `ValidationError` (`WrongReferenceKind` in Rust, naming the accession, what it was read as and what the provider says
> it is) before any of it is read: `validate` raises it rather than answering false. An accession the provider cannot
> classify is read as written.**

Read on a transcript, a `p.` residue is compared with a base, and four amino acid letters are base letters:
`NM_003001.3:p.Ala158Pro` validates where base 158 is A, while `p.Leu158Pro` fails as a written residue the reference
lacks, telling the caller the description disagrees with the reference when the accession is of the wrong kind. The
answer is an error, not false, because no version of that accession could hold the description; false says the reference
contradicts it, and is kept for that.

`validate` and `normalize` check every description. Every operation that finds a `p.` description's residues — `p_to_c`,
SPDI, VRS, the canonical allele and equivalence — checks it too. A protein a caller gives `c_to_p`, `r_to_p` or
`protein_allele` to write its prediction on is checked the same way. A transcript model is read only once neither its
accession nor the genome it is asked for on is a protein, and every operation on a `c.`, `n.` or `r.` description and
every projection from `g.` reads one, so each refuses a protein in either place. The operations built on the canonical
allele, and the projection of a `g.` description onto every transcript it lies on, check the `g.` or `m.` description's
own accession.

**Example** (`NM_K.1` is a transcript whose sixth base is A, `NC_K.1` the genome it lies on, `NP_K.1` its protein,
`MKLAYR`, and `XQ_K.1` the same protein under an accession the provider does not classify):

| Input                          |     | Output            | Note                                                  |
| :----------------------------- | :-: | :---------------- | :---------------------------------------------------- |
| `validate` `NM_K.1:p.Ala6Pro`  | `→` | `ValidationError` | NM_K.1 is a transcript accession                      |
| `validate` `NC_K.1:p.Gly1Pro`  | `→` | `ValidationError` |                                                       |
| `normalize` `NM_K.1:p.Leu6Pro` | `→` | `ValidationError` | not a mismatch of L against A                         |
| `to_spdi   NM_K.1:p.Ala6Pro`   | `→` | `ValidationError` | not `NM_K.1:5:A:P`                                    |
| `validate` `NP_K.1:c.2T>A`     | `→` | `ValidationError` | and n., r., g. and m. alike                           |
| `c_to_g    NP_K.1:c.2T>A`      | `→` | `ValidationError` | not "no transcript NP_K.1"                            |
| `g_to_c    NP_K.1:g.4A>T`      | `→` | `ValidationError` | onto NM_K.1; not `NM_K.1:c.-2G>T`                     |
| `c_to_p    NM_K.1:c.4A>G`      | `→` | `ValidationError` | given NC_K.1 as its protein; not `NC_K.1:p.(Lys2Glu)` |
| `normalize` `NP_K.1:g.4A>T`    | `→` | `ValidationError` |                                                       |
| `validate` `NP_K.1:p.Lys2Arg`  | `→` | `true`            |                                                       |
| `validate` `XQ_K.1:p.Lys2Arg`  | `→` | `true`            | read as written                                       |

- **Others:** not checked.
- **Spec (agrees):** [reference sequences](https://hgvs-nomenclature.org/stable/background/refseq/): `p.` is a "protein
  reference sequence", `c.` a "coding DNA reference sequence (based on a protein coding transcript)", `g.` a "linear
  genomic reference sequence".

<details>
<summary><strong>Tests asserting this choice (15)</strong></summary>

`reference_kind_test::validate_refuses_a_protein_description_on_a_transcript`,
`::validate_refuses_a_protein_description_on_a_genome`, `::normalize_refuses_a_protein_description_on_a_transcript`,
`::to_spdi_refuses_a_protein_description_on_a_transcript`, `::validate_refuses_a_nucleotide_description_on_a_protein`,
`::c_to_g_refuses_a_coding_description_on_a_protein`, `::g_to_c_refuses_a_genomic_description_on_a_protein`,
`::c_to_p_refuses_a_genome_as_the_protein_to_predict_on`, `::normalize_refuses_a_genomic_description_on_a_protein`, (the
rows above), and the file's other tests: `n_to_g`, `r_to_g`, `c_to_p`, `to_vrs`, `g_to_c_all`, and a protein as the
sequence a projection lands on; `tests/test_api.py::test_validate_refuses_a_protein_description_on_a_transcript`.

</details>

______________________________________________________________________

### A name that is not one sequence is read on each the store holds

> **A description on a gene symbol, or on an accession without a version, names no one sequence. `consistent_variants`
> reads it on each accession the store holds as one sequence under the name, a gene's accessions that can carry the
> description, or an accession's versions newest first, and keeps those whose sequence holds what the description
> writes. It does not choose among them. Equivalence reads a gene symbol the same way, and two descriptions are as
> equivalent as their closest readings.**

The literature, lab reports and ClinVar write `BRCA2:c.68_69del`, `NM_000059:c.68_69del` and `P38398:p.Cys61Gly`. weaver
reads a description on one sequence, and does not fall back from one version to another ([`PRODUCT.md`](../PRODUCT.md)),
so such a name needs a choice of sequence before anything else can be done with it. That choice is a policy, and callers
want different ones: most want the MANE Select transcript where it is consistent, even when it is not the newest
version; some the newest current version; a cautious one only a name that one sequence supports. weaver answers the
question every policy starts from, which sequences the description can be on, and leaves the choice to the caller. Each
result carries what a policy reads: the accession's status, current, superseded or suppressed, and its tags, MANE
Select, MANE Plus Clinical, RefSeq Select and Ensembl canonical, as an optional accession catalogue reports them.

Being consistent with a sequence is weak evidence. A description that writes one residue matches a version whose
numbering is shifted by an upstream insertion 5–10% of the time by chance, and one that writes no base at all, a bare
`c.68_69del`, matches every version its positions lie on. So each result says whether the description wrote anything
that was checked there.

The answer is a list, and an empty one is an answer: the store holds sequences under the name, and none holds the
description. A versioned description the reference contradicts gives an empty list too, as `validate` gives false. An
error means the store could not say what the name refers to: a name nothing is held under, a gene with no accession of
the description's kind, or an unversioned accession with no catalogue to list its versions. Every description returned
is on an accession that is one sequence, and holds there, so reading it again gives it alone. A record with no version
of its own, a UniProt accession, is its own one version where the catalogue lists it alone, and a catalogue that lists
anything but the name's versions is an error. Kinds are never crossed. A gene symbol is read on the accessions that can
carry the description: a `c.` description on the gene's coding transcripts, an `n.` one on all of them, an `r.` one on
all of them unless it counts a position from the CDS, a `p.` one on the gene's proteins and a `g.` one on its genomic
sequences. A bare transcript does not become its protein.

Equivalence reads a gene symbol on each of the gene's accessions, sets aside those whose reference contradicts the
description, and answers with the strongest verdict any pair of readings gives, whatever order the gene's accessions
come in. It reads the symbol before an `r.` description is projected to its `c.` spelling, so an `r.` description on a
gene symbol compares as its `c.` spelling does. A reading that crosses an exon junction on its transcript is
[refused](#a-range-across-an-exon-junction-is-the-genomic-range) against any reading spelled otherwise, and takes no
part; the refusal is the answer only when no other pair of readings makes the two the same. Answering from any reading
departs from [one reading is an answer](#one-reading-is-an-answer-none-or-several-is-an-error) when the readings
disagree; whether equivalence should instead refuse such a description, listing its readings, is open in
[#145](https://github.com/populationgenomics/hgvs-weaver/issues/145). Equivalence does not read an unversioned accession
on its versions.

**Example** (gene `CG` has transcripts `NM_C.1` and `NM_D.1`, whose c.4 is A, and `NM_C.2`, the newer version of
`NM_C.1`, whose c.4 is G; c.6 is A on all three):

| Input                            |     | Output                                 | Note                                 |
| :------------------------------- | :-: | :------------------------------------- | :----------------------------------- |
| `CG:c.4A>G`                      | `→` | `NM_C.1:c.4A>G`, `NM_D.1:c.4A>G`       | `NM_C.2` holds G at c.4              |
| `CG:p.Lys2Glu`                   | `→` | `NP_C.1:p.Lys2Glu`, `NP_D.1:p.Lys2Glu` | the gene's proteins                  |
| `NM_C:c.6A>G`                    | `→` | `NM_C.2:c.6A>G`, `NM_C.1:c.6A>G`       | newest first                         |
| `NM_C:c.4A>G`                    | `→` | `NM_C.1:c.4A>G`                        |                                      |
| `NM_C:c.6del`                    | `→` | both versions                          | each marked as stating no base       |
| `NM_C.1:c.4A>G`                  | `→` | `NM_C.1:c.4A>G`                        | itself                               |
| `NM_C.2:c.4A>G`                  | `→` | none                                   |                                      |
| `NM_C:c.4A>G` with no catalogue  | `→` | `DataProviderError`                    | nothing lists the versions           |
| `CG:r.4a>g` *vs* `NM_C.1:c.4A>G` | `→` | equivalent                             | read on the gene's transcripts first |

- **Others:** not checked.
- **Spec (silent):** [reference sequences](https://hgvs-nomenclature.org/stable/background/refseq/) asks for a reference
  sequence with its version, and allows a gene symbol only beside one, in parentheses; it says nothing about reading a
  name that is not one sequence.

<details>
<summary><strong>Tests asserting this choice (43)</strong></summary>

`consistent_variants_test::a_gene_symbol_gives_the_description_on_each_transcript_that_holds_it`,
`::a_protein_description_on_a_gene_symbol_gives_each_protein_that_holds_it`,
`::an_r_description_on_a_gene_symbol_gives_each_transcript_that_holds_it`,
`::an_unversioned_accession_gives_each_version_that_holds_it_newest_first`,
`::an_unversioned_accession_gives_only_the_versions_that_hold_it`, `::a_versioned_description_that_holds_gives_itself`,
`::a_versioned_description_that_does_not_hold_gives_nothing`, `::a_description_no_version_holds_gives_nothing`,
`::each_variant_returned_gives_itself_alone`, `::a_description_stating_bases_is_marked_as_stating_them`,
`::a_description_stating_no_bases_is_marked_as_stating_none`,
`::each_variant_carries_what_the_catalogue_records_about_its_accession`,
`::without_a_catalogue_a_gene_symbol_gives_its_variants_with_no_record`,
`::without_a_catalogue_an_unversioned_accession_is_an_error`,
`::an_unversioned_accession_with_no_version_held_is_an_error`,
`::a_gene_symbol_with_no_accession_of_the_descriptions_kind_is_an_error`,
`::an_r_description_on_a_gene_symbol_is_its_own_spelling`,
`::an_r_description_on_a_gene_symbol_is_its_c_spelling_on_a_transcript_of_the_gene`,
`::an_allele_on_a_gene_symbol_gives_the_allele_on_each_transcript_that_holds_it`,
`::a_record_the_catalogue_lists_as_its_own_version_gives_itself`,
`::a_catalogue_listing_another_accession_as_a_version_is_an_error`,
`::a_catalogue_listing_a_version_with_a_leading_zero_is_an_error`, `::a_catalogue_listing_a_version_twice_is_an_error`,
`::a_catalogue_listing_the_bare_name_beside_its_versions_is_an_error`,
`::a_genomic_description_on_a_gene_symbol_with_no_genomic_accession_is_an_error`,
`::a_coding_description_on_a_gene_symbol_is_read_on_its_coding_transcripts`,
`::a_non_coding_description_on_a_gene_symbol_is_read_on_every_transcript`,
`::an_r_description_on_a_gene_symbol_is_read_on_coding_and_non_coding_transcripts`,
`::an_r_description_counting_from_the_cds_on_a_gene_symbol_is_read_on_its_coding_transcripts`,
`::an_r_description_on_a_gene_symbol_is_its_own_spelling_on_a_transcript_whose_junction_it_crosses`,
`::a_non_coding_description_on_a_gene_symbol_is_its_coding_spelling`,
`::a_gene_symbol_is_as_equivalent_as_its_closest_reading`,
`::a_gene_symbol_refused_at_a_junction_names_the_same_reading_in_either_order`,
`::an_r_description_on_a_gene_symbol_is_compared_on_the_transcripts_that_hold_it`,
`::an_r_description_on_a_gene_symbol_crossing_one_transcripts_junction_is_compared_on_the_others`,
`::an_r_description_on_a_gene_symbol_crossing_a_junction_is_refused_where_no_other_reading_matches`;
`tests/test_consistent_variants.py::test_a_catalogue_answering_names_gives_each_variant_its_status_and_tags`,
`::test_a_catalogue_answering_members_is_read_as_one_answering_names`,
`::test_a_status_the_protocol_does_not_name_is_a_provider_error`,
`::test_a_tag_the_protocol_does_not_name_is_a_provider_error`,
`::test_an_unversioned_accession_without_a_catalogue_is_a_provider_error`,
`::test_a_gene_symbol_without_a_catalogue_gives_its_variants_with_no_status`,
`::test_a_description_stating_a_base_is_marked_as_stating_one`.

</details>

## Equivalence

Equivalence compares descriptions by the biological state they leave on the reference rather than by how their HGVS
strings are written.

### Judged by allele and by the protein left behind

> **Two nucleotide descriptions are the same change when they make the same sequence on the genome and state the same
> bases unchanged; for two single changes that change the sequence, that is when their canonical alleles are equal. A
> coding change and a protein description agree when they leave the same protein, and, where they leave it as it is,
> state it of the same residues.**

A copy number written alone has no allele, and is compared by its projection to the genome, as it is to be inside a cis
allele. `NM_X.1:c.10_12copy3` projects to exactly `NC_X.1:g.25_27copy3`, so the two get an Identity verdict. Projection
adds a match between two descriptions that both project to that text and are not the same text: `NR_XR.1:n.24_26copy3`,
on the minus strand, is Analogous to `NM_X.1:c.10_12copy3`. `copy3` and `copy4` are Different.

`Identity` is the same text under spelling comparison; the parentheses of a prediction, the brackets of a one-member
allele and the order of an allele's members are spelling. A transcript description has an Identity verdict with the
genomic description it projects to exactly, and a coding change with its prediction
([below](#judged-by-allele-and-by-the-protein-left-behind)). Cis alleles are compared by
[the sequence their members make](#a-cis-allele-is-the-sequence-its-members-make).
[How it decides](equivalence_logic.md) has the full rules.

A protein description that leaves the protein unchanged is a statement in the same way, and is the same only as a
statement about the same residues. `p.(Leu3=)` and `p.(Ala4=)` leave the same protein but say it of different residues,
so they are Different, as `c.10=` and `c.20=` are; `p.(=)`, about the whole protein, is Different from each, and is the
same as every residue through the stop unchanged, `p.Met1_Ter7=`. Statements that overlap without naming the same
residues are Different: `p.Arg6_Ter7insTer` names the two residues it is inserted between and `p.(Ter7=)` names one, and
counting the overlap as a match would make `p.(Arg6=)` and `p.(Ter7=)` each the same as `p.(Arg6_Ter7=)` but not as each
other, so that equivalence would stop being transitive.

Between a coding identity and a protein description, equivalence asks whether the identity predicts the description, and
its prediction is the residues whose whole codon it covers
([edits outside the CDS](#edits-outside-the-cds-are-statements)): `c.7_10=` is `p.(Leu3=)`, an Identity verdict in any
spelling. ClinVar reads an identity outward, naming every residue whose codon it touches: `c.1114=` as `p.Asn372=`,
`c.949_952=` as `p.Ala317_Ala318=`. biocommons names the first residue it touches, `c.36_74=` as `p.(Leu12=)`. Both are
Different from the identity, unless they happen to be its prediction: Analogous would make them the same change, and
`p.Leu3_Ala4=` claims that Ala4 is unchanged, which `c.7_10=` does not state. An identity that covers no whole codon
makes no protein claim, so it is Different from every protein description, `p.(=)` included. Outward rounding as an
optional prediction is proposed in [issue #83](https://github.com/populationgenomics/hgvs-weaver/issues/83).

A coding change is compared as the statement it predicts: `c.9G>A`, silent in codon 3, predicts `p.(Leu3=)`, while
`c.*3G>A`, in the 3'UTR, predicts `p.(=)` ([edits outside the CDS](#edits-outside-the-cds-are-statements)), so the first
is the same as `p.(Leu3=)` and the second as `p.(=)`. A nucleotide allele is compared by its prediction too, read from
the sequence its members make ([the cis allele entry](#a-cis-allele-is-the-sequence-its-members-make)), so
`c.[4A>T;6A>T]` has an Identity verdict with `p.Lys2Tyr`, and a `g.` allele is taken to each coding transcript first, as
a single `g.` change is. An allele that changes the sequence and states bases predicts both, `c.[13T>G;10_12=]` giving
`p.[(Ala4=;Tyr5Asp)]`, and is compared as that protein allele: an Identity verdict with its spelling, Different from the
single `p.(Tyr5Asp)`, which says nothing of Ala4.

A coding change and a `p.` description are compared by one rule with two `p.` descriptions: the change's prediction
against the description, an Identity verdict as one spelling, an Analogous one when the two can leave the same protein.
One thing differs. A prediction leaves residues it does not name: a frameshift those after its first, an extension those
of its tail, a read-through that runs off the transcript all of what follows. Read from the description, they match any
residue; read from the coding change, they are the residues the edited transcript encodes, and the comparison uses
those. So a coding change is never less equivalent to a description than its prediction is, with one exception that is
the point of reading the sequence: a description that names residues the prediction leaves unnamed matches the
prediction whatever it names, and the coding change only when it names the residues that are there. The forms of unknown
length ClinVar writes — a frameshift or an extension without its length, a stop loss as a substitution — name nothing
past what they write, and match the encoded protein when it begins with them. Where the prediction names no sequence,
`p.(Met1?)`, the coding change is compared as that statement
([below](#a-description-that-says-nothing-matches-nothing)).

**Example** (`NM_X.1`, `NC_X.1`, `NR_XR.1` and `NP_X.1` as in
[the cis allele entry](#a-cis-allele-is-the-sequence-its-members-make); `NM_C.1` is `NM_X.1` with a `CTG` start, its
protein `NP_C.1` the same `MKLAYR`):

| First                        |      | Second                                  | Verdict / Note                                   |
| :--------------------------- | :--: | :-------------------------------------- | :----------------------------------------------- |
| `NM_X.1:c.10_12copy3`        | *vs* | `NC_X.1:g.25_27copy3`                   | Identity: it projects exactly to it              |
| `NM_X.1:c.10_12copy3`        | *vs* | `NR_XR.1:n.24_26copy3`                  | Analogous: both project to `g.25_27copy3`        |
| `NP_X.1:p.(Leu3=)`           | *vs* | `NP_X.1:p.(Ala4=)`                      | Different: Leu3 and Ala4                         |
| `NP_X.1:p.(Leu3=)`           | *vs* | `NP_X.1:p.(=)`                          | Different: one residue, the whole protein        |
| `NP_X.1:p.Met1_Ter7=`        | *vs* | `NP_X.1:p.(=)`                          | Analogous: every residue through the stop        |
| `NM_X.1:c.1_21=`             | *vs* | `NP_X.1:p.(=)`                          | Identity: every codon predicts the whole protein |
| `NP_X.1:p.Arg6_Ter7insTer`   | *vs* | `NP_X.1:p.(Ter7=)`                      | Different: Arg6 and Ter7, and Ter7 alone         |
| `NM_X.1:c.7_10=`             | *vs* | `NP_X.1:p.(Leu3=)`                      | Identity: the whole codon it covers              |
| `NM_X.1:c.7_10=`             | *vs* | `NP_X.1:p.L3=`                          | Identity                                         |
| `NM_X.1:c.7_10=`             | *vs* | `NP_X.1:p.Leu3_Ala4=`                   | Different: it does not state Ala4                |
| `NM_X.1:c.9=`                | *vs* | `NP_X.1:p.Leu3=`                        | Different: it covers no whole codon              |
| `NM_X.1:c.9G>A`              | *vs* | `NP_X.1:p.(Ala4=)`                      | Different: `c.9G>A` predicts `p.(Leu3=)`         |
| `NM_X.1:c.9G>A`              | *vs* | `NP_X.1:p.(Leu3=)`                      | Identity: the prediction as weaver writes it     |
| `NM_X.1:c.*3G>A`             | *vs* | `NP_X.1:p.(=)`                          | Identity                                         |
| `NM_X.1:c.[13T>G;10_12=]`    | *vs* | `NP_X.1:p.(Tyr5Asp)`                    | Different: it predicts `p.[(Ala4=;Tyr5Asp)]`     |
| `NM_X.1:c.[13T>G;10_12=]`    | *vs* | `NP_X.1:p.[Ala4=;Tyr5Asp]`              | Identity: the prediction, confirmed              |
| `NM_X.1:c.[4A>T;6A>T]`       | *vs* | `NP_X.1:p.Lys2Tyr`                      | Identity: the codon the members make             |
| `NM_X.1:c.[6A>T;8T>G]`       | *vs* | `NP_X.1:p.Lys2_Ala4delinsAsnArgAla`     | Analogous: both leave MNRAYR                     |
| `NP_001337263.1:p.Tyr165Ter` | *vs* | `NP_001337263.1:p.Ala164_Tyr165insTer`  | Analogous: both end the protein after 164        |
| `NM_X.1:c.4A>C`              | *vs* | `NP_X.1:p.(Lys2Gln)`                    | Identity: the prediction as weaver writes it     |
| `NM_X.1:c.4A>C`              | *vs* | `NP_X.1:p.Lys2Gln`                      | Identity: the prediction, confirmed              |
| `NM_X.1:c.4A>C`              | *vs* | `NP_X.1:p.K2Q`                          | Identity                                         |
| `NM_C.1:c.6dup`              | *vs* | `NP_C.1:p.Leu3fs`                       | Analogous: `p.(Leu3ThrfsTer8)` begins so         |
| `NM_C.1:c.6dup`              | *vs* | `NP_C.1:p.Ala4fs`                       | Different                                        |
| `NP_001.1:p.Arg97ProfsTer4`  | *vs* | `NP_001.1:p.Arg97delinsProAlaValTer`    | equivalent: Pro Ala Val Ter is four residues     |
| `NP_001.1:p.Arg97ProfsTer4`  | *vs* | `NP_001.1:p.Arg97delinsProAlaValLeuTer` | not: one residue too many                        |

- **Differs:** biocommons compares normalised text, and names the first residue an identity touches; ClinVar names every
  residue an identity touches. weaver claims only the residues of whole codons covered, and grades both other readings
  Different.
- **Spec (silent):** none; HGVS describes, it does not compare.

<details>
<summary><strong>Tests asserting this choice (59)</strong></summary>

`transcript_coordinates_test::canonical_alleles_make_spdi_vrs_and_equivalence_one_value`;
`cis_equivalence_test::a_coding_allele_is_its_prediction_written_unbracketed`,
`::a_coding_allele_is_not_what_one_member_predicts_alone`,
`::a_coding_allele_is_another_description_of_the_protein_it_leaves`,
`::a_frameshifting_allele_is_the_frameshift_written_without_its_length`,
`::a_genomic_allele_is_judged_by_its_prediction_on_the_transcript`,
`::an_allele_stating_residues_beside_a_change_is_not_the_change_alone`,
`::an_allele_stating_residues_beside_a_change_is_its_predicted_protein_allele`,
`::an_allele_with_an_uncertain_member_matches_no_protein_description`,
`::a_protein_description_against_a_coding_allele_is_judged_the_same_either_way`,
`::a_single_change_is_not_a_protein_allele_stating_more`,
`::a_non_coding_allele_is_judged_by_its_prediction_on_the_coding_transcript`,
`::an_rna_allele_is_judged_by_its_coding_prediction`,
`::a_protein_allele_naming_a_residue_its_protein_lacks_is_an_error`;
`equivalence_cases_test::test_clinvar_regression_tyr165ter`, `::test_analogous_fs_wildcard_unification`;
`protein_allele_from_coding_test::a_coding_variant_agrees_with_every_spelling_of_its_consequence`;
`equivalence_test::silent_statements_at_different_residues_differ`,
`::a_silent_residue_is_not_the_whole_protein_unchanged`, `::a_silent_residue_is_its_statement_in_any_spelling`,
`::a_coding_change_predicted_silent_is_its_statement`,
`::a_coding_change_predicted_silent_says_nothing_of_another_residue`,
`::a_coding_change_is_its_prediction_written_unbracketed`,
`::a_frameshift_from_a_non_aug_start_is_the_frameshift_written_without_its_length`,
`::a_frameshift_from_a_non_aug_start_is_not_one_from_a_later_residue`,
`::a_frameshift_past_a_selenocysteine_is_the_frameshift_written_without_its_length`,
`::a_description_that_does_not_read_on_its_protein_is_an_error`,
`::a_transcript_that_cannot_predict_does_not_hide_one_that_agrees`,
`::a_transcript_that_cannot_predict_is_the_error_when_none_agrees`,
`::a_three_prime_utr_change_is_the_whole_protein_unchanged`, `::a_three_prime_utr_change_is_not_the_stop_unchanged`,
`::a_stop_inserted_before_the_stop_states_its_two_flanks`,
`::an_unknown_change_from_the_stop_is_not_the_protein_unchanged`,
`::a_silent_change_in_the_stop_codon_is_the_stop_written_as_itself`,
`::a_silent_change_in_the_stop_codon_is_not_a_stop_loss`, `::the_stop_unchanged_is_the_stop_written_as_itself`,
`::replacing_the_stop_over_a_range_is_not_the_protein_unchanged`,
`::every_residue_through_the_stop_unchanged_is_the_whole_protein_unchanged`,
`::every_residue_but_the_stop_unchanged_is_not_the_whole_protein_unchanged`,
`::an_identity_of_every_codon_is_the_whole_protein_unchanged`,
`::an_identity_of_every_codon_from_the_5_utr_is_every_residue_unchanged`,
`::a_stop_inserted_before_the_stop_is_not_the_stop_unchanged`,
`::a_silent_change_in_the_stop_codon_is_not_a_stop_inserted_before_it`,
`::an_insertion_before_the_stop_is_the_residue_added_before_it`,
`::a_silent_prediction_is_not_read_again_on_the_protein`, `::one_base_unchanged_is_not_the_whole_protein_unchanged`,
`::an_identity_is_the_whole_codons_it_covers_as_predicted`, `::an_identity_is_its_prediction_in_another_spelling`,
`::an_identity_is_not_every_residue_it_touches`, `::an_identity_across_two_codons_is_not_the_first_residue_alone`;
`equivalence_cases_test::one_copy_of_a_run_of_one_is_not_the_whole_protein_unchanged`;
`equivalence_test::a_lone_copy_number_compares_by_projection`; `a_variant_agrees_with_its_projection`,
`equivalence_of_single_variants_is_transitive`, `a_single_statement_never_equals_a_change`,
`single_statements_are_the_same_when_they_name_the_same_bases`, `protein_side_equivalence_is_transitive`,
`a_coding_variant_is_at_least_as_equivalent_as_its_prediction` and `a_coding_variant_is_its_prediction_written_open`
(properties).

</details>

______________________________________________________________________

### A description that says nothing matches nothing

> **`p.?` matches no other description; `p.Met1?` says only where the change starts and matches only a description whose
> change starts there.**

A coding change that alters the start codon, including one that starts in the 5'UTR and reaches into it, is predicted
`p.(Met1?)` and compared as that statement. It matches ClinVar's `Met1fs`, which starts its change there, and not
`Leu3fs`, a commitment weaver did not make about a later residue. `p.Met1?` and `p.Met1Xaa`, an unknown residue in place
of Met1, are Analogous, not the same text.

A `?` after any other residue, `p.Arg12?` or `p.(Arg12?)`, is a recorded extension beyond the specification, which
writes the form only at the start codon. weaver reads it as `p.Met1?` is read, a change from that residue on of which
nothing more is said, and it parses, prints, reloads from a dict and compares as that: Analogous to a change starting at
`Arg12`, from a `p.` description or predicted from a coding change, and Different from one starting anywhere else. The
alternatives were to refuse it, which loses a description others write, or to read it as a substitution to an unknown
residue, `p.Arg12Xaa`, the stronger claim that only that one residue changed; the weaker reading claims less than the
text might mean and never more.

**Example:**

| First                |      | Second              | Verdict / Note                                                                 |
| :------------------- | :--: | :------------------ | :----------------------------------------------------------------------------- |
| `NM_X.1:c.-3_2del`   | *vs* | `NP_X.1:p.Leu3fs`   | not equivalent: the deletion is `p.(Met1?)`, which promises nothing about Leu3 |
| `NM_W.1:c.-3_4del`   | *vs* | `NP_W.1:p.Met1fs`   | Analogous: `p.(Met1?)` and Met1fs both start at Met1                           |
| `NM_X.1:c.-5_*14del` | *vs* | `NP_X.1:p.0?`       | equivalent                                                                     |
| `NM_X.1:c.-5_*14del` | *vs* | `NP_X.1:p.0`        | equivalent                                                                     |
| `NP_W.1:p.Arg12?`    | *vs* | `NP_W.1:p.Arg12Gly` | Analogous: the change starts at Arg12                                          |
| `NM_W.1:c.34C>G`     | *vs* | `NP_W.1:p.Arg12?`   | Analogous: predicted `p.(Arg12Gly)`                                            |
| `NP_W.1:p.Arg12?`    | *vs* | `NP_W.1:p.Arg13Gly` | Different                                                                      |

- **Differs:** ClinVar commits to a frameshift at Met1 where weaver says only that the change starts there; the two are
  Analogous.
- **Spec (agrees; silent on a `?` after any residue but `Met1`):**
  [protein substitution](https://hgvs-nomenclature.org/stable/recommendations/protein/substitution/) defines `p.?` and
  `p.(Met1?)` as statements of what is not known. The reading of `p.Arg12?` is weaver's.

<details>
<summary><strong>Tests asserting this choice (16)</strong></summary>

`protein_allele_from_coding_test::a_coding_variant_agrees_with_every_spelling_of_its_consequence`;
`statements_test::a_start_loss_is_the_parsed_predicted_unknown_change_from_met1`,
`::a_start_loss_is_the_unknown_change_from_met1_stated`, `::a_start_loss_is_a_frameshift_from_met1`,
`::a_start_loss_is_not_a_frameshift_from_a_later_residue`, `::an_unknown_change_from_a_residue_is_an_unknown_effect`,
`::an_unknown_change_over_a_range_does_not_parse`, `::an_unknown_change_from_an_uncertain_residue_does_not_parse`,
`::an_unknown_change_from_met1_is_not_the_same_text_as_an_unknown_residue_there`,
`::an_unknown_change_from_a_residue_prints_back_as_parsed`, `::an_unknown_change_from_a_residue_survives_json`,
`::an_unknown_change_from_a_residue_matches_a_change_starting_there`,
`::an_unknown_change_from_a_residue_does_not_match_a_change_starting_after_it`,
`::an_unknown_change_from_a_residue_matches_a_coding_change_predicted_there`,
`::a_predicted_unknown_change_from_a_residue_is_the_stated_one`;
`printed_reparse_test::an_unknown_change_from_a_residue_past_met1`.

</details>

______________________________________________________________________

### An N-terminal extension adds residues before Met1

> **`p.Met1ext-N` is read as the protein with N residues added before Met1: the first a Met, or the residue named after
> `ext`, the rest unknown. A residue written before `ext` is what Met1 becomes. An upstream extension written at any
> residue but Met1, or with a stop for Met1 or the residues it adds, has no reading, and is an error.**

A new start upstream of Met1 leaves every residue of the protein in place and adds a run before it, so equivalence
compares it as that protein, with an unknown residue matching any. The specification glosses `p.Met1ext-5` as a new
initiation site "starting with amino acid `Met-5`", which is where the Met comes from; a description that names another
residue there, `extLeu-5`, is read as naming it. Read as the C-terminal extension it is written beside, an N-terminal
one would match a stop loss and every other upstream extension whatever its length. weaver does not predict an
N-terminal extension from a coding change ([edits outside the CDS](#edits-outside-the-cds-are-statements)), so the
reading bears on two `p.` descriptions.

A residue written before `ext`, `p.Met1Valext-4`, is a form the specification says not to write: when Met1 changes as
well, the change "is **not** described as an extension (`p.Met1Valext-4`) since `Met1`, part of the normal amino acid
sequence, is changed", and is written as an insertion, `p.Met1_Leu2insArgSerThrVal`. weaver reads the form anyway,
because it has one mechanical reading
([one reading is an answer](#one-reading-is-an-answer-none-or-several-is-an-error)): the residue before `ext` is what
Met1 becomes, as before `ext` in a C-terminal extension it is what the stop becomes. So read, `p.Met1Valext-4` is the
protein the insertion HGVS recommends leaves, and the two are Analogous; refusing it would lose a description someone
wrote for a change the recommended form describes.

**Example** (`NP_X.1` is `MKLAYR`):

| First                   |      | Second                              | Verdict / Note                                    |
| :---------------------- | :--: | :---------------------------------- | :------------------------------------------------ |
| `NP_X.1:p.Met1ext-2`    | *vs* | `NP_X.1:p.Met1delinsMetGlyMet`      | Analogous: MXMKLAYR and MGMKLAYR                  |
| `NP_X.1:p.Met1ext-5`    | *vs* | `NP_X.1:p.Met1ext-8`                | Different: five residues added, and eight         |
| `NP_X.1:p.Met1ext-5`    | *vs* | `NP_X.1:p.Met1extLeu-5`             | Different: the new start is a Met, and a Leu      |
| `NP_X.1:p.Met1ext-5`    | *vs* | `NP_X.1:p.Ter7GlnextTer?`           | Different: added before Met1, not after Arg6      |
| `NP_X.1:p.Met1Valext-4` | *vs* | `NP_X.1:p.Met1_Lys2insArgSerThrVal` | Analogous: MXXXVKLAYR and MRSTVKLAYR              |
| `NP_X.1:p.Lys2ext-5`    | *vs* | `NP_X.1:p.Met1ext-5`                | ValidationError: no reading                       |
| `NP_X.1:p.Met1Terext-3` | *vs* | `NP_X.1:p.Met1ext-3`                | ValidationError: it would stop before the protein |

- **Others:** not checked.
- **Spec (agrees on `p.Met1ext-N`; **differs**: reads `p.Met1Xxxext-N`, which it says not to write):**
  [extension](https://hgvs-nomenclature.org/stable/recommendations/protein/extension/): `p.Met1ext-5`, "a new upstream
  translation initiation site starting with amino acid `Met-5`"; a start at `Met-4` with Met1 changed to Val is
  `p.Met1_Leu2insArgSerThrVal`, "**not** described as an extension (`p.Met1Valext-4`)".

<details>
<summary><strong>Tests asserting this choice (7)</strong></summary>

`equivalence_test::an_n_terminal_extension_is_not_a_c_terminal_one`,
`::n_terminal_extensions_from_different_starts_differ`,
`::an_n_terminal_extension_is_a_met_and_unknown_residues_before_met1`,
`::an_n_terminal_extension_from_another_residue_is_not_one_from_a_met`,
`::an_n_terminal_extension_is_the_residues_it_adds_before_the_protein`,
`::an_upstream_extension_from_a_residue_past_met1_is_an_error`,
`::an_upstream_extension_that_makes_met1_a_stop_is_an_error`.

</details>

______________________________________________________________________

### An uncertain position names no one change

> **A description whose position is uncertain, once what it names is checked, is the same as itself and different from
> every other: it has no canonical allele and no SPDI, is not projected between the genome and a transcript, and
> predicts no protein. In a cis allele such a member is compared by its spelling, and the members, as everywhere, in any
> order. It writes no reference bases: `g.(1_3)delG`, `c.(4_6)dupA` and `g.(1_3)T>A` are refused by every operation that
> reads them.**

`g.(3_4)del` deletes one base somewhere in g.3 to g.4; `g.3_4del` deletes both, and `g.3del` names one of the two
candidates. Neither is what the uncertain description says, so comparing either against it on the genome would claim a
knowledge the description disclaims. The same holds for breakpoints known only to ranges, `g.(1_3)_(10_12)del`, for an
uncertain transcript interval, `c.(4_6)del`, and for an uncertain residue range, `p.(Lys2_Leu3)del`. Reading any of them
at the first base of each range would turn the uncertainty into a definite change. A genomic interval cannot carry the
uncertainty of a transcript one, nor the other way round, so `c_to_g` refuses `c.(4_6)del` rather than write the exact
`g.` interval it would otherwise give, `g_to_c` refuses `g.(109_110)del`, and `c_to_p` refuses `c.(4_6)del` rather than
translate codons it does not name.

A base written at an uncertain position would have to be somewhere in the range, which names several alleles rather than
one, and checking it anywhere in particular would choose one. Where the written bases are a run, the uncertainty adds
nothing: one G deleted from `GGG` is the same change wherever it is written, and the
[3' rule](#shift-3-cyclically-over-repeats) writes it once. So written reference bases at an uncertain position are a
`ValidationError`, from `validate`, `normalize`, every VRS object and equivalence alike, whether or not the bases are
there. Inserted bases state nothing about the reference and stay, and the forms uncertain positions are written for,
breakpoints known to ranges and deletions of an unstated extent, write no bases. Of the 44.3 million distinct nucleotide
descriptions in ClinVar, 78,992 have an uncertain position and one writes reference bases at it.

A parenthesised single position, `g.(5)_(12)del`, is exact ([Range bounds](#uncertain-breakpoints-become-range-bounds)):
it is Analogous to `g.5_12del`, the same allele in another spelling, normalises and has an SPDI as that does, and a copy
number written so is the one written bare. A deletion with uncertain breakpoints still has a VRS Allele with Range
bounds; it is the canonical allele, the one value every exact spelling of a change shares, that an uncertain description
lacks. In a cis allele the rule applies member by member: a `c.` allele with an uncertain member has no VRS on the
genome, and the error names the member; a `g.` allele keeps that member's Range bounds.

In equivalence the rule is also member by member. An uncertain member matches only a member spelled as it is, once an
`m.` member is read as `g.` and an `r.` member as its `c.` or `n.` spelling, as a description alone is. The exact
members beside it are compared by their canonical alleles, as an exact single change is, so `g.[(3_4)del;10_11insA]` is
`g.[(3_4)del;10dup]` wherever g.10 is an A: `10dup` and `10_11insA` are judged by one rule whatever stands beside them.
The members of a `[;]` allele are unordered, so `g.[(3_4)del;10G>A]` is `g.[10G>A;(3_4)del]`, and a member written twice
counts once, so `g.[(3_4)del;(3_4)del;10G>A]` is `g.[(3_4)del;10G>A]`. An uncertain member is still never an exact one:
`g.[(3_4)del;10G>A]` is not `g.[3del;10G>A]`. Before anything is compared, the allele is held to the
[overlap rule](#overlapping-members-of-a-cis-allele-need-one-reading) as `validate` holds it, an uncertain member on its
outer bounds: `g.[(3_4)del;10G>A;10G>C]` is refused as `g.[10G>A;10G>C]` is, and `g.[(3_12)del;10G>A]`, whose deletion
may remove the g.10 the other member changes, is refused too, against its own spelling as against any other.

**Example** (`NC_TEST.1` is `ACGT` repeated; `NM_X.1:c.4_6` is `NC_X.1:g.109_111`; `NC_S.1:g.6_8` is `ATG` and
`NM_S.1:c.4_6` is `AAA`):

| Input                                                  |      | Output                                 | Note                                   |
| :----------------------------------------------------- | :--: | :------------------------------------- | :------------------------------------- |
| `NC_TEST.1:g.(1003_1004)del`                           | *vs* | `NC_TEST.1:g.1003_1004del`             | Different                              |
| `NC_TEST.1:g.(1003_1004)del`                           | *vs* | `NC_TEST.1:g.1003del`                  | Different                              |
| `NC_TEST.1:g.(1003_1004)del`                           | *vs* | `NC_TEST.1:g.(1003_1004)del`           | Identity                               |
| `NC_TEST.1:g.(1001_1003)_(1010_1012)del`               | *vs* | `NC_TEST.1:g.1001_1010del`             | Different                              |
| `NM_X.1:c.(4_6)del`                                    | *vs* | `NC_X.1:g.109_111del`                  | Different                              |
| `NP_X.1:p.(Lys2_Leu3)del`                              | *vs* | `NP_X.1:p.Lys2_Leu3del`                | Different                              |
| `NM_X.1:c.(4_6)del`                                    | *vs* | `NP_X.1:p.(Lys2del)`                   | Different: `c.4_6del` would predict it |
| `NC_TEST.1:g.(1005)_(1012)del`                         | *vs* | `NC_TEST.1:g.1005_1012del`             | Analogous                              |
| `NC_TEST.1:g.[(1003_1004)del;1007G>A]`                 | *vs* | `NC_TEST.1:g.[1007G>A;(1003_1004)del]` | Identity: the members in another order |
| `NC_TEST.1:g.[(1003_1004)del;1007G>A]`                 | *vs* | `NC_TEST.1:g.[1007G>A;1003del]`        | Different                              |
| `NC_TEST.1:g.[(1003_1004)del;1001_1002insA]`           | *vs* | `NC_TEST.1:g.[1001dup;(1003_1004)del]` | Analogous: insA and dup are one allele |
| `NC_TEST.1:m.[(1003_1004)del;1007G>A]`                 | *vs* | `NC_TEST.1:g.[1007G>A;(1003_1004)del]` | Identity: m. is g. on the same bases   |
| `NC_TEST.1:g.[(1003_1004)del;1007G>A;1007G>C]`         | *vs* | `NC_TEST.1:g.[(1003_1004)del;1007G>A]` | refused: two bases at `g.1007`         |
| `NM_X.1:c.[(4_6)del;10G>A]`                            | *vs* | `NM_X.1:c.[10G>A;(4_6)del]`            | Identity                               |
| `canonical_allele, to_spdi NC_TEST.1:g.(1003_1004)del` | `→`  | `UnsupportedOperation`                 |                                        |
| `c_to_g, c_to_p NM_X.1:c.(4_6)del`                     | `→`  | `UnsupportedOperation`                 |                                        |
| `g_to_c NC_X.1:g.(109_110)del`                         | `→`  | `UnsupportedOperation`                 |                                        |
| `validate, normalize, to_vrs NC_S.1:g.(6_8)delA`       | `→`  | `ValidationError`                      | g.6 is an A; the position is a range   |
| `validate NM_S.1:c.(4_6)delA`                          | `→`  | `ValidationError`                      |                                        |
| `validate NC_S.1:g.(6_8)del`                           | `→`  | `true`                                 | writes no bases                        |

- **Others:** not checked.
- **Spec (agrees):** [uncertain](https://hgvs-nomenclature.org/stable/recommendations/uncertain/): `(A_B)_(C_D)` "where
  `B_C` describes the minimal extent and `A_D` the maximal". That two such descriptions are Different unless written
  alike is weaver's reading; the specification does not compare descriptions.

<details>
<summary><strong>Tests asserting this choice (49)</strong></summary>

`equivalence_test::one_base_deleted_somewhere_in_a_range_is_not_the_range_deleted`,
`::one_base_deleted_somewhere_in_a_range_is_not_its_first_base_deleted`,
`::one_base_deleted_somewhere_in_a_range_is_itself`,
`::a_deletion_between_uncertain_breakpoints_is_not_one_from_their_first_bases`,
`::a_copy_number_somewhere_in_a_range_is_not_one_of_the_range`,
`::a_coding_deletion_over_an_uncertain_range_is_not_the_exact_one`,
`::a_coding_deletion_over_an_uncertain_range_is_not_the_exact_genomic_one`,
`::a_protein_deletion_over_an_uncertain_range_is_not_the_exact_one`,
`::one_base_deleted_somewhere_in_a_range_has_no_canonical_allele`,
`::a_coding_deletion_over_an_uncertain_range_has_no_genomic_form`,
`::a_coding_deletion_over_an_uncertain_range_is_not_a_protein_change`,
`::a_coding_deletion_over_an_uncertain_range_predicts_no_protein`,
`::one_base_deleted_somewhere_in_a_range_has_no_spdi`,
`::a_copy_number_between_parenthesised_single_bases_is_the_exact_one`,
`::a_deletion_between_parenthesised_single_bases_is_the_exact_one`,
`::a_deletion_between_parenthesised_single_bases_has_the_exact_ones_spdi`,
`::a_genomic_deletion_somewhere_in_a_range_has_no_transcript_form`,
`::a_cis_allele_with_an_uncertain_coding_member_has_no_vrs_on_the_genome`,
`::a_cis_allele_with_a_member_somewhere_in_a_range_is_not_the_exact_allele`,
`::a_cis_allele_with_a_member_between_parenthesised_single_bases_normalises_as_the_exact_one`,
`::a_cis_allele_with_an_uncertain_member_is_itself_in_another_order`,
`::a_coding_cis_allele_with_an_uncertain_member_is_itself_in_another_order`,
`::a_cis_allele_with_an_uncertain_member_in_another_order_is_not_the_exact_allele`,
`::a_coding_cis_allele_with_an_uncertain_member_is_not_the_exact_allele`,
`::cis_alleles_with_different_uncertain_members_differ`, `::an_uncertain_member_written_twice_counts_once`,
`::the_exact_members_beside_an_uncertain_one_compare_by_their_alleles`,
`::the_exact_coding_members_beside_an_uncertain_one_compare_by_their_alleles`,
`::exact_members_that_differ_beside_an_uncertain_one_differ`,
`::a_mitochondrial_uncertain_member_is_its_genomic_spelling`, `::an_rna_uncertain_member_is_its_coding_spelling`,
`::a_protein_cis_allele_with_an_uncertain_member_is_itself_in_another_order`,
`::the_exact_protein_members_beside_an_uncertain_one_compare_by_their_alleles`;
`cis_equivalence_test::exact_members_beside_an_uncertain_one_that_contradict_are_refused`,
`::exact_members_beside_an_uncertain_one_that_contradict_are_refused_against_themselves`,
`::an_exact_member_inside_an_uncertain_one_is_refused_against_its_own_spelling`,
`::an_uncertain_member_beside_an_intronic_one_is_itself_in_another_order`,
`::an_uncertain_member_beside_an_intronic_one_is_held_to_the_overlap_rule`;
`vrs_range_test::uncertain_breakpoints_become_ranges`;
`stated_bases_test::validate_refuses_bases_stated_at_an_uncertain_genomic_position`,
`::validate_refuses_bases_stated_at_an_uncertain_transcript_position`,
`::normalize_refuses_bases_stated_at_an_uncertain_position`, `::to_vrs_refuses_bases_stated_at_an_uncertain_position`,
`::equivalence_refuses_bases_stated_at_an_uncertain_position_against_its_own_spelling`,
`::an_uncertain_deletion_stating_no_bases_validates`,
`::a_copy_number_change_refuses_bases_stated_at_an_uncertain_position`,
`::validate_refuses_bases_stated_at_an_uncertain_mitochondrial_position`,
`::bases_inserted_at_an_uncertain_position_are_not_refused`;
`cis_phased_test::validate_refuses_bases_stated_at_an_uncertain_position_in_an_allele`.

</details>

______________________________________________________________________

### Judging with no protein sequence is an error

> **Two protein descriptions are compared on the protein they leave, which needs the sequence; without it the judgement
> is an error, not a guess.**

Reconciling only the residues that two descriptions happen to name in their text cannot tell whether unnamed
intermediate residues make the two descriptions produce the same protein.

**Example:**

| Input                                                                        |     | Output                                                                                          |
| :--------------------------------------------------------------------------- | :-: | :---------------------------------------------------------------------------------------------- |
| `NP_0001.1:p.Ala201_Val202insGlyProGlyAla  vs  NP_0001.1:p.Gly198_Ala201dup` | `→` | Err, not Unknown: residues 199 and 200 are named by neither, and may well make these one change |

- **Spec (silent):** none.

<details>
<summary><strong>Tests asserting this choice (1)</strong></summary>

`equivalence_test::equivalence_needs_the_sequence`.

</details>

______________________________________________________________________

### Versions of one protein accession are compared on each

> **ClinVar often names an older `NP_` version. Each description is first checked on the version it names, which the
> provider must serve. Two descriptions on different versions are the same change when their edits are spelled alike, or
> when both leave the same protein on each version; one that does not read on the other's version names a change that
> version lacks, and the two differ. A different accession is not the same protein.**

Reading both descriptions on one version would make the answer depend on which is given first: a description that names
a residue the other version lacks would be an error one way round and a difference the other. Versions of one protein
are nearly always one sequence, so reading on each costs nothing where they agree, and where they differ at the residues
a description names, the two descriptions are about different proteins there.

**Example:**

| First                |      | Second             | Verdict / Note                                                                   |
| :------------------- | :--: | :----------------- | :------------------------------------------------------------------------------- |
| `NP_X.1:p.(Lys2Gln)` | *vs* | `NP_X.0:p.Lys2Gln` | equivalent                                                                       |
| `NP_X.1:p.Lys2Gln`   | *vs* | `NP_Y.1:p.Lys2Gln` | not equivalent                                                                   |
| `NP_X.1:p.Leu3del`   | *vs* | `NP_X.0:p.Leu4del` | not equivalent: one Leu of two on an `NP_X.0` of `MKLLYR`, but `NP_X.1` has Ala4 |

- **Spec (silent):** none.

<details>
<summary><strong>Tests asserting this choice (9)</strong></summary>

`protein_allele_from_coding_test::a_coding_variant_agrees_with_every_spelling_of_its_consequence`,
`::a_protein_description_naming_a_residue_another_version_lacks_is_different_in_either_order`,
`::protein_descriptions_alike_on_one_version_only_are_different_in_either_order`,
`::protein_descriptions_alike_on_both_versions_are_analogous_in_either_order`,
`::protein_alleles_alike_on_one_version_only_are_different_in_either_order`,
`::a_protein_allele_naming_a_residue_another_version_lacks_is_different_in_either_order`,
`::protein_alleles_alike_on_both_versions_are_analogous_in_either_order`,
`::a_protein_allele_and_one_description_alike_on_both_versions_are_analogous_in_either_order`,
`::a_protein_version_the_provider_does_not_serve_is_an_error_in_either_order`.

</details>

______________________________________________________________________

### A protein description is predicted only on its own transcripts

> **A nucleotide description is compared with a `p.` description through the coding transcripts that encode that
> protein: those the provider pairs with it, in any version, and those whose CDS translates to its sequence when the
> provider names it among the proteins of the transcript's gene. A transcript of another protein contributes nothing, so
> a description whose only coding transcripts encode other proteins is Different, a paralogue's included. A transcript
> whose translation is the protein's, when it names no gene or the provider names no protein of its gene, is an error.
> The description is still read on every transcript first, so a base it writes that a transcript lacks is the error it
> was.**

A `g.` change lies on every transcript that overlaps it, and where two genes overlap, or one gene's transcripts read
different frames, a change alters a residue of each protein, numbered by each. A prediction made on one gene's
transcript is a claim about that gene's protein; written with the other protein's accession, its text can coincide with
a change the other protein could carry and match a description it says nothing about. The same holds for a `c.` change
compared with the protein of another transcript.

Which protein a transcript encodes is answered two ways. The provider's pairing is the one that names the protein when
`c_to_p` is given none, and it settles versions: a transcript paired with `NP_X.2` encodes `NP_X.1` for this purpose, as
[versions of one accession are compared on each](#versions-of-one-protein-accession-are-compared-on-each). A pairing
names one publisher's accession, though, and an Ensembl transcript paired with its `ENSP` encodes the RefSeq protein of
the same sequence just as well; so does another isoform of the gene whose protein has its own accession and the same
sequence, and a transcript the provider pairs with nothing. Comparing names alone would set them aside and answer
Different with confidence, where the sequences say the prediction is about the protein named.

Those are read from the sequence, within the transcript's gene: the transcript takes part when its CDS, translated as
its record writes it, is the protein's sequence and the provider names the protein among the proteins of the
transcript's gene. A sequence alone cannot tell a gene's own transcript from a paralogue's that encodes the same
residues at another locus, and a change on the paralogue is not a change to this protein; the gene can. The question is
asked from the transcript's side, gene to proteins, because that is the lookup a provider serves: hgvs-weaver-data
answers a transcript's protein and a gene's transcripts and proteins, and not a protein's transcripts. A protein the
gene's list does not name is another gene's, or one the provider does not know, and the transcript is set aside, as a
paralogue's is. Where the transcript names no gene, or the provider names no protein of its gene, its own protein is
unknown, and so is whether a matching translation is the protein's or a paralogue's: that is an error rather than either
answer, since an Identity verdict could be a paralogue's change and Different the confident wrong answer the sequence
check exists to avoid. A transcript whose translation differs is Different there, as a protein it does not encode.
Reading the sequence needs the transcript and the protein; a provider that holds neither says so, and that is the error,
as it is for a prediction that fails, when no transcript makes the two equivalent.

**Example** (`NC_G.1` carries two genes: `NM_A.1` encodes `NP_A.1`, `MLMLLLL`, and `NM_B.1`, from an `ATG` two codons
on, `NP_B.1`, `MLLLL`; g.18 is in Leu5 of the first and Leu3 of the second. One coding sequence encodes `MKLAYR` under
several names: of gene `XG`, `NM_X.1` paired with `NP_X.1`, the isoform `NM_X2.1` with `NP_X2.1`, `ENST0001.1` with
`ENSP0001.1`, and `NM_U.1` with nothing; of the paralogue `PG`, on `NC_P.1`, `NM_P.1` with `NP_P.1`; of `LG`, `NM_L.1`
with nothing, so that no protein of `LG` is known. `NP_Z.1` is `MKLAYR` and paired with nothing; `NP_Q.1` is `MKLAYQ`.
The provider answers as hgvs-weaver-data's does):

| First                |      | Second             | Verdict / Note                                     |
| :------------------- | :--: | :----------------- | :------------------------------------------------- |
| `NC_G.1:g.18C>G`     | *vs* | `NP_B.1:p.Leu3Val` | Identity: NM_B.1 predicts it                       |
| `NC_G.1:g.18C>G`     | *vs* | `NP_B.1:p.Leu5Val` | Different: only NM_A.1 predicts Leu5Val, of NP_A.1 |
| `NM_A.1:c.13C>G`     | *vs* | `NP_B.1:p.Leu5Val` | Different                                          |
| `NM_A.1:c.13T>G`     | *vs* | `NP_B.1:p.Leu5Val` | ReferenceMismatch: `c.13` is a C                   |
| `ENST0001.1:c.4A>C`  | *vs* | `NP_X.1:p.Lys2Gln` | Identity: of XG, and it translates to NP_X.1       |
| `NM_X2.1:c.4A>C`     | *vs* | `NP_X.1:p.Lys2Gln` | Identity: another isoform of XG                    |
| `NM_U.1:c.4A>C`      | *vs* | `NP_X.1:p.Lys2Gln` | Identity                                           |
| `NM_U.1:c.4A>C`      | *vs* | `NP_Q.1:p.Lys2Gln` | Different: NP_Q.1 is MKLAYQ                        |
| `NM_P.1:c.4A>C`      | *vs* | `NP_X.1:p.Lys2Gln` | Different: a paralogue's transcript                |
| `NC_P.1:g.109A>C`    | *vs* | `NP_X.1:p.Lys2Gln` | Different: it lies on the paralogue only           |
| `NM_U.1:c.4A>C`      | *vs* | `NP_Z.1:p.Lys2Gln` | Different: XG's proteins do not include NP_Z.1     |
| `NM_L.1:c.4A>C`      | *vs* | `NP_X.1:p.Lys2Gln` | ValidationError: no protein of LG is known         |
| `NM_ABSENT.1:c.4A>C` | *vs* | `NP_X.1:p.Lys2Gln` | DataProviderError: no transcript NM_ABSENT.1       |

- **Others:** not checked.
- **Spec (silent):** none; HGVS describes, it does not compare.

<details>
<summary><strong>Tests asserting this choice (12)</strong></summary>

`equivalence_test::a_protein_change_is_not_predicted_by_another_genes_transcript`,
`::a_coding_change_does_not_predict_another_genes_protein`,
`::an_unpaired_transcript_that_translates_to_another_protein_does_not_predict_it`,
`::a_paralogue_with_the_same_protein_does_not_predict_it`,
`::a_genomic_change_on_a_paralogue_only_does_not_predict_the_protein`,
`::a_translation_matching_a_protein_its_gene_does_not_name_does_not_predict_it`,
`::a_translation_matching_the_protein_on_a_gene_with_no_named_protein_is_an_error`. The answers this keeps, through
another publisher's transcript, another isoform, an unpaired transcript and a missing one, are held by
`::a_transcript_paired_with_another_publishers_copy_of_the_protein_predicts_it`,
`::another_isoform_of_the_same_protein_predicts_it`,
`::an_unpaired_transcript_that_translates_to_the_protein_predicts_it`,
`::a_change_that_does_not_read_on_another_genes_transcript_is_an_error` and
`::a_transcript_the_provider_does_not_hold_is_its_error`.

</details>

______________________________________________________________________

### A cis allele is the sequence its members make

> **`c.[a;b]` names the sequence that applying every member to the reference makes. Two descriptions are the same change
> when they make the same sequence, whatever order the members are written in, however the change is split between them,
> and whether or not it is written as an allele at all.**

HGVS defines an allele as "a series of variants on one chromosome" and writes each member as it would be written alone:
`c.[2376G>C;3103del]` contains "two different changes, `c.2376G>C` and `c.3103del`". Each member is therefore numbered
against the reference, not against a sequence an earlier member has already edited, and applying the members in any
order gives one sequence. "Variants should be listed in genomic order", from the alleles page's answer on a simplified
haplotype format, is a convention for writing them, not part of what they mean.

The specification goes further and treats different splits of one change as spellings of one allele. Its delins page
recommends `c.235_237delinsTAT` over `c.[235A>T;237G>T]`, because a tool reading the members one at a time would predict
"two different substitutions at one position", `p.[Lys79*;Lys79Asn]`, where the codon in fact becomes Tyr. It gives
`c.[850_869del;874_881del;887_897del;901_902insG]` as "an alternative description" of `c.850_901delinsTTCCTCGATGCCTG`.
And asked whether a BRCA1 change from `..CATGACA..` to `..CATATAACA..` may be written `c.[2077G>A;2077_2078insTA]`, it
answers that "the correct description of this variant is `NM_007294.3:c.2077delinsATA`": a correction of the spelling,
for the same sequence. An earlier answer added that the allele form was acceptable; the page has withdrawn that, so
reading `c.[2077G>A;2077_2078insTA]` as an allele with one reading is weaver's choice
([below](#overlapping-members-of-a-cis-allele-need-one-reading)). Matching members one by one cannot see any of this. It
finds no member of `c.[7C>T;8T>G]` in `c.7_8delinsTG`, and in the repeat below it pairs the two deletions, which happen
to be one allele, and fails on the substitutions, which are not, although the two descriptions make the same sequence.

So weaver applies both descriptions and compares what they make. The comparison need not cover the whole reference:
outside the stretch from the first base either description touches to the last, both are the reference, so the two
sequences are equal exactly when they are equal inside it. Nothing about the reference widens the stretch: a deletion
written at one end of a run and its equal written at the other each touch their own end, so the stretch already holds
both. The comparison does not build the edited sequences, and what it reads is bounded by the edits and the repeats they
sit in, the bases full justification already reads for one insertion or deletion, so two members a megabase apart cost
no more than two side by side: the bases between them, which both descriptions leave as the reference, are compared by
position, not read.

A nucleotide allele is compared on the genome. Each member is projected to the genome on its own, and the two projected
descriptions are applied there. Where the provider has no genome sequence, the comparison raises the provider's error,
even when every member is in an exon, unless the two descriptions are one spelling, the members in any order: that is an
Identity verdict, and nothing is projected. Comparing on the transcript whenever both descriptions are on one would
answer a different question. On `NM_S.1`, which is `NM_X.1` with exon 1 ending at c.5, `c.[4A>T;6A>T]` and
`c.4_6delinsTAT` make one transcript. The first projects to `g.[19A>T;31A>T]`; the second is a `c.` change across an
exon junction, which [projects over the intron](#a-range-across-an-exon-junction-is-the-genomic-range), to
`g.19_31delinsTAT`. Each description is the same change as its own projection, and the two projections are different
genomes; had the transcript made the two descriptions the same change, equivalence would stop being transitive. A single
change meets the same case: c.4_6 of `NM_S.1` is `AA|A`, and `c.5del` and `c.6del` make one transcript but delete g.20
and g.31.

Projection keeps the reading the allele has where it is written. A duplication inserts its copy 3' of the original on
its own strand, so on the minus strand the copy lands 5' of the original on the genome. `NR_XR.1:n.[23_25dup;22_23insA]`
is accepted on the transcript, the A going before what is copied, as in `c.[7_9dup;6_7insA]`. Written as `g.26_28dup`,
the duplication would insert at g.28_29, where the A, projected as `g.28_29insT`, also goes, and the pair would make the
allele an [ambiguous description](#overlapping-members-of-a-cis-allele-need-one-reading). So projection is member by
member, except that a minus-strand duplication beside an insertion at the junction its genomic form would use is written
on the genome as the insertion it is, `g.25_26insCCT`, and the allele projects to `g.[25_26insCCT;28_29insT]`, which
makes what the transcript reading makes and normalises to `g.28_29insCCTT`.

A one-member allele makes what its member makes, so `c.[7C>T]` is `c.7C>T`, and an allele and a single description are
the same change when they make the same sequence. The brackets of a one-member allele are spelling, as the parentheses
of a prediction are, so the two get an Identity verdict, as `c.=` and `c.[=]` do. The order of the members is spelling
too, so `c.[8T>G;7C>T]` and `c.[7C>T;8T>G]` get an Identity verdict. So does `m.` against `g.`: on the mitochondrial
genome the two number the same bases, so `m.[22C>T;28T>G]` and `g.[28T>G;22C>T]` get an Identity verdict, as `m.22C>T`
and `g.22C>T` do.

An allele says more than the sequence it makes when some of its members change nothing. An identity member, `c.10_12=`,
states that its bases are unchanged, and members that cancel each other state the same of the bases they are written
over. So a nucleotide description has two parts to compare, the sequence it makes and the bases it states, and two
descriptions are the same when both match, projected to the genome. `c.[7C>T;10_12=]` makes what `c.7C>T` makes and also
states c.10 to c.12, so the two are Different. A description that makes the reference is all statement: `c.10=` and
`c.20=` are Different, and `c.10=` and `NC_X.1:g.25=`, its projection, get an Identity verdict. Members that cancel name
the bases they are written over, an insertion naming its two flanks, with no widening over a repeat, as for the
comparison's stretch: on `NM_X.1`, whose c.4_6 is `AAA`, `c.[4_5insA;5del]` is `c.4_5=` and not `c.4_6=`, though c.6 is
in the same run, and beside a change they still state it, so `c.[4_5insA;5del;13T>G]` is `c.[4_5=;13T>G]` and not
`c.13T>G`. Where cancelling members are written is part of what they state: on the same run, `c.[5_6insA;6del]` is
`c.5_6=`, so it is Different from `c.[4_5insA;5del]`, although the two make one sequence and each pair, read as a
change, would be written at any place in the run. Which members count as cancelling, and the cases where none do, is set
out with [normalisation](#members-of-a-cis-allele-that-meet-are-written-as-one-change), which writes them as identities.
Whether members cancel is a fact about the reference, not the text: on `TTTTTTTTTT` the same pair makes `g.5T>A`, a
change, and states nothing.

The comparison is the equality of one value, the pair of sequence and stated bases, so equivalence between nucleotide
descriptions is transitive; across nucleotide and protein, and through a protein residue left unnamed, it is not, as the
paragraph on frameshifts below and [the bracketing entry](#a-prediction-is-bracketed-as-hgvs-writes-it) record. The
alternatives were to ignore what is stated, which would make a check at c.10 the same as a check at c.20, and to ignore
it only beside a change, which would make `c.[7C>T;10_12=]`, a screen's record that c.10 to c.12 were assayed in that
combination, the same as `c.7C>T`, which records nothing about them.

Read from the sequence, a protein consequence comes from the codons all the members leave, as the delins page asks:
`c.[4A>T;6A>T]` turns the codon `AAA` into `TAT`. An allele that makes the reference predicts what its statement
predicts, and a statement names a residue only when it states the residue's whole codon, as
[an identity inside the codons](#edits-outside-the-cds-are-statements) does. `c.[10_12=;19_21=]`, two whole codons, is
`p.[(Ala4=;Ter7=)]`, the predicted allele written as the protein alleles page writes one, the parentheses inside the
brackets. A statement covering no whole codon makes no protein statement: `c.[4_5insA;5del]`, read as `c.4_5=`, states
two of the three bases of codon 2, and `c.[10=;20=]` one base each of codons 4 and 7, so `c_to_p` raises
`NoProteinStatementError` for both. An allele that changes the sequence and states bases predicts both: a member adds a
residue, silent, to the predicted allele only when the allele states that residue's whole codon and the change leaves it
as it was, so `c.[13T>G;10_12=]` is `p.[(Ala4=;Tyr5Asp)]`, while a statement of part of a codon adds nothing, so
`c.[4_5insA;5del;13T>G]` is `p.(Tyr5Asp)`. A statement in a codon the change alters adds nothing either, since the
change names that residue: `c.[4_5insA;5del;6A>T]` is `p.(Lys2Asn)`. Nor does a statement outside the codons, or of a
codon read in a new frame or past a new stop; `p.(=)` is about the whole protein and does not stand beside a change.

The protein is read from the whole edited sequence, and then written as the protein alleles page writes changes in cis,
`p.[(Ser68Arg;Asn594del)]`: changes separated by at least one untouched codon, with the frame back as the reference's
between them, are separate members, so `c.[4A>C;13T>G]` is `p.[(Lys2Gln;Tyr5Asp)]`, while changes in adjacent codons
merge into one delins, `c.[6A>T;8T>G]` the delins `p.(Lys2_Leu3delinsAsnArg)`, as HGVS merges adjacent changes. Two
frameshifts that restore the frame are one change, the residues between them, `c.[5del;10dup]` the delins
`p.(Lys2_Leu3delinsAsnTrp)` rather than two frameshifts. A change that shifts the frame or ends the protein holds every
change after it, since what follows is read anew or not at all: `c.[4A>T;13T>G]` is `p.(Lys2Ter)`, and `c.[4A>C;10del]`
is `p.[(Lys2Gln;Ala4ProfsTer?)]`. Each member is described as that change alone would be, so the members together leave
the protein the whole edited sequence encodes, which is what equivalence compares (below). A silent change beside a
change that alters residues adds nothing, since that change already predicts every residue it leaves: `c.[4A>C;15T>C]`
is `p.(Lys2Gln)`, as the delins it makes is, wherever the silent change lies. Where every change is silent, each names
the residues of the codons it touches unchanged, as a statement does: `c.[9G>A;15T>C]` is `p.[(Leu3=;Tyr5=)]`, and
beside a statement the two are one run, `c.[12C>T;13_15=]` giving `p.(Ala4_Tyr5=)`.

Where the members lie is read as it is for one change. Each member is placed on its own 3'-most spelling, as
[a single change is](#a-change-to-the-start-codon-is-an-unknown-change-from-met1), and if the change then alters the
first codon the prediction is `p.(Met1?)`. A member wholly in the 5'UTR, beside changes that leave the first codon,
makes the protein `p.?`, as it does alone, since weaver does not read the 5'UTR for a new start: `c.[-3G>A;13T>G]` is
`p.?`, the same as the delins `c.-3_13delinsAGGATGAAACTGGCCG` it makes, which keeps the ATG in place. A member's 3'-most
spelling is found against the reference, which is not what the allele makes where another member lies on the way, so
members whose moves reach each other are placed as the one change they make, until no two do, as a single delins of them
would be: in `c.[-2_-1insGA;1A>C]` the insertion alone moves past c.1, which the substitution changes, and the two
together are `c.1_2insGC`, `p.(Met1?)`. A change in an intron is read on no codon, so an allele with one predicts `p.?`,
while identities state the whole codons they cover between them, an intron between them or not. A member past the stop
codon enters the prediction only where translation of the edited sequence reaches it: `c.[13T>G;*3G>A]` is
`p.(Tyr5Asp)`, while `c.[19T>C;*6T>A]` loses the stop and finds a new one two codons on, `p.(Ter7GlnextTer2)`. Where a
member past the stop turns the members before it from in frame to out of frame, or back, the read-through is neither
their frameshift nor their in-frame change, and the allele is refused: `c.[19T>C;*2del]`. A member is past the stop only
where the change the members make needs a base past it in every spelling: `c.[15_16insGG;18_21dup]` writes its copy
after the stop, but makes what `c.16_17delinsGGCGCTAA` makes, and is `p.(Arg6delinsGlyAlaAsn)` as that is. The exception
is a frame shifted at the stop itself and restored past it, which reads in frame as an extension, `c.[20del;*2_*3insA]`
giving `p.(Ter7TyrextTer4)`. A frameshift that a later member shifts again stays a frameshift, read from the sequence.
Members apart are described as their own changes even where one delins of the same bases would be a single frameshift:
`c.[13T>C;19T>C]` is `p.[(Tyr5His;Ter7GlnextTer4)]`, while `c.13_19delinsCATCGCC`, which makes the same sequence, is
`p.(Tyr5HisfsTer7)`, because
[a stop lost after an earlier change is a frameshift](#a-stop-lost-after-an-earlier-change-is-a-frameshift) only where
one change makes both. The allele states two changes with an unchanged codon between them, and its description names the
change at each, as it does for members apart anywhere else in the CDS; written as one frameshift, it would name a change
the allele does not state. Equivalence compares the two descriptions by the protein each leaves, which is the same, and
grades them Analogous. A deletion of the whole CDS from the 5'UTR, apart from the other members, is `p.0?`; merged with
a member beside it, it is the delins they make together, as for one change. `p.?`, `p.(Met1?)`, `p.0?` and `p.(=)` stand
alone: nothing is stated beside them. A member at an uncertain position, or one whose bases are not spelled out, leaves
no codons to read, so `c_to_p` refuses the allele naming it, even where that member alone, in a UTR or an intron, would
answer; a contradictory or ambiguous allele is refused as it is everywhere. On a CDS open at its 3' end, an allele is
predicted unless the change its members make, or one of the changes it is finally written as, needs a base past the last
whole codon the record carries ([the open CDS entry](#an-open-cds-end-numbers-no-position)): `c.[5C>T;29G>A]` is
`p.[(Ala2Val;Gly10Glu)]` on a ten-codon fragment, and `c.[5C>T;28_30del]` is refused.

Some members cannot be applied to a sequence. Two kinds leave the allele with no one sequence to compare: a position
that is uncertain, `g.(?_5)_(10_?)del`, which is not projected either, and a statement that names no bases: `?`, `spl`,
`0` or `r.(?)`, found, among nucleotide alleles, only in `r.` alleles, since the whole-sequence `c.=`
[cannot share an allele with a change](#overlapping-members-of-a-cis-allele-need-one-reading). An allele with either is
compared member by member, as [the uncertain position entry](#an-uncertain-position-names-no-one-change) sets out: an
uncertain member matches a member spelled as it is and each exact member is compared by its canonical allele, so
`g.[(30_31)del;22C>T;23T>G]` is not `g.[(30_31)del;22_23delinsTG]`, though the exact members make one sequence; an
allele with a statement that names no bases among several members is the same only as its own spelling. The rest leave
the members beside them readable: inserted bases that are not spelled out, `insN[20]`, or written `N`, which is a base
not spelled out; a copy number; and a conversion, whose bases weaver does not model, and which is not an identity though
it prints as one. A positional identity, `c.10_12=`, is not among them: it replaces its bases with themselves, so
`c.[7C>T;10_12=]` makes what `c.7C>T` makes, and states c.10 to c.12 besides. An allele with members that cannot be
applied is compared in two parts: the members that can be applied by the sequence they make, as above, and the members
that cannot as an unordered collection of their projections to the genome, identical members counting once, as an edit
written twice is read once, so `g.[30_35copy3;30_35copy3]` is `g.30_35copy3`. Two alleles are the same change when both
parts match. An applicable part that makes the reference is compared as the statement it makes, so
`c.[4_5insA;5del;10_12copy3]` is `c.[4_5=;10_12copy3]` and not `c.[13=;10_12copy3]`. Order still does not matter, so
`g.[22C>T;30_35copy3]` is `g.[30_35copy3;22C>T]`, and a split of the applicable part still does not, so
`c.[7C>T;8T>G;10_12copy3]` is `c.[7_8delinsTG;10_12copy3]`; a member that cannot be applied matches only its own
projection, so `30_35copy3` is not `30_35copy4`. The projection, not the text as written, is compared, so
`c.[7_8delinsTG;10_12copy3]` and `g.[22C>T;23T>G;25_27copy3]` are one allele though `10_12copy3` and `25_27copy3` are
different text. Such a member is still held to the [overlap rule](#overlapping-members-of-a-cis-allele-need-one-reading)
on its outer bounds, so `g.[22C>T;20_30copy3]` is refused rather than compared in two parts.

A `p.` frameshift or extension can be applied. Equivalence already turns a single one into
[the protein it leaves](equivalence_logic.md#the-protein-a-description-leaves): residues it does not name match any
residue, and with no length the protein is of unknown length. A member of an allele is read the same way, a frameshift
replacing everything from its residue on, so a member after it overlaps it. Compared as text instead, an allele would be
judged by a different rule from the change it contains: on `NP_X.1`, `p.Leu3ProfsTer3` leaves `MK`, `P`, one unnamed
residue, then the end, and is Analogous with `p.Leu3delinsProAlaTer`, which leaves `MKPA`; but
`p.[Lys2Gly;Leu3ProfsTer3]`, leaving `MGP` and one residue, would be Different from `p.[Lys2Gly;Leu3delinsProAlaTer]`,
leaving `MGPA`, by text alone. Read as proteins, the two alleles are Analogous as their frameshift and delins are. The
match through an unnamed residue is "can be the same", so it is not transitive: `p.Leu3ProfsTer3` is Analogous with both
`p.Leu3delinsProAlaTer` and `p.Leu3delinsProGlyTer`, which are Different from each other.

A protein allele is thus compared as a nucleotide allele is, by what it leaves and what it states: the protein its
changes leave, and the residues its statements name, those that meet made one. So `p.[Lys2Gly;Leu3Val]` is
`p.Lys2_Leu3delinsGlyVal`, `p.[Ala4=;Tyr5=]` is `p.Ala4_Tyr5=`, and `p.[Ala4=;Tyr5Asp]` is not `p.Tyr5Asp`. A prediction
from a coding allele meets a stated `p.` description the same way, so how either splits the change does not matter:
`c.[4A>C;13T>G]`, predicted `p.[(Lys2Gln;Tyr5Asp)]`, is Analogous with `p.Lys2_Tyr5delinsGlnLeuAlaAsp`. Two members that
reach for one residue, or a member after a frameshift, a stop or an end of unknown length, leave the allele no reading,
and it is refused as a contradictory nucleotide allele is, by every operation that reads it: `validate`, `normalize`,
`to_vrs` before a block is built, `from_vrs` reading a block back, and equivalence. As for nucleotide members, an
insertion beside a change, on either side, shares no residue with it, `p.[Lys2_Leu3insGln;Leu3Pro]`. A change is set
against an identity by the residues it alters, trimmed of those it writes back, so an insertion or a duplication beside
an identity changes nothing it states: on `MKLAAAYRQ`, `p.[Ala6_Tyr7insAla;Tyr7=]` and `p.[Ala5=;Ala5dup]` have
readings. At either end of the protein an insertion is read with the end it extends, as an extension that adds residues
there is, since a change cut at the stop does not say which it was: `p.[Ter10=;Ter10GlnextTer5]`,
`p.[Ter10=;Gln9_Ter10insGln]`, `p.[Ter10=;Gln9dup]` and `p.[Met1=;Met1ext-5]` have none. Two insertions at one point
leave their order unsaid, a duplication's copy among them, `p.[Ala4dup;Ala4_Ala5insGly]`; and one change written twice
is read once, `p.[Tyr5Asp;Tyr5Asp]`. A member that names no residues, `p.Met1?`, does not excuse the others from the
rule. So `p.[Lys2_Leu3insGln;Lys2_Leu3insGly]`, which inserts twice between Lys2 and Leu3 and does not say in which
order, has no VRS block, as `c.[6_7insCAG;6_7insGGG]` has none. A member that names no stretch of residues to replace,
an uncertain range, `p.Met1?` or `p.?`, leaves the allele no one protein; such alleles are compared member by member, as
nucleotide alleles with an uncertain member are.

A VRS identifier is not a key for the change. `to_vrs`
[merges the members that meet on the genome](#members-of-a-cis-allele-that-meet-are-written-as-one-change) into one
Allele each, so an allele whose members all meet is rendered as the Allele of the plain description: c.7 and c.8 of
`NM_X.1` are g.22 and g.23, which touch, so `c.[7C>T;8T>G]` is one Allele, that of `c.7_8delinsTG`, with its identifier.
On `NM_S.1`, whose c.5 and c.6 lie either side of the intron, `c.[5del;6del]` is apart on the genome and is a block of
two Alleles. Two descriptions get one identifier only where the change is split into Alleles the same way:
`c.[5A>G;9G>T]` is a `CisPhasedBlock` of two Alleles and `c.5_9delinsGACTT` one Allele, the same change with different
identifiers. Equivalence, which compares the sequences, decides whether two descriptions are the same change. Other
producers build a block from members translated one at a time (MaveDB, for one, translates each member with ga4gh.vrs
and assembles the block), so weaver's identifier differs from theirs wherever members meet: MaveDB's stored blocks for
adjacent multi-variants, `c.[7C>T;8T>G]` among them, will not match weaver's Allele. The block's identifier does not
depend on member order ([below](#cisphasedblock-members-are-sorted-before-digesting)).

**Example** (`NM_X.1` is `GGGGG` `ATG AAA CTG GCC TAT CGC TAA` `CCGTATAAGTAAGG`, Met Lys Leu Ala Tyr Arg Ter, at genomic
index 10 of `NC_X.1`, so c.7 is g.22; `NR_XR.1` reads the same forty bases of `NC_X.1` on the minus strand, so n.23 is
g.28 and n.29 is g.22; `NP_X.1` is `MKLAYR`; `NM_S.1` is `NM_X.1` with exon 1 ending at c.5 and a ten-base intron after
it in `NC_S.1`, so c.4 is g.19 and c.6 is g.31):

```text
c.1_21 of NM_X.1                       ATG AAA CTG GCC TAT CGC TAA
NM_X.1:c.[7C>T;8T>G]                   ATG AAA TGG GCC TAT CGC TAA
NM_X.1:c.7_8delinsTG                   ATG AAA TGG GCC TAT CGC TAA    Analogous: the same sequence
NM_X.1:c.[8T>G;7C>T]                   ATG AAA TGG GCC TAT CGC TAA    Identity with c.[7C>T;8T>G]: order is spelling
NM_X.1:c.7_8delinsTA                   ATG AAA TAG GCC TAT CGC TAA    Different from c.[7C>T;8T>G]

NM_X.1:c.[7C>T;13T>G]                  ATG AAA TTG GCC GAT CGC TAA
NC_X.1:g.[22C>T;28T>G]                 the same bases                 Identity: the members project exactly to it
NR_XR.1:n.[23A>C;29G>A]                the same bases                 Analogous: the same sequence on the genome
NM_X.1:c.7C>T                          ATG AAA TTG GCC TAT CGC TAA    Different from c.[7C>T;13T>G]: a member short
NM_X.1:c.[7C>T]                        ATG AAA TTG GCC TAT CGC TAA    Identity with c.7C>T
NC_X.1:m.[22C>T;28T>G]  vs  NC_X.1:g.[28T>G;22C>T]                    Identity: m. and g. number the same bases
NM_X.1:c.[7C>T;10_12=]                 ATG AAA TTG GCC TAT CGC TAA    Different from c.7C>T: it also states c.10_12
NM_X.1:c.10=  vs  NM_X.1:c.20=         the reference for both         Different: statements about c.10 and c.20
NM_X.1:c.10=  vs  NC_X.1:g.25=         the reference for both         Identity: it projects exactly to it
NM_X.1:c.[4_5insA;5del]  vs  c.4_5=    the reference for both         Analogous: the members name c.4 and c.5
NM_X.1:c.[4_5insA;5del]  vs  c.4_6=    the reference for both         Different: c.6 is in the run, but not named
NM_X.1:c.[4_5insA;5del]  vs  c.10=     the reference for both         Different
NM_X.1:c.[4_5insA;5del]  vs  c.[5_6insA;6del]                         Different: c.4_5= and c.5_6=, placed where written
NM_X.1:c.[4_5insA;5del;13T>G]          ATG AAA CTG GCC GAT CGC TAA    Analogous with c.[4_5=;13T>G]
                                                                      Different from c.13T>G: c.4 and c.5 stated
on TTTTTTTTTT:
X:g.[4_5insA;5del]  vs  X:g.5T>A       TTTTATTTTT for both            Analogous: here the members change a base

NM_X.1:c.[4_5insA;5del]                →  NoProteinStatementError     c.4_5= states part of codon 2
NM_X.1:c.[10=;20=]                     →  NoProteinStatementError     part of codon 4 and part of codon 7
NM_X.1:c.[10_12=;19_21=]               →  NP_X.1:p.[(Ala4=;Ter7=)]    codons 4 and 7 whole
NM_X.1:c.[13T>G;10_12=]                →  NP_X.1:p.[(Ala4=;Tyr5Asp)]  the change and the statement
NM_X.1:c.[4_5insA;5del;13T>G]          →  NP_X.1:p.(Tyr5Asp)          part of codon 2 adds nothing
NM_X.1:c.[4_5insA;5del;6A>T]           →  NP_X.1:p.(Lys2Asn)          the stated bases are in the changed codon

NM_X.1:c.[4A>T;6A>T]                   ATG TAT CTG GCC TAT CGC TAA    →  NP_X.1:p.(Lys2Tyr)
NM_X.1:c.4_6delinsTAT                  ATG TAT CTG GCC TAT CGC TAA    Analogous with c.[4A>T;6A>T]
                                                                      not p.[(Lys2Ter;Lys2Asn)], what the members predict alone
NM_X.1:c.[6A>T;8T>G]                   →  NP_X.1:p.(Lys2_Leu3delinsAsnArg)     adjacent codons, one delins
NM_X.1:c.[4A>C;13T>G]                  →  NP_X.1:p.[(Lys2Gln;Tyr5Asp)]         Leu3 and Ala4 between: two members
NM_X.1:c.[4A>C;15T>C]                  →  NP_X.1:p.(Lys2Gln)                   a silent change beside it adds nothing
NM_X.1:c.[4A>T;13T>G]                  →  NP_X.1:p.(Lys2Ter)                   nothing after the stop is read
NM_X.1:c.[4A>C;10del]                  →  NP_X.1:p.[(Lys2Gln;Ala4ProfsTer?)]   the frameshift holds what follows
NM_X.1:c.[5del;10dup]                  →  NP_X.1:p.(Lys2_Leu3delinsAsnTrp)     the frame restored
NM_X.1:c.[1_3=;5del]                   →  NP_X.1:p.[(Met1=;Lys2AsnfsTer?)]     a statement before a frameshift
NM_X.1:c.[5del;13_15=]                 →  NP_X.1:p.(Lys2AsnfsTer?)             one after it adds nothing
NM_X.1:c.[1A>G;13T>G]                  →  NP_X.1:p.(Met1?)
NM_X.1:c.[-3G>A;13T>G]                 →  NP_X.1:p.?                           the 5'UTR member; the first codon untouched
NM_X.1:c.[-2_-1insGA;1A>C]             →  NP_X.1:p.(Met1?)                     placed together: c.1_2insGC
NM_X.1:c.[13T>G;*3G>A]                 →  NP_X.1:p.(Tyr5Asp)                   translation stops before c.*3
NM_X.1:c.[19T>C;*6T>A]                 →  NP_X.1:p.(Ter7GlnextTer2)            the read-through reaches c.*6
NM_X.1:c.[19T>C;*2del]                 →  refused: c.*2del shifts the read-through's frame
NM_X.1:c.[15_16insGG;18_21dup]         →  NP_X.1:p.(Arg6delinsGlyAlaAsn)       as c.16_17delinsGGCGCTAA: nothing past the stop
NM_X.1:c.[20del;*2_*3insA]             →  NP_X.1:p.(Ter7TyrextTer4)            shifted at the stop, restored past it
NM_X.1:c.[12C>T;13_15=]                →  NP_X.1:p.(Ala4_Tyr5=)                a silent change and a statement, one run
NM_S.1:c.[5+2T>A;13T>G]                →  NP_X.1:p.?                           a change in the intron
NM_X.1:c.[13T>G;(4_9)del]              →  refused, naming (4_9)del: no codons to read

on TTCAGCAGTT:
X:g.[3_5del;7A>T]                      TTCTGTT
X:g.[4A>T;6_8del]                      TTCTGTT                        Analogous: the same sequence, though 7A>T and 4A>T differ alone
X:g.4_7delinsT                         TTCTGTT                        Analogous

NP_X.1:p.[Lys2Gly;Leu3Val]             MGVAYR
NP_X.1:p.Lys2_Leu3delinsGlyVal         MGVAYR                         Analogous
NP_X.1:p.Lys2Gly                       MGLAYR                         Different
NP_X.1:p.[Lys2Gly;Leu3ProfsTer3]       MGP, one residue, end
NP_X.1:p.[Lys2Gly;Leu3delinsProAlaTer] MGPA, end                      Analogous: the unnamed residue matches A

NC_X.1:g.[22C>T;30_35copy3]  vs  NC_X.1:g.[30_35copy3;22C>T]          Identity: the same members in another order
NC_X.1:g.[22C>T;30_35copy3]  vs  NC_X.1:g.[22C>T;30_35copy4]          Different: three copies, four copies
NM_X.1:c.[7C>T;10_12copy3]   vs  NC_X.1:g.[22C>T;25_27copy3]          Identity: the members project exactly to it
NM_X.1:c.[7_8delinsTG;10_12copy3]  vs  NC_X.1:g.[22C>T;23T>G;25_27copy3]  Analogous: the same sequence, the same copy number
NC_X.1:g.[(30_31)del;22C>T;23T>G]  vs  NC_X.1:g.[(30_31)del;22_23delinsTG]  Different: compared member by member
NC_X.1:g.[22C>T;20_30copy3]                                           refused: g.22 is inside the counted stretch

NP_X.1:p.[Ala4=;Tyr5=]  vs  NP_X.1:p.Ala4_Tyr5=                       Analogous: the same residues stated
NP_X.1:p.[Ala4=;Tyr5Asp]  vs  NP_X.1:p.Tyr5Asp                        Different: one states Ala4
NM_X.1:c.[4A>C;13T>G]  vs  NP_X.1:p.Lys2_Tyr5delinsGlnLeuAlaAsp       Analogous: one protein, split otherwise
NP_X.1:p.[Lys2Gly;Lys2Val]                                            refused: two members reach for Lys2

c.4_9 of NM_S.1                        AA|ACTG                        exon 1 ends at c.5
NM_S.1:c.[4A>T;6A>T]                   TA|TCTG                        Identity with NC_S.1:g.[19A>T;31A>T]
NM_S.1:c.4_6delinsTAT                  TA|TCTG                        Different from c.[4A>T;6A>T]: on the genome
                                                                      it is g.19_31delinsTAT, the intron deleted
NM_S.1:c.5del  vs  NM_S.1:c.6del       AACTG for both                 Different: g.20del and g.31del

to_vrs_variation NM_X.1:c.[7C>T;8T>G]    →  an Allele, ga4gh:VA.…, that of c.7_8delinsTG: the members touch
to_vrs_variation NM_X.1:c.[5A>G;9G>T]    →  a CisPhasedBlock of two Alleles, ga4gh:CPB.…
to_vrs_variation NM_X.1:c.[4A>T;6A>T]    →  a CisPhasedBlock, that of NC_X.1:g.[19A>T;21A>T]: no codon on the genome
to_vrs_variation NM_X.1:c.5_9delinsGACTT →  an Allele, ga4gh:VA.…     the same change, another identifier
```

- **Differs:** mavehgvs 0.8.1 compares the members as written: `c.[7C>T;8T>G]` is not `c.7_8delinsTG`, and members out
  of order are a parse error unless `relaxed_ordering` sorts them.
- **Others:** biocommons 1.5.7 does not parse cis alleles; VariantValidator and ClinVar not checked.
- **Spec (agrees on the predicted protein allele; silent on comparing):**
  [protein alleles](https://hgvs-nomenclature.org/stable/recommendations/protein/alleles/) writes changes in cis as
  `p.[(Ser68Arg;Asn594del)]`, the form `c_to_p` writes for changes apart, and HGVS merges changes in adjacent residues
  into one delins, as weaver does. HGVS describes, it does not compare. What the comparison rests on:
  [alleles](https://hgvs-nomenclature.org/stable/recommendations/DNA/alleles/): "a series of variants on one
  chromosome", and, in its answer on a simplified haplotype format, listed "in genomic order";
  [deletion-insertion](https://hgvs-nomenclature.org/stable/recommendations/DNA/delins/) for `c.[235A>T;237G>T]`, the
  "alternative description" of `c.850_901delinsTTCCTCGATGCCTG` and `c.2077delinsATA`. It says which spelling to write,
  not how to compare two; that reading is weaver's.

<details>
<summary><strong>Tests asserting this choice (167)</strong></summary>

the comparison: `cis_equivalence_test::adjacent_substitutions_are_the_delins_they_make`,
`::a_delins_is_the_adjacent_substitutions_it_makes`,
`::adjacent_substitutions_are_not_a_delins_making_another_sequence`,
`::an_allele_of_one_delins_is_the_substitutions_it_makes`, `::a_delins_over_an_unchanged_base_is_its_changed_members`,
`::a_change_split_differently_between_members_is_one_change`, `::a_duplication_in_an_allele_is_the_insertion_it_makes`,
`::a_duplication_in_an_allele_is_one_written_elsewhere_in_its_run`,
`::a_transcript_allele_is_its_genomic_spelling_unnormalised`,
`::a_mitochondrial_allele_is_identical_to_the_genomic_one_it_spells`,
`::a_mitochondrial_allele_is_identical_to_its_coding_projection`,
`::a_mitochondrial_allele_is_the_genomic_delins_it_makes`, `::an_allele_is_not_one_of_its_members`,
`::an_allele_is_not_one_with_a_member_more`, `::an_allele_is_not_one_with_a_member_changed`,
`::an_allele_of_one_member_is_that_member`, `::an_allele_of_one_member_is_its_members_genomic_allele`,
`::an_allele_of_one_member_is_identical_to_its_exact_projection`, `::an_allele_of_one_member_is_not_another_variant`,
`::a_plain_variant_is_the_allele_making_its_sequence`,
`::a_mitochondrial_allele_of_one_member_is_identical_to_its_projection`,
`::an_allele_of_one_member_against_several_is_judged_by_its_member`,
`::the_same_members_in_another_order_are_one_spelling`, `::a_transcript_allele_is_identical_to_its_exact_projection`,
`::a_transcript_allele_is_identical_to_its_projection_in_another_order`,
`::a_minus_strand_allele_is_identical_to_its_projection`,
`::adjacent_minus_strand_members_are_the_genomic_delins_they_make`,
`::a_minus_strand_allele_is_the_plus_strand_change_it_makes`, `::intronic_members_that_meet_are_the_delins_they_make`,
`::intronic_members_that_meet_are_the_genomic_delins`,
`::an_exonic_member_meeting_an_intronic_one_is_the_delins_across_the_border`,
`::members_either_side_of_an_intron_are_not_a_delins_over_it`, `::an_identity_member_states_its_bases_beside_a_change`,
`::an_identity_member_adds_no_change`, `::an_identity_member_inside_a_delins_states_what_the_delins_does_not`,
`::an_identity_member_is_identical_to_its_projection`, `::cancelling_members_are_the_identity_of_the_bases_they_name`,
`::cancelling_members_do_not_name_the_rest_of_their_run`, `::where_cancelling_members_are_written_is_what_they_state`,
`::cancelling_members_beside_a_change_still_state_their_bases`,
`::cancelling_members_beside_a_change_are_the_identity_beside_it`,
`::whether_members_cancel_is_read_from_the_reference`, `::a_copy_number_member_compares_by_its_projection`,
`::unstated_inserted_bases_compare_by_their_genomic_form`,
`::unstated_inserted_bases_in_a_mitochondrial_allele_compare_on_the_genome`,
`::a_copy_number_member_is_not_another_count`, `::the_members_beside_a_copy_number_compare_by_the_sequence_they_make`,
`::a_member_without_a_sequence_in_another_order_is_one_spelling`,
`::an_allele_with_an_uncertain_member_compares_its_members_as_a_set`,
`::an_allele_with_an_uncertain_member_matches_the_same_members`, `::protein_alleles_compare_their_members_as_a_set`,
`::protein_alleles_in_one_letter_code_are_one_spelling`, `::protein_alleles_with_a_member_changed_differ`,
`::a_contradictory_allele_is_refused`, `::an_ambiguous_allele_is_refused_with_its_readings_where_written`,
`::a_contradictory_allele_is_refused_against_its_exact_projection`,
`::an_ambiguous_allele_is_refused_against_its_exact_projection`,
`::a_contradictory_allele_is_refused_against_itself_in_another_order`,
`::an_allele_whose_readings_are_not_listed_is_its_own_spelling`,
`::an_allele_whose_readings_are_not_listed_is_not_compared_with_another`,
`::an_allele_with_no_reading_on_the_genome_is_refused`, `::an_allele_against_a_contradictory_one_is_refused`;
`cis_phased_test::statements_about_different_bases_differ`; the bases an allele states, asserted on its reading:
`::a_cancelling_pair_states_the_bases_it_names`, `::a_cancelling_pair_beside_a_change_still_states_its_bases`,
`::where_a_cancelling_pair_is_written_is_what_it_states`, `::whether_members_cancel_is_read_from_the_reference`,
`::a_cancelling_pair_around_a_change_states_nothing`,
`::a_member_that_makes_the_reference_beside_a_change_states_its_bases`; the sequence an allele makes, compared without
building it: `::a_transcript_allele_read_on_the_genome_makes_its_projection`,
`::readings_on_different_sequences_are_not_compared`; the identifier `to_vrs` gives:
`::an_allele_split_into_other_alleles_has_another_vrs_identifier`,
`::a_one_member_allele_renders_as_its_members_allele`,
`::a_cancelling_allele_renders_as_the_reference_over_the_bases_it_names`,
`::a_block_is_only_for_an_allele_that_normalises_to_several_members`,
`::a_coding_allele_and_its_genomic_projection_share_a_vrs_identifier`,
`::a_delins_is_one_allele_whatever_it_leaves_unchanged_inside`,
`::members_that_touch_on_the_transcript_but_not_the_genome_are_two_alleles`,
`::a_minus_strand_duplication_beside_a_delins_renders_as_its_genome_reading`,
`::an_allele_rendered_as_one_allele_carries_the_allele_as_written`; `walking_two_readings_agrees_with_building_them`,
`members_apart_make_what_each_makes_alone`, `the_generated_alleles_are_mostly_read`,
`equivalence_is_transitive_over_statements_and_changes` (properties); the protein an allele predicts:
`cis_phased_test::members_in_one_codon_predict_one_residue`, `::members_in_adjacent_codons_predict_one_delins`,
`::frameshifts_that_restore_the_frame_predict_the_residues_between`,
`::statements_of_whole_codons_predict_their_residues`, `::statements_that_meet_predict_one_run_of_residues`,
`::a_statement_of_part_of_a_codon_makes_no_protein_statement`, `::single_bases_of_two_codons_make_no_protein_statement`,
`::a_change_with_a_statement_predicts_both`, `::a_statement_of_part_of_a_codon_beside_a_change_adds_nothing`,
`::a_statement_in_the_codon_a_change_alters_adds_nothing`, `::a_statement_after_a_frameshift_adds_nothing`,
`::a_statement_before_a_frameshift_is_predicted_beside_it`,
`::a_member_in_the_5_utr_beside_a_cds_change_makes_the_protein_unknown`,
`::a_member_in_the_3_utr_beside_a_cds_change_adds_nothing`,
`::a_member_past_the_stop_counts_where_translation_reads_through_it`,
`::members_only_in_the_3_utr_leave_the_protein_unchanged`,
`::a_member_changing_the_start_codon_is_an_unknown_change_from_met1`,
`::a_member_in_the_5_utr_beside_a_start_codon_change_is_an_unknown_change_from_met1`,
`::a_5_utr_insertion_whose_3_prime_spelling_passes_a_changed_first_base_is_read_with_it`,
`::a_member_writing_the_start_codon_back_states_it_unchanged`, `::a_non_aug_start_stated_unchanged_is_met1`,
`::a_selenocysteine_stated_unchanged_is_sec`, `::a_minus_strand_allele_predicts_from_its_transcript`,
`::an_intronic_change_beside_a_cds_change_makes_the_protein_unknown`,
`::an_identity_into_an_intron_states_the_whole_codons_it_covers`, `::an_uncertain_member_is_refused_and_named`,
`::a_member_whose_bases_are_not_stated_is_refused_and_named`, `::c_to_p_refuses_a_contradictory_allele`,
`::c_to_p_refuses_an_ambiguous_allele`, `::c_to_p_refuses_an_allele_on_a_cds_open_at_its_start`;
`open_cds_test::a_3_open_cds_predicts_an_allele_of_two_in_frame_changes_inside_it`,
`::a_3_open_cds_predicts_an_allele_with_a_member_in_its_last_codon`,
`::a_3_open_cds_predicts_an_allele_with_a_silent_member_in_its_last_codon`,
`::a_3_open_cds_refuses_an_allele_that_deletes_its_last_residue`,
`::a_3_open_cds_refuses_an_allele_with_a_frameshift_member_as_it_does_the_member`,
`::a_3_open_cds_predicts_an_allele_whose_frameshifts_cancel`,
`::a_3_open_cds_predicts_an_allele_whose_changes_meet_once_described`,
`::a_closed_cds_predicts_an_allele_that_deletes_its_last_residue`;
`cis_phased_test::a_silent_change_beside_a_statement_is_one_run_of_residues`,
`::statements_of_every_codon_through_the_stop_predict_the_protein_unchanged`,
`::identities_either_side_of_an_intron_state_the_codon_they_cover_together`,
`::intronic_identities_alone_make_no_protein_statement`,
`::members_leaving_no_codon_where_the_protein_changes_say_nothing`,
`::a_member_deleting_the_whole_cds_predicts_no_protein`, `::a_member_deleting_the_whole_cds_leaves_no_residues`,
`::a_member_past_the_stop_that_shifts_the_read_through_is_refused`,
`::a_frame_shifted_at_the_stop_and_restored_past_it_is_an_extension`,
`::a_member_reaching_past_the_stop_whose_change_lies_before_it_is_read_with_the_rest`,
`::a_stop_lost_with_a_copy_past_it_is_the_extension_its_delins_is`,
`::an_allele_of_one_member_predicts_what_its_member_does`; `an_allele_leaves_the_protein_its_one_delins_leaves`,
`the_generated_alleles_inside_the_codons_are_mostly_compared` (properties);
`tests/test_cis_phased.py::test_c_to_p_predicts_the_protein_the_members_make_together`,
`::test_c_to_p_writes_residues_stated_beside_a_change_as_a_protein_allele`; changes apart as members:
`cis_phased_test::changes_separated_by_an_unchanged_residue_are_separate_members`,
`::a_silent_change_beside_a_change_adds_nothing`, `::silent_changes_apart_name_their_residues_unchanged`,
`::an_allele_with_a_silent_change_apart_is_its_change_on_the_protein`,
`::a_change_ending_the_protein_holds_the_changes_after_it`,
`::a_frameshift_apart_from_an_earlier_change_is_a_member_of_its_own`,
`::a_change_apart_from_one_leaving_no_codon_says_nothing`; protein alleles read as the protein they leave:
`::protein_members_are_the_delins_they_make`, `::a_protein_allele_is_not_one_of_its_members`,
`::a_frameshift_member_leaves_residues_it_does_not_name_open_to_any`,
`::protein_alleles_split_differently_leave_one_protein`, `::a_protein_allele_stating_a_residue_is_not_its_change_alone`,
`::protein_statements_that_meet_are_one_statement`, `::protein_members_reaching_for_one_residue_are_refused`,
`::a_protein_member_after_a_frameshift_is_refused`,
`::a_prediction_split_otherwise_than_a_stated_protein_allele_is_its_protein`;
`vrs_round_trip_test::validate_refuses_a_protein_allele_changing_one_residue_two_ways`,
`::normalize_refuses_a_protein_allele_changing_one_residue_two_ways`,
`::a_protein_insertion_beside_a_change_on_its_right_has_a_reading`,
`::a_protein_insertion_beside_a_change_on_its_left_has_a_reading`, `::a_protein_change_written_twice_is_read_once`,
`::a_protein_member_naming_no_residues_does_not_hide_two_that_clash`,
`::a_protein_insertion_beside_an_identity_has_a_reading`, `::a_protein_insertion_inside_an_identity_has_no_reading`,
`::a_protein_duplication_of_a_stated_residue_has_a_reading`, `::a_protein_extension_past_a_stated_stop_has_no_reading`,
`::a_protein_extension_before_a_stated_met1_has_no_reading`,
`::a_protein_duplication_and_an_insertion_at_its_copy_have_no_reading`.

</details>

______________________________________________________________________

### Overlapping members of a cis allele need one reading

> **Members of a cis allele that reach for the same reference base are read every way the description allows. With no
> reading the allele is contradictory, a `ValidationError` naming the two members; with readings that make different
> sequences it is an [ambiguous description](#an-ambiguous-description-is-an-error-that-lists-its-readings), an
> `AmbiguousDescriptionError` that lists each one; with one it is accepted.**

Because every member is numbered against the reference, two members that reach for the same reference base describe a
chromosome that either cannot exist or cannot be told from another, and the two cases call for different answers.

**Contradictory: no reading.** `c.[7_9del;8T>G]` deletes c.8 and changes it: on that chromosome there is no c.8 to
become G. `c.[7C>T;7C>G]` puts two bases at one position of one chromosome. `c.[7_9=;8T>G]` says c.8 is both unchanged
and changed, and `c.[7_8=;7_8insA]` says c.7 and c.8 are unchanged, which includes that they are still side by side, and
puts an A between them. `c.[7_9delinsA;8T>G]` replaces three bases with one, which is not any of the three, so there is
no base left for c.8 to be, and `c.[7_9delinsTT;8_9insA]` puts an A between c.8 and c.9, a junction no base of `TT`
stands on either side of. No sequence answers any of these, so each is a `ValidationError`.

**Ambiguous: several readings.** `c.[7_8insA;7_8insG]` puts an A and a G between c.7 and c.8 but not in which order, and
`c.7_8insAG` and `c.7_8insGA` are different sequences. A duplication inserts at the junction 3' of what it copies, which
is how the specification defines it, so `c.[7_9dup;9_10insA]` is two insertions at one junction too.
`c.[7_8insA;7_8insA]` is one insertion written twice, `c.7_8insA`, or two, `c.7_8insAA`, and `c.[7_9dup;9_10insCTG]`
inserts `CTG` at c.9_10 twice over in the same way. `c.[7_9dup;8T>G]` changes a base the duplication copies: the copy is
of the reference, which normalises to `c.7_8insGGC`, or of the edited bases, `c.8delinsGGCG`. An inversion reads the
bases it covers in the same way. `c.[7_9inv;8T>A]` inverts `CTG`, read as written, to `CAG`, the substitution's A then
landing where an A already is, or inverts the changed bases `CAG` back to `CTG`, the reference; `c.[7_9inv;8T>G]` is
`CGG` or `CCG` by the same two readings. The same holds for any member that reads a stretch another member changes: a
conversion, which the specification no longer uses but weaver parses, and an insertion of a copied range (`ins5_16`),
which weaver does not yet parse. An insertion between two bases another member deletes, or replaces keeping the length,
is ambiguous too: `c.[7_9del;7_8insA]` either loses the A with the bases around its junction, `c.7_9del`, or keeps it in
their place, `c.7_9delinsA`, and `c.[7_8delinsTG;7_8insA]` is `c.7_8delinsTG` or `c.7_8delinsTAG` by the same two
readings. Each of these has answers, and weaver does not pick one: it returns them all.

**One reading: accepted.** Nearness is not the problem: `c.[7_8del;9_10del]` is two deletions meeting at a junction,
together a deletion of four bases, and `c.[2077G>A;2077_2078insTA]`, the allele the specification's BRCA1 question asks
about, changes a base and inserts beside it. Members that agree on every base they share have one reading, and the
redundancy is dropped: one edit written twice, `c.[7C>T;7C>T]` or `c.[7C>T;7delinsT]`; overlapping edits that put the
same base at each shared position, `c.[7_8delinsTG;7C>T]`, which is `c.7_8delinsTG`; overlapping deletions, which remove
each shared base once, `c.[7_9del;8_10del]`, which deletes c.7 to c.10; and identities, `c.[7_9=;8=]`, which is
`c.7_9=`. An insertion at the outer flank of a deleted or replaced stretch meets it rather than overlapping it:
`c.[7_9del;6_7insA]` puts the A where c.7_9 were, `c.7_9delinsA`, and `c.[7_8delinsTG;8_9insA]` puts it after the G,
`c.7_8delinsTGA`. Insertions at one junction whose orders make one sequence and that are not identical,
`c.[7_8insA;7_8insAA]`, have one reading too.

So each member is read as the reference interval it replaces and the bases it puts there; an insertion replaces the
empty interval at a junction between two bases, and a duplication is an insertion at the junction 3' of the bases it
copies. A substitution, a deletion, a delins that keeps the length and a positional identity are read base by base: each
reference base gets one base, or none. A delins that changes the length gives its bases no such reading and replaces its
stretch as a whole. A duplication and an inversion read the bases they cover. Identical members other than insertions
and duplications are one edit written twice, and are read once before anything else is checked. The allele is:

- contradictory when two members read base by base disagree at a base, one keeping or changing a base the other changes
  or removes; when a delins that changes the length shares a base with another member, or another member inserts inside
  it, since no base of the delins corresponds to the junction; when a member inserts inside a positional identity's
  stretch; or when an identity names a base an inversion changes; contradictory comes first when both apply;
- ambiguous when a member inserts between two bases another deletes, or replaces base by base keeping the length; when
  two members insert at one junction and their orders make different sequences, when identical insertions could be one
  written twice, or when a member changes, removes or inserts among the bases a duplication or an inversion reads;
- accepted otherwise: `c.[7_9delinsA;7_9delinsA]`, read once, is as accepted as `c.[7C>T;7C>T]`. Where a change agrees
  with an identity, the identity stays and the change is cut where it stands: `c.[7=;7_8delinsCG]` is written
  `c.[7=;8T>G]`, and `c.[8=;7_9delinsTTA]`, agreeing in the middle, `c.[7C>T;8=;9G>A]`.

A repeat replaces its [whole run](#a-repeat-resolves-to-its-whole-run). A positional identity, `c.10_12=`, is an edit
that replaces its bases with themselves: it can be applied, it takes part in this rule, and normalisation never drops a
base it names. Combinatorial variant screens use it to record that a position in a given combination was assayed and is
wild type. That record is part of the allele, beside a change as alone, so `c.[7C>T;10_12=]` is Different from `c.7C>T`
([the cis allele entry](#a-cis-allele-is-the-sequence-its-members-make)). The whole-sequence `c.=` beside a change says
no change was found and names one, a contradiction, and stays refused
([the `c.=` entry](#the-whole-transcript-unchanged-is-a-statement-not-a-change)).

A member that cannot be applied, a copy number or a position that is uncertain, still names a stretch, and is held to
this rule on its outer bounds. `g.[22C>T;20_30copy3]` changes a base inside the stretch whose copies it counts, and
`g.[(?_5)_(10_?)del;7T>A]` changes g.7, which lies inside even the bases the deletion certainly removes: both are
contradictory. An unknown outer bound, the `?` of `(?_5)`, reaches the end of the sequence on that side, as a bound for
this check only: nothing is built or read for it. An insertion of bases it does not spell out, `insN[3]` or `insN`, an
`N` being a base not spelled out, names only its junction, so `c.[7_8insN[3];8T>G]` is accepted as `c.[7_8insA;8T>G]`
is; and identical copy numbers count once, as any edit written twice is read once.

Two kinds of overlap have readings weaver does not yet list, and raise `UnsupportedOperation` rather than
`AmbiguousDescriptionError`: two inversions over overlapping stretches that each change bases the other reads,
`c.[7_9inv;8_10inv]`, where each changes c.8, and a duplication and an inversion that each read bases the other changes.
Each reader can read the reference or the bases the other leaves, which depends on the order the two are applied in;
listing them is [issue #84](https://github.com/populationgenomics/hgvs-weaver/issues/84).

One case sits on the line. `c.[7_8insA;8T>G]` inserts between c.7 and c.8 and changes c.8. Read against the reference
the insertion is at a junction and c.8 is a base, so they share nothing, and the result has one reading, the same as
`c.7_8delinsCAG`; it is accepted, the mirror image of `c.[2077G>A;2077_2078insTA]`. A reading that counts an insertion's
flanking bases as part of it, as mavehgvs does, refuses both. The specification answers that the 2077 change is written
`c.2077delinsATA` and has withdrawn an earlier note calling the allele form acceptable, so accepting it is weaver's
choice, made because the allele has one reading, and refusing it departs from no recommendation.

The rule reads the members as written. Shifting them one at a time could make an accepted allele overlap, which is why
normalisation writes [members that meet as one change](#members-of-a-cis-allele-that-meet-are-written-as-one-change).

**Example** (`NM_X.1` as [above](#a-cis-allele-is-the-sequence-its-members-make); its c.4_12 reads `AAACTGGCC`; each
reading normalised):

```text
                                c.4_12 becomes
NM_X.1:c.[7_8del;9_10del]       AAACC                          accepted, c.8_11del
NM_X.1:c.[7C>T;7_8insTA]        AAATTATGGCC                    accepted, c.7delinsTTA: the 2077 case
NM_X.1:c.[7_8insA;8T>G]         AAACAGGGCC                     accepted, c.8delinsAG
NM_X.1:c.[7_9dup;6_7insA]       AAAACTGCTGGCC                  accepted, c.6_7insACTG: the A goes before what is copied
NM_X.1:c.[7C>T;7C>T]            AAATTGGCC                      accepted, c.7C>T
NM_X.1:c.[7_8delinsTG;7C>T]     AAATGGGCC                      accepted, c.7_8delinsTG: the two agree at c.7
NM_X.1:c.[7_9del;8_10del]       AAACC                          accepted, c.8_11del: c.8 and c.9 deleted once
NM_X.1:c.[7_9del;6_7insA]       AAAAGCC                        accepted, c.7_9delinsA: the A at the deletion's flank
NM_X.1:c.[7_8delinsTG;8_9insA]  AAATGAGGCC                     accepted, c.7_8delinsTGA: the A after the G
NM_X.1:c.[7_9=;8=]              AAACTGGCC                      accepted, c.7_9=
NM_X.1:c.[7=;7_8delinsCG]       AAACGGGCC                      accepted, c.[7=;8T>G]: the identity stays
NM_X.1:c.[8=;7_9delinsTTA]      AAATTAGCC                      accepted, c.[7C>T;8=;9G>A]: the delins cut at c.8
NM_X.1:c.[7_9delinsA;7_9delinsA] AAAAGCC                       accepted, c.7_9delinsA: one edit written twice
NM_X.1:c.[7_8insA;7_8insAA]     AAACAAATGGCC                   accepted, c.7_8insAAA

NM_X.1:c.[7C>T;10_12=]          AAATTGGCC                      accepted, left as written; Different from c.7C>T

NM_X.1:c.[7C>T;7C>G]                                           contradictory: two bases at c.7
NM_X.1:c.[7_9del;8T>G]                                         contradictory: no c.8 to change
NM_X.1:c.[7_8delinsTG;8del]                                    contradictory: G at c.8, and no c.8
NM_X.1:c.[7_9=;8T>G]                                           contradictory: c.8 unchanged and changed
NM_X.1:c.[7_8=;7_8insA]                                        contradictory: c.7 and c.8 unchanged, and parted
NM_X.1:c.[7_9inv;8=]                                           contradictory: the inversion makes c.8 an A
NM_X.1:c.[7_9delinsA;8T>G]                                     contradictory: the delins changes the length over c.8
NM_X.1:c.[7_9delinsTT;8_9insA]                                 contradictory: an insertion inside such a delins
NC_X.1:g.[22C>T;20_30copy3]                                    contradictory: g.22 is inside the counted stretch

NM_X.1:c.[7_8insA;7_8insG]      AAACAGTGGCC | AAACGATGGCC      ambiguous: c.7_8insAG | c.7_8insGA
NM_X.1:c.[7_8insA;7_8insA]      AAACATGGCC | AAACAATGGCC       ambiguous: c.7_8insA | c.7_8insAA
NM_X.1:c.[7_8insA;7_8insA;7_8insA]                             ambiguous: c.7_8insA | c.7_8insAA | c.7_8insAAA
NM_X.1:c.[7_9dup;8T>G]          AAACGGCTGGCC | AAACGGCGGGCC    ambiguous: c.7_8insGGC (a copy of the reference)
                                                                        | c.8delinsGGCG (a copy of the edited bases)
NM_X.1:c.[7_9dup;9_10insA]      AAACTGACTGGCC | AAACTGCTGAGCC  ambiguous: c.6_9dup | c.9_10insCTGA
NM_X.1:c.[7_9dup;9_10insCTG]    AAACTGCTGGCC                   ambiguous: c.7_9dup, one copy written twice
                                | AAACTGCTGCTGGCC                         | c.9_10insCTGCTG, two copies
NM_X.1:c.[7_9inv;8T>A]          AAACAGGCC | AAACTGGCC          ambiguous: c.8T>A (the reference inverted)
                                                                        | c.7_9= (the changed bases inverted)
NM_X.1:c.[7_9inv;8T>G]          AAACGGGCC | AAACCGGCC          ambiguous: c.8T>G | c.8T>C
NM_X.1:c.[7_9del;7_8insA]       AAAGCC | AAAAGCC               ambiguous: c.7_9del | c.7_9delinsA
NM_X.1:c.[7_8delinsTG;7_8insA]  AAATGGGCC | AAATAGGGCC         ambiguous: c.7_8delinsTG | c.7_8delinsTAG

NM_X.1:c.[7_9inv;8_10inv]                                      UnsupportedOperation: readings not yet listed (#84)
```

- **Agrees:** mavehgvs 0.8.1 refuses every case found contradictory or ambiguous above that was checked against it
  (`c.[7C>T;7C>G]`, `c.[7_9del;8T>G]`, `c.[7_8delinsTG;8del]`, `c.[7_9delinsA;8T>G]`, `c.[7_8insA;7_8insG]`,
  `c.[7_9dup;8T>G]`, `c.[7_9dup;9_10insA]`, `c.[7_9del;7_8insA]`, `c.[7_8delinsTG;7_8insA]`, with "multi-variant has
  overlapping changes" or "multiple changes at same position") and accepts `c.[7_8del;9_10del]`. The other rows: not
  checked; it does not parse `inv`.
- **Differs:** mavehgvs counts an insertion's flanking positions as part of it and refuses any overlap, so it also
  refuses the accepted `c.[7C>T;7_8insTA]`, `c.[7_8insA;8T>G]`, `c.[7_9dup;6_7insA]`, `c.[7_9del;8_10del]`,
  `c.[7_9del;6_7insA]` and `c.[7_8delinsTG;8_9insA]`, and `c.[2077G>A;2077_2078insTA]`, for which the specification
  recommends `c.2077delinsATA`; it refuses any `=` among the members. `bcftools consensus`, applying records rather than
  an allele, does not refuse: it applies the first of two overlapping records and skips the second with "The site …
  overlaps with another variant, skipping…"
  ([consensus.c](https://github.com/samtools/bcftools/blob/develop/consensus.c)).
- **Others:** biocommons 1.5.7 does not parse cis alleles; VariantValidator and ClinVar not checked.
- **Spec (differs):** on a positional identity in cis. The
  [alleles](https://hgvs-nomenclature.org/stable/recommendations/DNA/alleles/) page, in a note on descriptions of
  variants in trans, calls `LRG_199t1:c.[2376G>C;3103=];[2376=;3103del]` "not correct", and in a separate note on the
  `NM_004006.2` example says "the indication "not changed" is used only when one variant was identified". Both are about
  trans descriptions, and the page's own grammar admits a positional `=` inside an allele; weaver reads them as
  discouraging `=` beside a change and accepts it in cis, for the screens that record a wild-type position. The page
  does not address members that overlap;
  [duplication](https://hgvs-nomenclature.org/stable/recommendations/DNA/duplication/): "a copy of one or more
  nucleotides is inserted directly 3' of the original copy";
  [deletion-insertion](https://hgvs-nomenclature.org/stable/recommendations/DNA/delins/) answers the 2077 question with
  `c.2077delinsATA` and says "The previous format "con" is no longer used".

<details>
<summary><strong>Tests asserting this choice (67)</strong></summary>

`cis_phased_test::members_meeting_at_a_junction_are_accepted`, `::an_insertion_beside_a_changed_base_is_accepted`,
`::an_insertion_before_a_changed_base_is_accepted`, `::an_insertion_before_what_a_duplication_copies_is_accepted`,
`::members_that_agree_on_a_base_are_one_change`, `::overlapping_deletions_delete_each_base_once`,
`::an_insertion_inside_a_same_length_delins_is_ambiguous`, `::an_insertion_inside_a_deletion_is_ambiguous`,
`::an_insertion_at_the_flank_of_a_deletion_is_accepted`, `::an_insertion_at_the_flank_of_a_delins_is_accepted`,
`::an_identity_beside_an_agreeing_change_stays`, `::a_change_agreeing_with_an_identity_inside_it_is_accepted`,
`::a_change_agreeing_with_an_identity_makes_what_the_change_makes`, `::an_edit_written_twice_is_one_edit`,
`::a_substitution_and_its_delins_spelling_are_one_edit`, `::a_length_changing_delins_written_twice_is_one_edit`,
`::insertions_whose_orders_make_one_sequence_are_accepted`, `::two_changes_to_one_base_are_contradictory`,
`::a_change_inside_a_deletion_is_contradictory`, `::a_deletion_inside_a_same_length_delins_is_contradictory`,
`::a_change_under_an_identity_is_contradictory`, `::an_insertion_inside_an_identity_is_contradictory`,
`::a_delins_that_changes_the_length_under_another_member_is_contradictory`,
`::an_insertion_inside_a_delins_that_changes_the_length_is_contradictory`,
`::a_member_without_a_sequence_is_held_to_its_outer_bounds`, `::an_unknown_outer_bound_reaches_the_end_of_the_sequence`,
`::a_member_without_a_sequence_apart_from_the_rest_is_carried_unapplied`,
`::an_insertion_of_unstated_bases_is_held_to_its_junction`, `::an_unknown_base_is_not_applied`,
`::two_insertions_at_one_junction_are_ambiguous`, `::identical_insertions_at_one_junction_are_ambiguous`,
`::an_insertion_of_what_a_duplication_copies_where_it_inserts_is_ambiguous`,
`::a_change_to_what_a_duplication_copies_is_ambiguous`, `::a_change_to_what_an_inversion_reads_is_ambiguous`,
`::a_change_to_what_an_inversion_reads_lists_both_inversions`, `::an_identity_inside_an_inversion_is_contradictory`,
`::inversions_that_change_nothing_may_overlap`, `::an_insertion_where_a_duplication_inserts_is_ambiguous`,
`::the_error_names_both_members`, `::validate_refuses_a_contradictory_allele_rather_than_answering_false`,
`::validate_refuses_bases_stated_at_an_uncertain_position_in_an_allele`,
`::many_changes_beside_one_deletion_are_searched_for_statements`,
`::too_many_orders_to_list_is_refused_rather_than_overflowing`, `::a_duplication_of_an_exons_last_base_is_read`,
`::a_minus_strand_allele_is_read_on_its_transcript`, `::an_allele_with_an_intronic_member_is_read_on_the_genome`,
`::an_intronic_member_changes_no_other_members_reading_on_the_minus_strand`,
`::an_rna_allele_is_read_as_its_coding_spelling`, `::the_readings_of_an_rna_allele_are_written_in_rna`,
`::a_protein_allele_is_not_read_into_a_sequence`, `::identical_insertions_of_unstated_bases_are_refused_as_unlisted`,
`::an_uncertain_duplication_reaches_the_junction_its_copy_may_go_to`,
`::a_copy_number_reaches_the_junctions_its_copies_go_to`,
`::a_contradiction_is_reported_before_unlisted_readings_in_any_order`,
`::unstated_bases_inserted_inside_an_identity_are_contradictory`, `::an_identity_inside_a_copy_number_is_accepted`,
`::members_combined_in_too_many_ways_to_search_are_refused`,
`::an_insertion_on_an_exon_junction_read_on_the_genome_fails_its_member`,
`::a_reading_that_changes_an_identity_is_no_reading`, `::an_identity_over_the_edge_of_a_copy_number_is_accepted`,
`::identical_copy_numbers_count_once`, `::overlapping_inversions_that_change_each_others_bases_are_not_yet_listed`,
`::a_duplication_and_an_inversion_reading_each_others_changes_are_not_yet_listed`;
`::a_change_agreeing_with_an_identity_inside_it_is_cut_there`, which `normalize` writes;
`tests/test_cis_phased.py::test_validate_raises_on_a_contradictory_allele`; `member_order_does_not_change_the_reading`
(property).

</details>

______________________________________________________________________

### An ambiguous description is an error that lists its readings

> **Where a description has several readings, weaver does not pick one. It raises `AmbiguousDescriptionError` in Python,
> `HgvsError::Ambiguous` in Rust, distinct from a `ValidationError`, which carries every reading as an unambiguous
> description, so a caller can test for ambiguity, catch it and choose.**

weaver gives an answer or an error, never a guess ([`PRODUCT.md`](../PRODUCT.md)). A contradictory description has no
answer, and the error says so. An ambiguous one has several, and choosing among them is the guess the principle rules
out; refusing it with a plain error would throw away what is known, that the change is one of a short list. So the error
is the list. A caller that knows which reading was meant, from the assay or the source, takes it; one that does not
reports the ambiguity rather than a sequence nobody wrote.

The readings come from [cis alleles whose members overlap](#overlapping-members-of-a-cis-allele-need-one-reading): an
insertion inside a deleted or replaced stretch, two insertions at one junction, identical insertions, a change to what a
duplication copies or an inversion reads. They also come from
[cancelling members](#members-of-a-cis-allele-that-meet-are-written-as-one-change) that can be paired more than one way:
the readings then make one sequence, and state different bases. A `c.` range that crosses an exon junction is not one of
them: it is [the genomic range](#a-range-across-an-exon-junction-is-the-genomic-range), intron included, as the
specification numbers it. A `CisPhasedBlock` whose members' positions make different sequences is another source,
[read back](#members-of-a-cis-allele-that-meet-are-written-as-one-change) by `from_vrs`.

Each reading is written as `normalize` writes an allele. Where that rule cannot write a reading, as where it would merge
members across an exon junction, the reading is written as the changes it makes, cut where a statement stands and not
shifted, so the error still lists it.

VRS meets the same cases from the other side. A `CisPhasedBlock`'s members are unordered (VRS 2.0.1 marks `members`
`ordered: false`, though its description calls the block "an ordered set"), so `c.[7_8insA;7_8insG]` and
`c.[7_8insG;7_8insA]` would make one block, which silently conflates what HGVS leaves ambiguous. `to_vrs` therefore
refuses an ambiguous allele before a block is built, and `from_vrs`, reading two members that insert at one interbase
point, returns the ambiguity with both orders as its readings, where the orders make different sequences, and with one
copy and two as its readings where the two members are identical. VRS states a duplication's inserted bases against the
reference, so which bases are copied does not arise inside VRS; only its overlap with another member does.

**Example** (`NM_X.1` as [above](#a-cis-allele-is-the-sequence-its-members-make)):

| Input                                |     | Output                                                                                         |
| :----------------------------------- | :-: | :--------------------------------------------------------------------------------------------- |
| `NM_X.1:c.[7_8insA;7_8insG]`         | `→` | `AmbiguousDescriptionError`: `NM_X.1:c.7_8insAG` \| `NM_X.1:c.7_8insGA`                        |
| `NM_X.1:c.[7_9dup;8T>G]`             | `→` | `AmbiguousDescriptionError`: `NM_X.1:c.7_8insGGC` \| `NM_X.1:c.8delinsGGCG`                    |
| `NM_X.1:c.[3_4insA;5del;6_7insA]`    | `→` | `AmbiguousDescriptionError`: `NM_X.1:c.[3_5=;6dup]` \| `NM_X.1:c.[4dup;5_7=]`                  |
| `NM_X.1:c.[7_8insA;7_8insA;7_8insA]` | `→` | `AmbiguousDescriptionError`: `NM_X.1:c.7_8insA` \| `NM_X.1:c.7_8insAA` \| `NM_X.1:c.7_8insAAA` |
| `NM_X.1:c.[7C>T;7C>G]`               | `→` | `ValidationError`: contradictory, no reading                                                   |

- **Others:** mavehgvs 0.8.1 refuses `c.[7_8insA;7_8insG]` and `c.[7_9dup;8T>G]` as overlapping changes and gives no
  readings; other tools not checked.
- **Spec (silent):** HGVS does not say what a tool does with a description it cannot read one way.

<details>
<summary><strong>Tests asserting this choice (17)</strong></summary>

`cis_phased_test::the_ambiguity_lists_every_reading`, `::an_ambiguity_is_not_a_validation_error`,
`::an_ambiguity_carries_its_readings`, `::each_reading_of_an_ambiguity_has_one_reading`,
`::three_identical_insertions_are_one_two_or_three`,
`::identical_insertions_at_two_junctions_list_their_readings_rather_than_too_many`,
`::a_reading_is_written_on_each_side_of_a_statement`,
`::every_written_reading_has_one_reading_where_changes_shift_into_each_other`,
`::a_member_without_a_sequence_is_in_every_reading`, `::statements_either_side_of_an_insertion_are_written_apart`,
`::to_vrs_refuses_an_ambiguous_allele`, `::an_ambiguity_across_an_exon_junction_lists_its_readings`,
`::an_ambiguity_the_rule_cannot_write_still_lists_its_readings`;
`tests/test_cis_phased.py::test_an_ambiguity_is_an_ambiguous_description_error_with_its_readings`;
`vrs_round_trip_test::a_block_inserting_twice_at_one_point_reads_back_as_ambiguous`,
`::a_block_of_two_identical_insertions_reads_back_as_ambiguous`,
`::a_block_of_two_identical_insertions_after_a_base_reads_back_as_ambiguous`.

</details>

## Alleles, SPDI and VRS

Weaver converts between HGVS descriptions, SPDI, and GA4GH VRS 2.0.1 through a shared canonical allele representation.

### The canonical allele is fully justified

> **A change is trimmed to what it alters and then widened over the whole region in which it could equally be written,
> so every spelling of one change is one allele with one identifier.**

`to_spdi_unambiguous` renders it. The plain `to_spdi` renders the 3'-normalised change instead, with an insertion placed
at its second flank as SPDI counts.

A change in a cis allele beside a positional identity is the exception: it is justified only as far as the identities
either side of it ([members that meet](#members-of-a-cis-allele-that-meet-are-written-as-one-change)), so its Allele in
the block, and the block's identifier, can differ from what ga4gh.vrs makes of the same members.

**Example** (on `TTCAGCAGTT`, SPDI `sequence:position:deleted:inserted`; and on `ACGT` repeated):

| Input                                      |     | Output                 | Note                                  |
| :----------------------------------------- | :-: | :--------------------- | :------------------------------------ |
| `X:g.3_5del  and  X:g.6_8del`              | `→` | `X:2:CAGCAG:CAG`       | one allele: the run, one unit shorter |
| `X:g.3_5dup  and  X:g.5_6insCAG`           | `→` | `X:2:CAGCAG:CAGCAGCAG` | one allele                            |
| `X:g.2_3insGG`                             | `→` | `X:2::GG`              | nothing to widen over                 |
| `X:g.4_5delAGinsAT`                        | `→` | `X:4:G:T`              | trimmed to the base that changes      |
| `plain to_spdi NC_TEST.1:g.1012_1013insCC` | `→` | `NC_TEST.1:1012::CC`   | 3'-normalised, at the second flank    |
| `plain to_spdi NC_TEST.1:g.1013A>G`        | `→` | `NC_TEST.1:1012:A:G`   |                                       |

- **Agrees:** VRS and VOCA; this is what they call fully justified.
- **Spec (agrees):** VRS 2.0.1 "Normalization" (fully justified alleles); refget/SPDI interbase coordinates.

<details>
<summary><strong>Tests asserting this choice (6)</strong></summary>

`src/allele.rs::deletion_anywhere_in_a_run_is_the_same_allele`,
`::duplication_and_insertion_of_the_unit_are_the_same_allele`,
`::literal_insertion_stays_literal_and_substitution_is_trimmed` (read from the 0-based ranges they assert);
`transcript_coordinates_test::plain_spdi_places_an_insertion_at_its_second_flank`;
`ambiguous_range_is_sound_and_complete` and `vrs_and_spdi_round_trip` (properties).

</details>

______________________________________________________________________

### A protein allele sees the stop, and a lost stop has none

> **A protein is read with its stop after the last residue, whether or not the provider serves it: by a `p.`
> description, by the allele it makes, and by an SPDI or VRS Allele read back. A change that keeps the stop, or makes
> one, has an allele ending at the last residue, and one that leaves the protein as it was is no change, written
> `p.Ter7=`. A change that removes the stop and writes none has no allele, and is an error, whichever way it is read. In
> equivalence, a lost stop reads on: the residues it writes, then more in unknown number, at least one of them where it
> writes none past the reference's own.**

A protein sequence usually ends at its last residue, and the stop is the position after it: `MKLAYR`, with `Ter7`. Read
on the residues alone, an edit at that position touched nothing, so `p.Ter7del` was the empty allele, `p.Ter7Gln` the
allele of `p.Arg6_Ter7insGln`, a delins that writes the `Ter` it replaces, as a prediction does, was refused for a
residue the record does not hold, and a provider serving `MKLAYR*` gave the same descriptions other alleles and the same
SPDI other changes. Reading the stop in its place, as equivalence already did, gives each the change it describes and
makes the two servings one: `NP:6::Q` reads back as the same description on either, where on the residues alone it was a
delins of Arg6 on one and an insertion before the stop on the other.

Residues added between the last residue and a stop that is kept extend the protein at its C-terminal end, and the
specification is explicit that such an insertion is an extension: so `NP:6::Q` reads back as `p.Ter7GlnextTer1`, Gln
where the stop was and the stop one residue on, and `p.Ter7GlnextTer1` has the allele `NP:6::Q` in turn, as
`p.Arg6_Ter7insGln` and `p.Arg6_Ter7delinsArgGlnTer` do. An extension names only the residue that takes the stop's
place, so one adding more than one residue, `NP:6::QG`, reads back as `p.Ter7GlnextTer2`, which has no allele of its
own: the reading says what the specification writes, and the residues after the first are not in it. ClinVar writes the
same change as an insertion, `NP_112205.2:p.Ala453_Ter454insGluAla`, among 170 such descriptions in its HGVS file;
equivalence reads both spellings as the protein they leave, and grades them the same protein.

A copy of the last residues extends the protein the same way, and the specification says so of duplications too: so
`NP:6::R` on a protein ending in Arg reads back as `p.Ter7ArgextTer1`, not `p.Arg6dup`, and a copy of the last two as an
extension by two. A duplication anywhere else is still a duplication.

A stop deleted, or replaced by residues with no stop after them, lets translation run on into the 3'UTR, which HGVS
writes as an extension, `p.Ter7GlnextTer?`. How far it runs is in the transcript, not the protein, so no allele on the
protein holds it: an allele ending at the last residue would claim the protein ends there, and one that deletes the stop
character would be read by every other tool as that same, unchanged protein. That is the refusal a frameshift and an
extension already get, for the same reason. The other route, refusing every allele that touches the stop, would also
refuse `p.Arg6_Ter7insGln` and `p.Arg6_Ter7delinsArgGlnTer`, whose allele is known.

A change whose new stop leaves every residue as it was, `p.Arg6_Ter7dup` (`R*R*`, ended at the first stop),
`p.Arg6_Ter7insTer` or `p.Ter7dup`, is no change, and its allele is the empty one at the stop, so that one protein has
one SPDI and one VRS Allele, a literal of no residues at the stop; it reads back as `p.Ter7=`, the stop unchanged, whose
allele it is too. An identity written over residues keeps them, `p.Arg6_Ter7=` stating Arg6, as `p.Arg6=` does.

The allele cannot carry everything the description says. SPDI and VRS place an allele on the residues, and the stop is
not one of them, so the empty allele at the stop is one value for every description that leaves the protein as it was
there. Equivalence keeps them apart, because it compares what a description states as well as the protein it leaves
([judged by allele and by the protein left behind](#judged-by-allele-and-by-the-protein-left-behind)):
`p.Arg6_Ter7insTer` names the two residues it is inserted between, `p.Ter7=` the stop alone, and the two are Different.
So `p.Arg6_Ter7insTer` read back from its SPDI is `p.Ter7=`, the same allele, but not a description equivalence holds
the same; a round trip through SPDI or VRS keeps the allele, not the statement.

In equivalence a lost stop leaves a protein of unknown length, matched by any that begins with it. With no residue of
its own past the reference's, `p.Ter7del` would then begin as the reference does and could be read as no change at all,
which a description of a change never means; it is read as `p.Ter7XaaextTer?`, the stop replaced by a residue it does
not name. A coding change that loses the stop has its allele, read from the 3'UTR it translates
([protein alleles](#protein-alleles-come-from-the-coding-change)).

**Example** (`NP_X.1` is `MKLAYR`; `NP_S.1` is `MKLAYR*`; on the test proteins, `MKLAAAYRQ` with and without its stop):

| Input                                       |      | Output                                    | Note                                            |
| :------------------------------------------ | :--: | :---------------------------------------- | :---------------------------------------------- |
| `NP_X.1:p.Ter7del`                          | `→`  | `UnsupportedOperation`: it loses the stop |                                                 |
| `NP_X.1:p.Ter7Gln`                          | `→`  | `UnsupportedOperation`: it loses the stop |                                                 |
| `NP_X.1:p.Arg6_Ter7insGln`                  | `→`  | `NP_X.1:6::Q`                             |                                                 |
| `NP_X.1:p.Arg6_Ter7delinsArgGlnTer`         | `→`  | `NP_X.1:6::Q`                             | the same allele                                 |
| `NP_X.1:p.Arg6_Ter7dup`                     | `→`  | `NP_X.1:6::`                              | no change, as `p.Ter7dup` and `p.Ter7=`         |
| `from_spdi` `NP_X.1:6::Q`                   | `→`  | `NP_X.1:p.Ter7GlnextTer1`, as on NP_S.1   |                                                 |
| `NP_X.1:p.Ter7GlnextTer1`                   | `→`  | `NP_X.1:6::Q`                             |                                                 |
| `from_spdi` `NP_X.1:6::R`                   | `→`  | `NP_X.1:p.Ter7ArgextTer1`                 | a copy of Arg6, at the C-terminal end           |
| `from_spdi` `NP_X.1:6::*`                   | `→`  | `NP_X.1:p.Ter7=`                          |                                                 |
| `from_spdi` `NP_S.1:6:*:*G`                 | `→`  | `NP_S.1:p.Ter7=`                          | a residue after the stop is none of the protein |
| `from_spdi` `NP_S.1:7::G`                   | `→`  | `ValidationError`: past the stop          |                                                 |
| `from_spdi` `NP_S.1:6:*:G`                  | `→`  | `UnsupportedOperation`: it loses the stop |                                                 |
| `from_vrs(to_vrs NP_X.1:p.Arg6_Ter7insTer)` | `→`  | `NP_X.1:p.Ter7=`                          | the allele, not the statement                   |
| `NP_X.1:p.[Arg6Gln;Ter7del]`                | *vs* | `NP_X.1:p.Arg6Gln`                        | Different: the stop is lost                     |
| `NM_X.1:c.[17_18delinsAG;19T>C]`            | *vs* | `NP_X.1:p.[Arg6Gln;Ter7Gln]`              | Analogous: Ter7 is read at the stop             |
| `NP_X.1:p.Arg6_Ter7insGln`                  | *vs* | `NP_X.1:p.Ter7GlnextTer1`                 | Analogous: both leave MKLAYRQ                   |

- **Differs:** ClinVar writes residues added before the stop as an insertion, `_Ter#ins`
  (`NP_112205.2:p.Ala453_Ter454insGluAla`, among 170 such descriptions); equivalence grades it the same protein as the
  extension.
- **Others:** not checked.
- **Spec (agrees; silent on alleles):**
  [extension](https://hgvs-nomenclature.org/stable/recommendations/protein/extension/): a change of the stop codon that
  adds residues is an extension, of unknown length when no new stop is found, `p.Ter327ArgextTer?`;
  [insertion](https://hgvs-nomenclature.org/stable/recommendations/protein/insertion/): "insertions extending the
  full-length amino acid sequence at the C-terminal end with one or more amino acids are described as an Extension";
  [duplication](https://hgvs-nomenclature.org/stable/recommendations/protein/duplication/): "duplications extending the
  amino acid sequence at the C-terminal end with one or more amino acids are described as an Extension". VRS 2.0.1
  places an allele on the protein sequence and says nothing of a stop it does not carry.

<details>
<summary><strong>Tests asserting this choice (39)</strong></summary>

`protein_allele_test::a_deleted_stop_has_no_allele`, `::a_deleted_stop_served_has_no_allele`,
`::a_stop_made_a_residue_has_no_allele`, `::a_stop_made_a_residue_served_has_no_allele`,
`::a_stop_deleted_with_the_residue_before_it_has_no_allele`,
`::a_stop_deleted_with_the_residue_before_it_served_has_no_allele`, `::a_duplication_across_the_stop_is_no_change`,
`::a_duplication_across_the_stop_served_is_no_change`, `::a_repeat_across_the_stop_is_no_change`,
`::an_insertion_after_the_last_residue_is_an_extension`, `::an_insertion_after_the_last_residue_served_is_an_extension`,
`::a_stop_replaced_by_residues_and_a_stop_is_an_extension`,
`::two_residues_inserted_after_the_last_residue_are_an_extension_by_two`,
`::an_extension_by_one_named_residue_is_its_insertion`, `::an_extension_by_one_named_residue_served_is_its_insertion`,
`::an_extension_by_one_residue_reads_back_from_vrs_as_itself`, `::a_duplicated_last_residue_is_an_extension`,
`::a_duplicated_last_residue_served_is_an_extension`, `::the_last_two_residues_duplicated_are_an_extension_by_two`,
`::an_extension_repeating_the_last_residue_reads_back_from_vrs_as_itself`,
`::a_duplicated_last_residue_reads_back_from_vrs_as_the_extension`,
`::a_stop_inserted_after_the_last_residue_is_the_stop_unchanged`, `::a_residue_after_the_stop_is_the_stop_unchanged`,
`::no_change_at_the_stop_is_the_stop_unchanged`, `::an_allele_deleting_the_stop_is_refused`,
`::an_allele_replacing_the_stop_with_a_residue_is_refused`,
`::an_allele_deleting_the_stop_and_the_residue_before_it_is_refused`, `::an_allele_past_the_stop_is_refused`,
`::the_stop_unchanged_reads_back_from_vrs`, `::a_duplicated_stop_reads_back_from_vrs_as_the_stop_unchanged`,
`::a_duplication_across_the_stop_reads_back_from_vrs_as_the_stop_unchanged`,
`::a_stop_inserted_before_the_stop_reads_back_from_vrs_as_the_stop_unchanged`,
`::a_stop_replaced_by_itself_reads_back_from_vrs_as_the_stop_unchanged`,
`::two_copies_of_the_stop_read_back_from_vrs_as_the_stop_unchanged`,
`::a_cis_allele_with_the_stop_unchanged_reads_back_from_vrs`;
`one_spelling_test::an_spdi_insertion_after_the_last_residue_reads_as_an_extension`;
`equivalence_test::a_deleted_stop_beside_a_change_is_not_the_change_alone`,
`::an_extension_naming_no_residue_beside_a_change_is_not_the_change_alone`,
`::a_coding_allele_that_loses_the_stop_is_a_protein_allele_changing_it`.

</details>

______________________________________________________________________

### A transcript description's allele is on the genome

> **The canonical allele, SPDI and VRS Allele of a `c.`, `n.` or `r.` description are those of its projection onto the
> genome the transcript is placed on, not a location on the transcript's own sequence.**

One change written on the genome and on each transcript over it then has one allele and one VRS identifier, which is
what equivalence compares and what a search across coordinate systems looks up. An intronic change has no transcript
base to be located on, and on the genome it has one like any other. The HGVS text as given is kept as the Allele's
expression, with its own syntax, `hgvs.c`. The cost is that the identifier depends on the placement the provider serves:
the same `c.` description placed on GRCh37 has another.

**Example** (`NM_PLUS0.1` is `NC_TEST.1` from g.1001 on, on the plus strand):

```text
NM_PLUS0.1:c.12_13insACGT  →  VRS  the same id as NC_TEST.1:g.1012_1013insACGT, on NC_TEST.1's refget accession
                                   expression "hgvs.c" "NM_PLUS0.1:c.12_13insACGT"
```

- **Differs:** the GA4GH `vrs-python` translator (read from `ga4gh/vrs/utils/hgvs_tools.py` on its `main` branch) makes
  the Allele of a `c.` description on the transcript's own sequence, projecting it to `n.` coordinates, and refuses an
  intronic one. biocommons, VariantValidator and ClinVar: not applicable.
- **Spec (silent):** VRS 2.0.1 locates an Allele on any sequence with a refget accession; it does not say which sequence
  a transcript description should use.

<details>
<summary><strong>Tests asserting this choice (2)</strong></summary>

`transcript_coordinates_test::canonical_alleles_make_spdi_vrs_and_equivalence_one_value`;
`vrs_length_test::transcript_and_mitochondrial_insertions_are_projected_to_genomic`.

</details>

______________________________________________________________________

### Refget accessions are computed over the normalised sequence

> **Letters uppercased, everything else dropped, as the refget specification defines.**

A sequence's accession is the one a `Refget` lookup knows, and otherwise is computed from the whole sequence. `from_vrs`
uses a sequence name passed to it as given; with none, it needs a `Refget` lookup to find the sequence a location names.
Either way, `from_vrs` refuses a location whose digest is not the named sequence's accession, so a wrong name is an
error rather than a description on another sequence.

**Example:**

| Input     |     | Output                                | Note                            |
| :-------- | :-: | :------------------------------------ | :------------------------------ |
| `ACGT`    | `→` | `SQ.aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2` | the specification's own example |
| `acgt`    | `→` | the same                              |                                 |
| `AC⏎G T⏎` | `→` | the same                              |                                 |

- **Spec (agrees):** [refget](https://samtools.github.io/hts-specs/refget.html), "Sequence Normalization" and the
  `ga4gh` identifier.

<details>
<summary><strong>Tests asserting this choice (4)</strong></summary>

`src/vrs.rs::refget_accession_is_over_the_normalised_sequence`, `::digest_and_identifier_match_the_spec_example`;
`tests/test_digest_table.py::test_digest_follows_the_refget_normalisation_rule`;
`vrs_round_trip_test::the_sequence_is_named_by_the_caller_or_looked_up_and_always_checked`.

</details>

______________________________________________________________________

### Uncertain breakpoints become Range bounds

> **A deletion with uncertain breakpoints renders as an Allele with Range bounds and an empty state, unnormalised; a
> duplication with uncertain breakpoints has no Allele, since its bases are unknown, and renders as a CopyNumberChange
> gain.**

An unknown bound prints as `?`; a parenthesised exact position is exact.

**Example:**

| Input                          |     | Output                                               | Note                                                                                        |
| :----------------------------- | :-: | :--------------------------------------------------- | :------------------------------------------------------------------------------------------ |
| `NC_TEST.1:g.(?_5)_(10_?)del`  | `→` | `Allele`                                             | "start":[null,4] "end":[10,null] "state":{"type":"LiteralSequenceExpression","sequence":""} |
| `NC_TEST.1:g.(3_5)_(10_12)del` | `→` | `Allele`                                             | start [2,4], end [10,12]                                                                    |
| `NC_TEST.1:g.(5)_(12)del`      | `→` | the same Allele as `g.5_12del`: exact, so normalised |                                                                                             |
| `NC_TEST.1:g.(3_5)_(10_12)dup` | `→` | `CopyNumberChange`                                   | "copyChange":"gain" start [2,4], end [10,12]                                                |
| `NC_TEST.1:g.(3_5)_(10_12)inv` | `→` | `UnsupportedOperation`                               |                                                                                             |

- **Spec (agrees):** [uncertain positions](https://hgvs-nomenclature.org/stable/recommendations/uncertain/):
  `(A_B)_(C_D)` "where `B_C` describes the minimal extent and `A_D` the maximal", `?` for unknown; VRS 2.0.1 `Range` and
  `CopyNumberChange`.

<details>
<summary><strong>Tests asserting this choice (7)</strong></summary>

`vrs_range_test::uncertain_breakpoints_become_ranges`,
`::an_imprecise_deletion_has_an_empty_literal_state_and_json_ranges`, `::only_deletions_may_have_uncertain_breakpoints`,
`::unknown_bounds_round_trip_as_question_marks`;
`vrs_copy_change_test::an_imprecise_duplication_is_a_gain_over_range_bounds`,
`::to_vrs_variation_gives_a_change_for_an_imprecise_dup_only`; `spec_summary_test::test_uncertain_intervals`.

</details>

______________________________________________________________________

### copyChange is a label

> **VRS 2.0.1 defines `copyChange` as a string enum; weaver writes labels, and reads labels, bare EFO CURIEs and the
> 2.0.0 `MappableConcept` form.**

The specification's published `CopyNumberChange` example digest only reproduces when `copyChange` is digested as the
pre-release string `EFO:0030071`; both digests are pinned in tests so the machinery is anchored to a published value
while output follows the current schema. EFO's high-level loss is `EFO:0020073`, not in the `00300xx` block.

**Example:**

```text
NC_TEST.1:g.(3_5)_(10_12)dup   →  "copyChange":"gain"

read back:
  "gain"  "low-level gain"  "EFO:0030070"
  {"primaryCoding":{"code":"EFO:0030070","system":"https://www.ebi.ac.uk/efo/"}}   →  NC_TEST.1:g.(3_5)_(10_12)dup
  "loss"  "complete genomic loss"  "EFO:0030067"  "EFO:0020073"                     →  NC_TEST.1:g.(3_5)_(10_12)del
  "regional base ploidy"  "amplification"                                          →  UnsupportedOperation
```

- **Agrees:** VRS 2.0.1; 2.0.0 used EFO codes in a `MappableConcept`.
- **Spec (agrees):** VRS 2.0.1 `vrs-source.yaml`, `CopyNumberChange.properties.copyChange.enum`.

<details>
<summary><strong>Tests asserting this choice (3)</strong></summary>

`src/vrs.rs::copy_number_change_digests_the_label_over_the_location`,
`::copy_change_terms_are_read_by_label_or_efo_code`;
`vrs_copy_change_test::the_whole_gain_family_is_a_dup_and_the_loss_family_a_del`.

</details>

______________________________________________________________________

### CisPhasedBlock members are sorted before digesting

> **The identifier does not depend on the order the members are written; the `members` array is in order of position
> along the genome, where `to_vrs` merges the members.**

Each member Allele carries as its expression the `g.` change it renders, `NC_X.1:g.22C>T` for the `c.7C>T` of
`NM_X.1:c.[7C>T;13T>G]`; the block carries the allele as written.

The schema's `minItems: 2` is relaxed to one when a block is read, a departure from VRS, because HGVS allows the
degenerate `c.[145C>T]` and other producers render it as a block of one; `to_vrs` itself renders it as an Allele. The
in-trans form `[..];[..]` is rejected: it describes two molecules.

**Example:**

| Input                                                 |     | Output                                                                                                      |
| :---------------------------------------------------- | :-: | :---------------------------------------------------------------------------------------------------------- |
| `NM_X.1:c.[7C>T;13T>G]   and  NM_X.1:c.[13T>G;7C>T]`  | `→` | the same ga4gh:CPB. id, members in order along the genome                                                   |
| `NM_X.1:c.[7C>T;13T>G]   and  NC_X.1:g.[22C>T;28T>G]` | `→` | the same id                                                                                                 |
| `NM_X.1:c.[7C>T]`                                     | `→` | an Allele: on the genome it is one change, `g.22C>T`                                                        |
| `NM_X.1:c.[7C>T];[13T>G]`                             | `→` | `UnsupportedOperation`: describes two molecules (alleles in trans); parse each [..] as a cis allele instead |

- **Spec (differs on minItems):** VRS 2.0.1 computed identifiers, "order arrays of digests and ids by Unicode Character
  Set values"; [alleles](https://hgvs-nomenclature.org/stable/recommendations/DNA/alleles/) for cis `[a;b]` against
  trans `[a];[b]`.

<details>
<summary><strong>Tests asserting this choice (5)</strong></summary>

`src/vrs.rs::cis_phased_block_digest_matches_the_spec_validation_data`,
`::a_cis_phased_block_carries_its_members_in_the_order_given`, the block as it is handed its members;
`cis_phased_test::a_block_carries_its_members_in_the_normalised_order`,
`::the_identifier_is_the_same_whichever_way_the_members_are_written`,
`::alleles_in_trans_are_two_molecules_and_are_refused`.

</details>

______________________________________________________________________

### Reading back gives the normalised description

> **`from_vrs` and `from_spdi` give the 3'-normalised description on the allele's own sequence.**

- **Insertion before base 1:** An insertion trimmed to before the first base becomes a `delins` of that base, since HGVS
  has no insertion coordinate before base 1.
- **Reverse-complement replacement:** A replacement that is the reverse complement of what it replaces reads back as
  `inv`.
- **Length expression:** A VRS `LengthExpression` comes back as `insN[n]`.
- **Copy-number range:** A `Range` of copies is refused (`UnsupportedOperation`), since HGVS has no spelling for it.

**Example** (`NC_TEST.1` is `ACGTTTGCAAGGCTAGCTAGCTTTTAACGGGATCGATCGA`):

```text
NC_TEST.1:g.4del        → VRS → NC_TEST.1:g.6del              the 3'-most spelling
NC_TEST.1:g.3_4insT     → VRS → NC_TEST.1:g.6dup
NC_TEST.1:g.13_16del    → VRS → NC_TEST.1:g.19_22del          CTAG rolls over CTAG CT
NC_TEST.1:g.6_7inv      → VRS → NC_TEST.1:g.6_7inv            TG → CA is its own reverse complement
insert T before base 1  → VRS → NC_TEST.1:g.1delinsTA
NC_TEST.1:g.10_11ins(20)        → VRS → NC_TEST.1:g.10_11insN[20]
from_spdi NC_TEST.1:6:1:C       →  NC_TEST.1:g.7G>C
from_spdi NP_TEST.1:1:K:L       →  NP_TEST.1:p.Lys2Leu
"copies":[3,null]               →  UnsupportedOperation
```

- **Spec (agrees):** [numbering](https://hgvs-nomenclature.org/stable/background/numbering/) (no position before 1);
  [inversion](https://hgvs-nomenclature.org/stable/recommendations/DNA/inversion/);
  [insertion](https://hgvs-nomenclature.org/stable/recommendations/DNA/insertion/) for `insN[n]`.

<details>
<summary><strong>Tests asserting this choice (6)</strong></summary>

`vrs_round_trip_test::nucleotide_variants_round_trip_to_their_normalised_form`, `::alleles_from_other_producers_parse`,
`::an_insertion_before_the_first_base_reads_back_as_a_delins_of_that_base`;
`vrs_length_test::length_expressions_read_back_as_the_recommended_spelling`;
`vrs_copy_number_test::from_vrs_checks_the_count_it_is_given`; `vrs_and_spdi_round_trip` (property).

</details>

______________________________________________________________________

### Breakends and fusions are not rendered

> **`Adjacency`, `Terminus` and `DerivativeMolecule` describe breakends and fusions this grammar has no input for.**

**Example:** none; there is no HGVS input that would produce them.

- **Spec (silent):** VRS 2.0.1.

<details>
<summary><strong>Tests asserting this choice (0)</strong></summary>

none.

</details>

## Parsing

The parser accepts the standard HGVS grammar alongside real-world ClinVar extensions while rejecting structurally
invalid ranges at parse time.

### The grammar is checked against the biocommons table

> **580 inputs over the 92 rules the two grammars share, agreeing on all but three.**

weaver accepts a stop inside an amino acid sequence, which biocommons rejects and ClinVar writes. And biocommons takes
the `?` of `p.Met1?` as a substitution; weaver reads it with its own rule, as the statement
[above](#a-change-to-the-start-codon-is-an-unknown-change-from-met1), so its substitution rule rejects a bare `?`.
biocommons rejects `p.(?)`, which the protein alleles page writes for a variant expected but not yet identified; weaver
reads it as the unknown effect, predicted.

**Example:**

| Input                          |     | Output                                                             |
| :----------------------------- | :-: | :----------------------------------------------------------------- |
| `rule aat13_seq, input TerGly` | `→` | accepted by weaver, rejected by biocommons                         |
| `NP_…:p.Glu26_Glu27insTerGlu`  | `→` | parses; ClinVar writes it                                          |
| `rule pro_subst, input ?`      | `→` | rejected by weaver, accepted by biocommons; `p.Met1?` still parses |
| `rule p_posedit, input (?)`    | `→` | accepted by weaver, rejected by biocommons                         |

- **Differs:** biocommons, on those three inputs.
- **Agrees:** ClinVar.
- **Spec (silent):** the nomenclature pages above; the table is biocommons's reading of them.

<details>
<summary><strong>Tests asserting this choice (4)</strong></summary>

`grammar_test::biocommons_grammar_table` (the difference is listed in `KNOWN_DIFFERENCES`);
`parser_round_trips_canonical_hgvs` and `parser_never_panics` (properties).

</details>

______________________________________________________________________

### Forms accepted beyond biocommons

> **Weaver parses several HGVS forms that `biocommons/hgvs` rejects.**

- Cis alleles (`[a;b]`) for every coordinate system (`g.`, `m.`, `c.`, `n.`, `r.`, `p.`).
- Predicted RNA changes (`r.(...)`) and RNA statements (`r.0`, `r.?`, `r.spl`, `r.=`).
- Protein statements (`p.0`, `p.0?`, `p.Met1?`).
- Uncertain genomic breakpoints (`g.(?_A)_(B_?)del`).
- Insertions and delins of bases known only by their count (`insN[20]`, `insN[(20_30)]`, `delinsN[5]`, `ins(20)`).
- Copy numbers (`copy4`).
- `r.` positions in the 3'UTR (`r.*5u>a`).

**Example** (each parses and prints back as written, except `ins(20)`, which prints as
[`insN[20]`](#recommended-spellings-on-output)):

```text
NM_004006.2:c.[145C>T;147C>G]      NP_X.1:p.[Lys2Leu;Ala4del]      NM_X.1:r.[7c>u;13u>g]
NM_R.1:r.(10c>g)                   NM_R.1:r.0   NM_R.1:r.?   NM_R.1:r.spl   NM_R.1:r.=
NP_X.1:p.0   NP_X.1:p.0?   NP_X.1:p.Met1?   NP_X.1:p.(Met1?)   NP_X.1:p.(?)   NM_R.1:r.(?)
NC_000009.11:g.(?_108337304)_(108337428_?)del
NC_TEST.1:g.10_11insN[20]   NC_TEST.1:g.10_11insN[(20_30)]   NC_TEST.1:g.10_12delinsN[5]   NC_TEST.1:g.10_11ins(20)
NC_000014.8:g.88401076_88459508copy4
NM_R.1:r.*5u>a
```

- **Differs:** biocommons rejects these.
- **Spec (agrees):** [alleles](https://hgvs-nomenclature.org/stable/recommendations/DNA/alleles/);
  [RNA substitution](https://hgvs-nomenclature.org/stable/recommendations/RNA/substitution/);
  [protein substitution](https://hgvs-nomenclature.org/stable/recommendations/protein/substitution/);
  [protein alleles](https://hgvs-nomenclature.org/stable/recommendations/protein/alleles/) for `p.(?)`;
  [uncertain positions](https://hgvs-nomenclature.org/stable/recommendations/uncertain/);
  [insertion](https://hgvs-nomenclature.org/stable/recommendations/DNA/insertion/).

<details>
<summary><strong>Tests asserting this choice (9)</strong></summary>

`cis_phased_test::cis_alleles_parse_and_print_back_in_every_coordinate_system`;
`rna_test::predicted_changes_keep_their_parentheses`, `::statements_about_the_transcript_round_trip`;
`spec_summary_test::test_uncertain_intervals`, `::test_spec_summary_variants`;
`statements_test::predicted_p_unknown_prints_back_as_parsed`, `::r_follows_the_dna_prints_back_as_parsed`;
`vrs_length_test::the_older_spelling_gives_the_same_allele`, `::an_uncertain_length_is_a_range`.

</details>

______________________________________________________________________

### Recommended spellings on output

> **`insN[20]` rather than `ins(20)`; `extTer8` rather than `ext*8`; a range of repeat copies as `[(70_80)]` rather than
> `(70_80)`; three-letter residues rather than one-letter; bare `del` and `dup` where weaver writes the edit.**

A description read in an older or shorter spelling is stored as the spelling it prints, so the printed text parses back
to the same value. Bases an edit writes, `delC` or `dupC`, are not a spelling but part of what the description says, and
are checked; a count, `del3`, is kept but writes nothing to check. Parsing keeps both, and the output of `normalize` and
of reading back from SPDI or VRS [writes them bare](#deletions-and-duplications-are-written-bare). A position, a
substituted residue, and the residues of a frameshift or extension are written in three-letter code: `p.M1?` is stored
and printed as `p.Met1?`. Where only a stop can stand, `X` or `*` is `Ter`: after `fs`, after `ext` with a count
(`ext*5` and `extX+5`, not the offset of `extXaa-5`), and at the start of an extension past the stop (`p.X30Qext*5` is
`p.Ter30GlnextTer5`). Where only any residue can stand, at any other position and in a repeat unit, it is `Xaa`; where
both could, it is refused unless the caller says how to read it
([below](#an-x-that-could-be-a-stop-or-any-residue-is-refused-unless-the-caller-says-how-to-read-it)). The count after
`fs` or `ext` is a number, so `ext+5` is `ext5` and `fsTer007` is `fsTer7`. The residues an insertion,
deletion-insertion or repeat names are three-letter too, so that the printed description writes one code throughout
([below](#a-protein-description-uses-one-amino-acid-code)): `p.R2delinsKL` is `p.Arg2delinsLysLeu`.

**Example:**

| Input                          |     | Output                               | Note                                                             |
| :----------------------------- | :-: | :----------------------------------- | :--------------------------------------------------------------- |
| `NC_TEST.1:g.10_11ins(20)`     | `→` | `NC_TEST.1:g.10_11insN[20]`          |                                                                  |
| `NC_TEST.1:g.10_12del3insN[5]` | `→` | `NC_TEST.1:g.10_12delinsN[5]`        | read back from VRS; parsed, it prints as written                 |
| `NM_W.1:c.10_12CAG(70_80)`     | `→` | `NM_W.1:c.10_12CAG[(70_80)]`         |                                                                  |
| `NP_W.1:p.R97Pfs*23`           | `→` | `NP_W.1:p.Arg97ProfsTer23`           |                                                                  |
| `NP_W.1:p.A356_G357insDPA`     | `→` | `NP_W.1:p.Ala356_Gly357insAspProAla` |                                                                  |
| `NM_000051.3:c.9170_9171delGA` | `→` | `NP_000042.3:p.(Ter3057PheextTer4)`  | biocommons and VariantValidator write `ext*4`; compared as equal |

- **Differs:** VariantValidator and biocommons write `ext*`.
- **Agrees:** biocommons writes one-letter inserted residues in three-letter code.
- **Spec (agrees):** [insertion](https://hgvs-nomenclature.org/stable/recommendations/DNA/insertion/);
  [extension](https://hgvs-nomenclature.org/stable/recommendations/protein/extension/), where "both notations are
  acceptable"; [deletion](https://hgvs-nomenclature.org/stable/recommendations/DNA/deletion/);
  [protein repeated sequences](https://hgvs-nomenclature.org/stable/recommendations/protein/repeated/) for
  `p.(Gln18)[(70_80)]`; [standards](https://hgvs-nomenclature.org/stable/background/standards/) for the three-letter
  code and "use 'Xaa' only", since `X` has been used for a stop.

<details>
<summary><strong>Tests asserting this choice (22)</strong></summary>

`vrs_length_test::length_expressions_read_back_as_the_recommended_spelling`;
`real_transcripts_test::biocommons_real_transcript_cases` (`ext*` compared equal to `extTer`);
`printed_reparse_test::a_repeat_of_a_range_of_copies_prints_as_hgvs_writes_it`,
`::a_repeat_of_a_range_of_copies_parses_as_hgvs_writes_it`, `::a_one_letter_frameshift_is_the_three_letter_one`,
`::a_frameshift_to_a_stop_written_x`, `::an_extension_from_a_stop_written_x_is_the_one_written_ter`,
`::an_n_terminal_extension_from_an_unknown_residue`, `::an_extension_count_written_plus_is_the_bare_count`,
`::an_extension_count_with_leading_zeros_is_the_number`, `::a_frameshift_count_with_leading_zeros_is_the_number`,
`::an_extension_count_after_x_is_the_distance_to_a_stop`; `residue_code_test::a_one_letter_insertion`,
`::a_one_letter_deletion_insertion`, `::an_insertion_of_xaa_between_one_letter_residues`, `::a_one_letter_repeat_unit`,
`::a_one_letter_repeat_unit_over_a_range`, `::a_one_letter_insertion_that_spells_a_three_letter_code`;
`statements_test::a_dict_for_an_extension_from_a_stop_written_x_loads_at_ter`,
`::a_dict_for_an_extension_by_a_count_after_x_loads_as_the_distance_to_a_stop`,
`::a_dict_for_an_n_terminal_extension_from_x_loads_from_an_unknown_residue`,
`::a_dict_for_an_insertion_in_one_letter_code_loads_in_three_letter_code`.

</details>

______________________________________________________________________

### A protein description uses one amino acid code

> **A `p.` description writes every residue in the one-letter code or every residue in the three-letter code; one that
> mixes them is a `MixedResidueCodesError`, a kind of `ParseError`, that carries every residue written in each code and
> where it stands in the text. `*`, `Xaa` and `X` belong to either: `*` and `Xaa` are a stop and an unknown residue in
> both codes, and an `X` is read by one rule in either
> ([below](#an-x-that-could-be-a-stop-or-any-residue-is-refused-unless-the-caller-says-how-to-read-it)). The rule spans
> the whole description, every member of an allele included.**

HGVS gives each amino acid two spellings, and the two disagree about `X`. In the three-letter code an unknown residue is
`Xaa` and a stop is `Ter`; in the one-letter code an unknown residue is `X`, and older recommendations used `X` for a
stop too, which is how papers from before about 2011 write a nonsense change: `R210X`, `Arg210X`, `Ile223MetfsX45`.

Holding a description to one code keeps each residue's meaning to one code's reading: `insHIS` is His-Ile-Ser, as the
one-letter code says, and `insDPA` beside `Ala356` is refused, because nothing says whether the author switched code or
mistyped. `X` is the exception, for a reason: it is not a three-letter code at all, so beside three-letter residues it
has no second spelling to be confused with, only the two meanings it has everywhere, a stop and any residue. Counting it
as one-letter would refuse `p.Ile223MetfsX45`, where only a stop can follow `fs`, while `p.I223MfsX45` reads; so `X` is
read by the same rule whatever code surrounds it
([below](#an-x-that-could-be-a-stop-or-any-residue-is-refused-unless-the-caller-says-how-to-read-it)), and the same
holds for `*` and `Xaa`, which the standards page lists in both codes. A run of residues is one code, with `X`, `*` and
`Xaa` in a run of either: `p.A2_G3insKXaa` is `p.Ala2_Gly3insLysXaa`. Applying the rule per member of an allele would
let `p.[Arg2Lys;L3P]` through, which is the same mix split across a semicolon. A description that names no residue,
`p.?`, `p.0` or `p.=`, writes neither code.

The rule is about the text, so it is checked on the text as parsed, before the residues are stored in the three-letter
code weaver prints. A dict is not text, so it is not refused for a mix: a run of residues it states is stored in
three-letter code where it reads as a run in one code does in text, and kept as written otherwise.

Which code a mixed description meant depends on where it came from, which a caller may know and weaver does not. So the
error is typed, `MixedResidueCodesError` in Python and `HgvsError::MixedResidueCodes` in Rust, and carries the
description with every residue written in each code as its text and its offsets in the description. A run, the `DPA` of
`insDPA` or the `HIS` of `insHIS`, is one entry, which is the unit a rewrite works on: a caller that sees an upper-case
run such as `HIS` can write it `His`.

ClinVar's `hgvs4variation.txt` holds 16,696,716 distinct `p.` descriptions, of which 59 wrote residues in both codes
when `X` counted as one-letter. 38 of them did so only by an `X`: 35 a lone `X` after a three-letter residue
(`NP_000021.1:p.Arg111X`), now refused as an ambiguous residue
([below](#an-x-that-could-be-a-stop-or-any-residue-is-refused-unless-the-caller-says-how-to-read-it)), and 3 `fsX` after
three-letter residues (`NP_004619.3:p.Ile223MetfsX45`), now read as `fsTer`. The other 21 are refused as before: 14
one-letter residues inserted between three-letter ones (`NP_000081.1:p.Ala356_Gly357insDPA`), 3 others that mix the
codes and nothing else, among them a one-letter frameshift to a stop written `Ter` (`NP_005206.2:p.V191GfsTer35`), and 4
malformed for other reasons too.

**Example:**

| Input                               |     | Output                           | Note                                                                                                                                                         |
| :---------------------------------- | :-: | :------------------------------- | :----------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `NP_000081.1:p.Ala356_Gly357insDPA` | `→` | `MixedResidueCodesError`         | one_letter [("DPA", 30, 33)], three_letter [("Ala", 14, 17), ("Gly", 21, 24)]                                                                                |
| `NP_005206.2:p.V191GfsTer35`        | `→` | `MixedResidueCodesError`         | Ter is three-letter; * is either                                                                                                                             |
| `NP_W.1:p.[Arg2Lys;L3P]`            | `→` | `MixedResidueCodesError`         | across the members of an allele                                                                                                                              |
| `NP_004619.3:p.Ile223MetfsX45`      | `→` | `NP_004619.3:p.Ile223MetfsTer45` | X is in either code; only a stop follows fs                                                                                                                  |
| `NP_004619.3:p.I223MfsX45`          | `→` | `NP_004619.3:p.Ile223MetfsTer45` |                                                                                                                                                              |
| `NP_004619.3:p.Ile223Metfs*45`      | `→` | `NP_004619.3:p.Ile223MetfsTer45` |                                                                                                                                                              |
| `NP_000021.1:p.Arg111X`             | `→` | `AmbiguousResidueError`          | X is in either code; a stop or any residue could stand ([below](#an-x-that-could-be-a-stop-or-any-residue-is-refused-unless-the-caller-says-how-to-read-it)) |
| `NP_W.1:p.R50Xaa`                   | `→` | `NP_W.1:p.Arg50Xaa`              |                                                                                                                                                              |
| `NP_W.1:p.A2_G3insKXaa`             | `→` | `NP_W.1:p.Ala2_Gly3insLysXaa`    | Xaa in a one-letter run                                                                                                                                      |
| `NP_W.1:p.Arg2*`                    | `→` | `NP_W.1:p.Arg2Ter`               |                                                                                                                                                              |

- **Differs:** biocommons reads each residue in either code, so `p.Arg111X` is `p.Arg111Xaa` and `p.Ile223MetfsX45` is
  `p.Ile223MetfsTer45`; ClinVar writes the 21 above.
- **Spec (agrees on `*` and `Xaa`; silent on a mixed description):**
  [standards](https://hgvs-nomenclature.org/stable/background/standards/): "HGVS nomenclature uses `Ter` (three-letter
  amino acid code) and `*` (three- and one-letter amino acid code) to indicate a translation termination (stop) codon
  (in older versions, `X` was used instead)", and "To prevent confusion, since 'X' has been used to indicate a
  translation stop codon, use 'Xaa' only";
  [protein substitution](https://hgvs-nomenclature.org/stable/recommendations/protein/substitution/): "The symbol for
  'any' amino acid is `X` / `Xaa`. Since `X` has been used to indicate a translation stop codon (nonsense variant), we
  suggest to use `Xaa` three-letter amino acid code only". The pages never write a description in both codes, nor say
  what one means; refusing it, and reading `X` in either, is weaver's reading.
- *Not checked:* VariantValidator.

<details>
<summary><strong>Tests asserting this choice (24)</strong></summary>

`residue_code_test::a_one_letter_insertion_between_three_letter_residues`,
`::an_allele_whose_members_use_different_codes` and the other refused descriptions;
`::the_refusal_carries_a_lone_residue_and_the_three_letter_residue_where_written`,
`::the_refusal_leaves_a_lone_x_in_neither_code`, `::the_refusal_carries_a_one_letter_run_as_one_token`,
`::the_refusal_carries_an_upper_case_run_as_one_one_letter_token`,
`::a_one_letter_run_ending_in_a_stop_written_star_is_one_one_letter_token`,
`::the_refusal_of_an_allele_carries_the_tokens_of_every_member`,
`::the_refusal_of_a_predicted_allele_carries_offsets_in_the_whole_description`,
`::the_refusal_counts_offsets_from_the_start_of_the_input_whitespace_included`,
`::the_message_names_a_run_holding_x_before_an_earlier_one_letter_residue`,
`::a_three_letter_frameshift_to_a_stop_written_star` and the other stops written `*`,
`::a_substitution_to_xaa_at_a_one_letter_residue`, `::a_one_letter_run_holding_xaa`,
`::a_one_letter_run_holding_xaa_and_a_stop`, `::a_three_letter_run_ending_in_a_stop_written_star`,
`::a_three_letter_repeat_unit_holding_x`, `::a_mixed_allele_does_not_count_xaa_in_either_code`,
`::a_three_letter_frameshift_written_fsx_as_clinvar_has_it`, `::an_unknown_effect` and the other descriptions without
residues; `tests/test_mixed_residue_codes.py::test_a_description_mixing_the_codes_is_a_mixed_residue_codes_error`,
`::test_a_mixed_residue_codes_error_is_a_parse_error`, `::test_the_error_carries_each_one_letter_token_where_written`,
`::test_the_error_carries_each_three_letter_token_where_written`.

</details>

______________________________________________________________________

### An X that could be a stop or any residue is refused unless the caller says how to read it

> **An `X` where a stop and any residue could both stand, the new residue of a substitution at a residue that is not a
> stop or one an insertion or deletion-insertion names, is an `AmbiguousResidueError`, a kind of `ParseError`, that
> carries the place of each such `X`, in a description of either code. A caller who knows its source's convention says
> how to read it instead: `parse` with `x_treatment` set to `Stop` or `Unknown` reads the description with `*` or `Xaa`
> in each such place. Where only one of the two can stand, `X` is that one whatever the treatment: a stop after `fs`,
> after `ext` with a count and at the start of an extension past the stop; any residue as the first residue of a
> frameshift, the residue that replaces a stop, and the new start of an N-terminal extension. An `X` naming residues the
> reference holds, at any other position or in a repeat unit, is `Xaa`.**

`X` has had two meanings: a stop in older recommendations and papers (`p.R210X`, `p.Arg210X`), and any residue today. A
description such as `p.R210X` names a nonsense change in one reading and a change to an unknown residue in the other;
nothing in its text says which, and both validate, because only the reference residue is checked. The standards page
asks for `*` or `Ter` for a stop and `Xaa` only for any residue, so a description that writes either has one reading,
and one that writes `X` there is refused by default.

The same holds beside three-letter residues. `X` is not a three-letter code, so `p.Arg210X` is most often a stop written
before 2011, but it is also how a variant class is written, `G12X` or `V600X` for any change at a residue. Read as a
stop where the author meant any residue, it would match `p.Arg210Ter` in equivalence with nothing to show the match was
a guess; refused, it is a visible miss. So `p.Arg111X` is refused as `p.R111X` is, and `p.Ile223MetfsX45`, where only a
stop can follow `fs`, reads as `p.I223MfsX45` does.

Where only one reading makes sense, the `X` is read as it. A frameshift whose first residue were a stop would be a
nonsense change, not a frameshift; a stop replaced by a stop, `p.*30X` or `p.*30Xext*5`, would be no change; a stop
cannot start a protein. Read as the other, these descriptions have no meaning, so they have one reading. An `X` at any
other position or in a repeat unit names residues the reference holds, which validation checks against the sequence, so
a wrong reading is reported there rather than stored as another allele; it is read as `Xaa`. A dict states each residue
in its own field and is not text in either code; its `X` loads as `Xaa`.

Which reading a source meant is often known to the caller and never to weaver: literature from before 2011 writes stops
with `X`, a modern variant-class list writes any residue. The error carries the description and each ambiguous `X` as
its text and its offsets, one per `X`, even inside a run such as `insKXX`, and writing `*` or `Xaa` there reads it:
`p.R60X` with `*` for its `X` is `p.Arg60Ter`. That recovery happens in an `except` block, away from the code that uses
the description, and every caller reading such a source would write the same loop around `parse`, so `parse` takes the
convention as `x_treatment` and gives the result that rewrite gives. It decides only an `X` the parser finds ambiguous:
an `X` with one reading, and a mix of codes, read the same under every treatment. The default refuses, so weaver reads
an `X` as a stop or any residue only when asked. `parse` is the one operation that reads description text; the others
take a parsed description.

ClinVar's `hgvs4variation.txt` holds 40 such descriptions among its 16,696,716 distinct `p.` descriptions: 5 one-letter
substitutions to `X` (`NP_000026.2:p.R60X`, `NP_005723.2:p.Q941X`) and 35 three-letter ones (`NP_000021.1:p.Arg111X`).
Each is refused by default, and each reads with either treatment.

**Example:**

| Input                              |     | Output                           | Note                                                    |
| :--------------------------------- | :-: | :------------------------------- | :------------------------------------------------------ |
| `NP_000026.2:p.R60X`               | `→` | `AmbiguousResidueError`          | ambiguous [("X", 17, 18)]                               |
| `NP_000021.1:p.Arg111X`            | `→` | `AmbiguousResidueError`          | ambiguous [("X", 20, 21)]                               |
| `NP_W.1:p.R2delinsKX`              | `→` | `AmbiguousResidueError`          | ambiguous [("X", 18, 19)]                               |
| `NP_W.1:p.[R2X;A4_G5insKXX]`       | `→` | `AmbiguousResidueError`          | ambiguous [("X", 12, 13), ("X", 23, 24), ("X", 24, 25)] |
| `NP_000026.2:p.R60X`, `Stop`       | `→` | `NP_000026.2:p.Arg60Ter`         | x_treatment                                             |
| `NP_000021.1:p.Arg111X`, `Unknown` | `→` | `NP_000021.1:p.Arg111Xaa`        | x_treatment                                             |
| `NP_W.1:p.A2_G3insKXX`, `Stop`     | `→` | `NP_W.1:p.Ala2_Gly3insLysTerTer` | x_treatment, each X                                     |
| `NP_000026.2:p.R60*`               | `→` | `NP_000026.2:p.Arg60Ter`         |                                                         |
| `NP_W.1:p.R210fsX5`                | `→` | `NP_W.1:p.Arg210fsTer5`          | under every treatment                                   |
| `NP_004619.3:p.Ile223MetfsX45`     | `→` | `NP_004619.3:p.Ile223MetfsTer45` | under every treatment                                   |
| `NP_W.1:p.*30QextX5`               | `→` | `NP_W.1:p.Ter30GlnextTer5`       |                                                         |
| `NP_W.1:p.R2Xfs*5`                 | `→` | `NP_W.1:p.Arg2XaafsTer5`         | a stop there would be no frameshift                     |
| `NP_W.1:p.*30X`, `Stop`            | `→` | `NP_W.1:p.Ter30Xaa`              | a stop replaced by a stop would be no change            |
| `NP_W.1:p.X5_L7del`                | `→` | `NP_W.1:p.Xaa5_Leu7del`          | a reference residue, checked against the sequence       |

- **Differs:** biocommons reads `p.R60X` and `p.Arg111X` as `Xaa`; ClinVar writes the 40 above.
- **Spec (agrees):** [standards](https://hgvs-nomenclature.org/stable/background/standards/): "To prevent confusion,
  since 'X' has been used to indicate a translation stop codon, use 'Xaa' only";
  [protein substitution](https://hgvs-nomenclature.org/stable/recommendations/protein/substitution/): "Since `X` has
  been used to indicate a translation stop codon (nonsense variant), we suggest to use `Xaa` three-letter amino acid
  code only". Reading `X` as the one thing that can stand where only one can, and the caller's treatment, are weaver's.
- *Not checked:* VariantValidator.

<details>
<summary><strong>Tests asserting this choice (34)</strong></summary>

`residue_code_test::a_one_letter_substitution_to_x`, `::a_one_letter_insertion_of_x`,
`::a_one_letter_deletion_insertion_ending_in_x`, `::every_x_of_a_one_letter_allele`,
`::an_x_in_a_predicted_one_letter_allele`, `::a_substitution_to_x_at_a_residue_written_xaa`,
`::a_three_letter_nonsense_change_written_x_as_clinvar_has_it`, `::a_three_letter_substitution_to_x`,
`::an_x_in_a_three_letter_insertion`, `::every_x_of_a_three_letter_allele`,
`::the_ambiguity_message_offers_a_stop_and_any_residue`, `::a_frameshift_to_a_stop_written_x`,
`::a_three_letter_frameshift_to_x_with_no_new_residue`, `::an_extension_to_a_stop_written_x`,
`::a_three_letter_extension_to_a_stop_written_x`, `::a_frameshift_from_x_whose_first_residue_is_no_stop`,
`::an_n_terminal_extension_from_x_which_starts_no_protein_at_a_stop`, `::a_stop_replaced_by_x_which_cannot_be_a_stop`,
`::a_repeat_unit_holding_x_checked_against_the_sequence`,
`::a_reference_residue_written_x_checked_against_the_sequence`, `::a_one_letter_substitution_to_x_read_as_a_stop`,
`::a_three_letter_substitution_to_x_read_as_any_residue`, `::a_one_letter_run_of_x_read_as_stops`,
`::every_x_of_an_allele_read_as_a_stop` and the other treatments, `::an_x_after_fs_stays_a_stop_read_as_any_residue`,
`::a_stop_replaced_by_x_stays_any_residue_read_as_a_stop`, `::the_default_treatment_refuses_an_ambiguous_x`,
`::a_treatment_of_x_leaves_a_mix_of_codes_refused`;
`printed_reparse_test::an_extension_from_a_stop_written_x_is_the_one_written_ter`;
`tests/test_ambiguous_residue.py::test_a_three_letter_substitution_to_x_is_an_ambiguous_residue_error`,
`::test_the_error_carries_each_x_where_written`, `::test_a_caller_can_rewrite_an_x_as_a_stop_and_parse_again`,
`::test_parse_reads_an_ambiguous_x_as_a_stop_when_asked`, `::test_parse_reads_an_ambiguous_x_as_any_residue_when_asked`.

</details>

______________________________________________________________________

### A range written backwards is refused when parsed

> **A range whose start is after its end is a `ParseError`, not a description that projects to a plausible-looking
> genomic range and panics when its bases are sliced.**

Transcript positions order by region (5'UTR and CDS before the 3'UTR), then base, then intronic offset. An uncertain
range is held to the same order: every bound it knows, read as written, runs 5' to 3', so `g.(100_50)del` and
`g.(10_20)_(5_8)del` are refused, and in `(a_b)_(c_d)` the inner bounds, `b_c`, the least the change can cover, are in
order too. A range built in code that runs backwards is a `ValidationError` where it is resolved. Published descriptions
do contain them, as typos.

**Example:**

| Input                         |     | Output                       | Note                                                      |
| :---------------------------- | :-: | :--------------------------- | :-------------------------------------------------------- |
| `NM_025137.4:c.100_50del`     | `→` | `ParseError`: runs backwards | and `g.1100_1050del`, `p.Lys10_Leu5del`, `c.88-1_87+1del` |
| `NM_206933.4:c.8559_2A>G`     | `→` | `ParseError`                 | as published                                              |
| `NM_025137.4:c.6331_6232insG` | `→` | `ParseError`                 | as published                                              |
| `NC_000001.11:g.(100_50)del`  | `→` | `ParseError`: runs backwards | and `g.(10_20)_(5_8)del`, `g.(10_20)_(15_30)del`          |
| `NM_X.1:c.87+1_88-1del`       | `→` | `parses`                     | an intron, in order                                       |
| `NM_X.1:c.-5_10del`           | `→` | `parses`                     |                                                           |

- **Differs:** biocommons parses such a range and refuses it only in its intrinsic validator.
- **Agrees:** VariantValidator refuses it.
- **Spec (agrees):** [general recommendations](https://hgvs-nomenclature.org/stable/recommendations/general/), positions
  in a range are given 5' to 3'.

<details>
<summary><strong>Tests asserting this choice (4)</strong></summary>

`inverted_range_test::a_range_written_backwards_is_refused_when_parsed`,
`::a_range_built_backwards_is_an_error_wherever_it_is_resolved`,
`::an_uncertain_range_written_backwards_is_refused_when_parsed`,
`::an_uncertain_range_built_backwards_is_an_error_where_it_is_resolved`.

</details>

______________________________________________________________________

### Positions number from 1, and an unknown one is not 0

> **`g.0`, `m.0`, `n.0`, `r.0`, `c.0`, `c.-0` and `c.*0` are a `ParseError`: a sequence numbers its bases from 1, and a
> coding sequence runs `c.-1` to `c.1`, with `c.*1` the first base after the stop. A g. or m. position that is not
> known, `?`, is held as unknown, never as a number.**

Were `?` held as position 0, a written 0 would read as `?`, and `g.0A>G` would be a substitution somewhere unknown
rather than an error; a transcript position 0 has no base to project to, and lands on a neighbour's. A dict gives an
unknown g. or m. position as `"?"` and a known one as its number; a dict with position 0 is refused like the text.

A count after `fs` or `ext` starts at 1 for the same reason. `fsTer1` puts the stop at the first changed residue and
`extTer1` one past the residue that replaced the stop, so `fsTer0` and `extTer0` name a stop before either; `ext-0` puts
the new start at the old one. Each is a `ParseError`, and a dict with a count of 0 is refused.

**Example:**

| Input                      |     | Output                     |
| :------------------------- | :-: | :------------------------- |
| `NC_W.1:g.0A>G`            | `→` | `ParseError`               |
| `NC_W.1:g.0_5del`          | `→` | `ParseError`               |
| `NM_W.1:c.-0A>G`           | `→` | `ParseError`               |
| `NM_W.1:c.*0A>G`           | `→` | `ParseError`               |
| `NP_W.1:p.Arg97ProfsTer0`  | `→` | `ParseError`               |
| `NP_W.1:p.Met1ext-0`       | `→` | `ParseError`               |
| `NC_W.1:g.(?_5)_(10_?)del` | `→` | `NC_W.1:g.(?_5)_(10_?)del` |

- **Spec (agrees):** [numbering](https://hgvs-nomenclature.org/stable/background/numbering/): "numbering is `g.1`,
  `g.2`, `g.3`, ..., etc., from the first to the last nucleotide", the same for `m.` and `n.`, and "there is no
  nucleotide `c.0`". [Frameshift](https://hgvs-nomenclature.org/stable/recommendations/protein/frameshift/): the stop is
  counted "starting at the first amino acid changed by the frameshift (codon 1)";
  [extension](https://hgvs-nomenclature.org/stable/recommendations/protein/extension/): `p.Met1ext-5` places a new start
  upstream, numbered like the coding sequence it sits in, which has no 0.
- *Not checked:* biocommons, VariantValidator and ClinVar.

<details>
<summary><strong>Tests asserting this choice (20)</strong></summary>

`position_zero_test::a_genomic_substitution_at_zero`, `::a_genomic_range_from_zero`,
`::an_uncertain_genomic_bound_at_zero`, `::a_mitochondrial_substitution_at_zero`, `::a_coding_substitution_at_zero`,
`::a_coding_substitution_at_minus_zero`, `::a_coding_substitution_at_star_zero`, `::a_coding_range_to_zero`,
`::a_non_coding_substitution_at_zero`, `::an_rna_substitution_at_zero`,
`::a_dict_for_a_coding_position_of_zero_is_refused`, `::a_frameshift_to_a_stop_zero_residues_on`,
`::an_extension_to_a_stop_zero_residues_on`, `::an_extension_to_a_start_zero_residues_upstream`,
`::an_extension_by_a_count_of_zero`, `::a_dict_for_a_frameshift_to_a_stop_zero_residues_on_is_refused`,
`::an_unknown_genomic_bound_reparses_to_itself`, `::an_unknown_genomic_bound_survives_a_dict`,
`::a_dict_for_an_unknown_genomic_bound_names_it_with_a_question_mark`,
`::a_dict_for_a_genomic_position_of_zero_is_refused`.

</details>

______________________________________________________________________

### A number too large to hold is refused when parsed

> **A position, residue number, offset, repeat count, inserted length, copy count or stop distance too large for the
> integer weaver holds it in is a `ParseError` naming the number, not a value read as 0 or kept as text.**

Read as 0, an out-of-range count turned a repeat or an insertion into a different change without a word; kept as text, a
stop distance could not be compared or projected. No real sequence comes near these limits, so a number past them is a
typo or a corrupted record, and the answer is an error. A number before a protein repeat's count is not in the grammar:
it was taken as the count's lower bound, and names neither the repeated residues nor the count. An SPDI or VRS location
is held to the same line: a deletion length or range past what an index can hold, an SPDI or exact VRS Allele position
past the end of its sequence, and a VRS coordinate no g. position can number (an end at interbase 0, one past
`g.2147483647`) are each a `ValidationError`.

**Example:**

| Input                                         |     | Output       | Note                                  |
| :-------------------------------------------- | :-: | :----------- | :------------------------------------ |
| `NM_W.1:c.99999999999A>G`                     | `→` | `ParseError` | a position is held in 32 bits, signed |
| `NM_W.1:c.10_12CAG[99999999999]`              | `→` | `ParseError` |                                       |
| `NC_W.1:g.10_11insN[99999999999999999999999]` | `→` | `ParseError` |                                       |
| `NP_W.1:p.Arg97ProfsTer4294967296`            | `→` | `ParseError` | a stop distance is held in 32 bits    |
| `NP_W.1:p.(Gln18)5[(6_7)]`                    | `→` | `ParseError` | was read as `p.(Gln18)[(5_6)]`        |

- **Spec (silent):** HGVS sets no bound on a number.
- *Not checked:* biocommons, VariantValidator and ClinVar.

<details>
<summary><strong>Tests asserting this choice (27)</strong></summary>

`src/parser.rs::tests::a_genomic_position_past_i32`, `::a_residue_number_past_i32`, `::a_transcript_position_past_i32`,
`::an_intronic_offset_past_i32`, `::a_repeat_count_past_i32`, `::a_repeat_range_end_past_i32`,
`::an_inserted_length_past_usize`, `::a_copy_count_past_i32`, `::a_frameshift_count_past_u32_is_a_parse_error`,
`::an_extension_count_past_u32_is_a_parse_error`, `::a_protein_repeat_with_a_number_before_its_count_is_a_parse_error`;
`vrs_round_trip_test::an_spdi_deletion_length_past_usize`, `::an_spdi_deletion_length_running_past_usize`,
`::an_spdi_deletion_running_past_usize`, `::an_spdi_insertion_past_the_sequence`, `::an_spdi_insertion_past_i32`,
`::an_spdi_insertion_past_u32`, `::an_spdi_insertion_at_the_last_index`, `::an_spdi_deletion_length_past_the_sequence`,
`::a_vrs_deletion_ending_at_interbase_zero_is_refused`,
`::a_vrs_deletion_whose_end_range_starts_at_interbase_zero_is_refused`, `::a_copy_number_at_the_last_u32`,
`::a_copy_number_past_i32`, `::a_copy_number_past_u32`, `::a_deletion_range_from_the_last_index`,
`::a_length_expression_at_the_last_index`, `::a_copy_number_at_the_last_g_position_keeps_it`.

</details>

## The data contract

These choices define the boundary between `hgvs-weaver`'s Rust core and any Python `DataProvider` or `Refget`
implementation passed to `VariantMapper`.

### A range past the end of a sequence returns the bases that exist

> **`get_seq` must return what is there rather than error or return nothing.**

The core pages through sequences in fixed blocks, and a short final block is how it learns where the sequence ends.

**Example** (a 40-base sequence):

| Input                   |     | Output              |
| :---------------------- | :-: | :------------------ |
| `get_seq(ac, 35, 100)`  | `→` | the last five bases |
| `get_seq(ac, 100, 110)` | `→` | `""`                |

- **Spec (silent):** none; weaver's own interface.

<details>
<summary><strong>Tests asserting this choice (2)</strong></summary>

`reference_store_agrees_with_direct_slicing` (property);
`tests/test_refget.py::test_sequences_come_from_the_server_with_ranges_clamped`.

</details>

______________________________________________________________________

### Interval methods are half-open and 0-based

> **HGVS positions are 1-based and inclusive, with `c.` skipping the non-existent position 0; interval methods return
> 0-based half-open ranges. Exon `reference_end` is inclusive.**

**Example** (`NM_PLUS10.1` and `NM_MINUS10.1` are one exon at genomic 1000..1099 with the CDS at transcript index 10):

| Input                   |     | Output       | Note                      |
| :---------------------- | :-: | :----------- | :------------------------ |
| `NM_PLUS10.1:c.1A>G`    | `→` | (1010, 1011) |                           |
| `NM_PLUS10.1:c.*1A>G`   | `→` | (1040, 1041) | the base after the stop   |
| `NM_MINUS10.1:c.1A>G`   | `→` | (1089, 1090) |                           |
| `NM_MINUS10.1:c.1_3del` | `→` | (1087, 1090) | low to high on the genome |

- **Spec (agrees; silent on 0-based half-open intervals and an inclusive exon end, which are weaver's interface):**
  [numbering](https://hgvs-nomenclature.org/stable/background/numbering/): "there is no nucleotide `c.0`".

<details>
<summary><strong>Tests asserting this choice (5)</strong></summary>

`transcript_coordinates_round_trip` and `intron_offsets_agree_from_either_exon` (properties);
`transcript_coordinates_test::spdi_interval_honours_cds_end_anchor`, `::spdi_interval_honours_non_zero_cds_start`,
`::spdi_interval_on_minus_strand`.

</details>

______________________________________________________________________

### A mapper keeps its cache

> **A `VariantMapper` holds sequence blocks, refget accessions and what the provider says each accession is for as long
> as it lives. Build one and reuse it.**

**Example:**

```python
mapper = weaver.VariantMapper(provider)
mapper.c_to_p(weaver.parse("NM_TEST.1:c.4G>A"))   # fetches
mapper.c_to_p(weaver.parse("NM_TEST.1:c.4G>A"))   # no new fetch
weaver.VariantMapper(provider).c_to_p(...)         # a new mapper starts cold
```

- **Spec (silent):** none.

<details>
<summary><strong>Tests asserting this choice (3)</strong></summary>

`tests/test_mapper_cache.py::test_sequences_are_fetched_once_per_mapper`,
`::test_a_refget_lookup_is_asked_before_the_sequence_is_hashed`, `::test_each_accession_is_classified_once_per_mapper`.

</details>

______________________________________________________________________

### Refget is its own seam

> **A provider need know nothing about digests; the `Refget` lookup is a separate object, and a provider without one
> still works for everything but naming the sequence behind a digest.**

**Example:**

```python
table = DigestTable.from_fasta("genome.fa")            # or a RefgetProvider, or any object with the two methods
mapper = weaver.VariantMapper(provider, refget=table)
allele = mapper.to_vrs(weaver.parse("NC_TEST.1:g.7G>C"))
str(mapper.from_vrs(allele))                           # "NC_TEST.1:g.7G>C", the accession looked up from the digest

weaver.VariantMapper(provider).from_vrs(allele)                        # DataProviderError: no lookup
weaver.VariantMapper(provider).from_vrs(allele, "NC_TEST.1")           # works: the caller names the sequence
```

- **Spec (agrees; silent on keeping the digest lookup apart from the provider):**
  [refget](https://samtools.github.io/hts-specs/refget.html) defines the digest and the lookup of a sequence by it.

<details>
<summary><strong>Tests asserting this choice (3)</strong></summary>

`vrs_round_trip_test::the_sequence_is_named_by_the_caller_or_looked_up_and_always_checked`;
`tests/test_refget.py::test_refget_lookups_both_ways`;
`tests/test_digest_table.py::test_the_table_agrees_with_what_the_mapper_computes_and_names_the_sequence_back`.

</details>
