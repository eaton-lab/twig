"""Review family representatives using a separately registered annotated genome."""

import csv
import json
import shutil
import subprocess
import sys
from argparse import Namespace
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from urllib.parse import unquote

from twig.locus.annotation import _attributes, _open, _unique_fasta
from twig.locus.locus_summary import _write_table
from twig.locus.reference_projection import _catalog, _evaluate, _genome, _proteins
from twig.seqlab.align import _family
from twig.seqlab.family_workflow import _load_panel, _locked_path
from twig.seqlab.orthogroup_cds import _sha256
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json
from twig.utils.scratch import diamond_tmpdir


def _rows(path):
    with _open(path) as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def _fasta(path):
    return {h.split()[0]: s for h, s in _unique_fasta(path)}


def _save_fasta(path, seqs):
    with path.open("x") as stream:
        for key, seq in seqs.items():
            stream.write(f">{key}\n{seq}\n")


def _checked_baseline(baseline, panel):
    """Bind each default decision to the original CDS, parents, and actual FASTA products."""
    rows = {}
    for group, (cds, parents) in panel.items():
        rec = json.loads((baseline / "twig-post" / group / "family.json").read_text())
        inputs = rec["inputs"]
        if inputs["cds_sha256"] != _sha256(cds) or inputs["parent_sha256"] != (
            _sha256(parents) if parents else None
        ):
            raise TwigError(f"{group}: baseline and prepared inputs disagree")
        for name, digest in rec["files"].items():
            path = (baseline / name).resolve()
            if not path.is_relative_to(baseline):
                raise TwigError("Baseline file escapes run directory")
            _locked_path(path, digest)
        copies = {r[1]: r for r in rec["copies"]}
        if (
            len(copies) != len(rec["copies"])
            or copies.keys() != _fasta(cds).keys()
            or rec["family"][0] != group
        ):
            raise TwigError(f"{group}: invalid baseline copy identities")
        if rec["family"][1] == "completed":
            verified = set()
            for stage, suffix, pos in [
                ("twig-pre", "pre.nt.fa", 3),
                ("twig-post", "filtered.nt.fa", 4),
            ]:
                matches = [
                    n
                    for n in rec["files"]
                    if Path(n).parts[-3:] == (stage, group, suffix)
                ]
                if len(matches) != 1:
                    raise TwigError(f"{group}: missing or ambiguous baseline {stage}")
                verified = set(_fasta(baseline / matches[0]))
                if verified != {
                    pid for pid, r in copies.items() if r[pos] == "retained"
                }:
                    raise TwigError(
                        f"{group}: recorded membership differs from {stage}"
                    )
        # Only reopen an assembler-parent decision when the original stage names
        # this alternative and its actual winner in the exclusion journal.
        winners = {}
        held = set()
        for name in rec["files"]:
            path = Path(name)
            if path.name == "events.jsonl" and "twig-pre" in path.parts:
                with (baseline / path).open() as stream:
                    for line in stream:
                        event = json.loads(line)
                        if event["stage"] == "isoform" and event["action"] == "exclude":
                            winners[event["sequence_id"]] = event["selected"]
                        if (
                            event["stage"] == "copy_switch"
                            and event["action"] == "exclude"
                        ):
                            held.add(event["sequence_id"].split()[0])
        rec["held"] = held
        rec["isoform_winners"] = winners
        rows[group] = rec
    return rows


def _queries(prepared, prep, panel, records, work):
    """Follow exact prepared IDs back to source transcripts without loading whole assemblies."""
    groups, queries, cds_seqs = {}, {}, {}
    for group, (cds, parents) in panel.items():
        parent_rows = {r["protein_id"]: r for r in _rows(parents)} if parents else {}
        groups[group] = []
        sequences = _fasta(cds)
        # Before alignment there are no exclusion decisions. Keep the complete
        # verified input roster, including every alternative assembler parent.
        baseline = records[group] if records is not None else {}
        copies = (
            baseline.get("copies")
            if records is not None
            else (
                (group, p, p.partition("__")[0], "unassessed", "unassessed")
                for p in sequences
            )
        )
        for row in copies:
            _, pid, taxon, pre, post = row
            if pid in queries:
                raise TwigError(f"Repeated family protein: {pid}")
            parent = parent_rows.get(pid, {})
            item = dict(
                family=group,
                pid=pid,
                taxon=taxon,
                parent=parent.get("gene_id", ""),
                parent_type=parent.get("parent_type", ""),
                pre=pre,
                post=post,
                isoform_winner=baseline.get("isoform_winners", {}).get(pid, ""),
            )
            if records is None:
                item.update(
                    contig=parent.get("contig", ""),
                    parent_type=parent.get("parent_type", "gff") if parent else "",
                    placements={},
                )
            groups[group].append(item)
            queries[pid] = item
        cds_seqs.update(sequences)
    source = _locked_path(
        prepared / prep["protein_crosswalk"], prep["protein_crosswalk_sha256"]
    )
    by_tax = defaultdict(dict)
    for row in _rows(source):
        pid = row["exported_protein_id"]
        if pid in queries:
            by_tax[row["sample"]][pid] = row
            queries[pid]["source_protein"] = row["source_protein_id"]
            queries[pid]["source_model"] = row["source_transcript_id"]
            queries[pid]["source_contig"] = ""
    pep, transcripts = {}, {}
    for taxon, ids in by_tax.items():
        pins = prep["samples"][taxon]
        # Scoped peptides and CDS must still agree with the pinned source peptides.
        if "pep" not in pins:
            raise TwigError(
                f"{taxon}: external review requires source PEP for protein placement"
            )
        native = {r["source_protein_id"]: pid for pid, r in ids.items()}
        for h, s in _unique_fasta(
            _locked_path(Path(pins["pep"]["path"]), pins["pep"]["sha256"])
        ):
            name = h.split()[0]
            pid = native.get(name, name)
            if pid in ids:
                pep[pid] = s.rstrip("*")
        if "transcripts" not in pins:
            continue
        # A transcript-coordinate GFF names the assembled molecule in column one;
        # its feature IDs can differ from the FASTA contig and the ORF identifier.
        wanted = {r["source_transcript_id"] for r in ids.values()}
        contigs = defaultdict(set)
        gff = _locked_path(Path(pins["gff"]["path"]), pins["gff"]["sha256"])
        with _open(gff) as stream:
            for line in stream:
                if line.startswith("#"):
                    continue
                fields = line.rstrip().split("\t")
                if len(fields) != 9 or fields[2] != "CDS":
                    continue
                a = _attributes(fields[8])
                for tx in (a.get("Parent") or a.get("transcript_id") or "").split(","):
                    tx = unquote(tx)
                    if tx in wanted:
                        contigs[tx].add(fields[0])
        needed = defaultdict(list)
        for pid, row in ids.items():
            tx = row["source_transcript_id"]
            if len(contigs[tx]) == 1:
                contig = next(iter(contigs[tx]))
                needed[contig].append(pid)
                queries[pid]["source_contig"] = contig
        for h, s in _unique_fasta(
            _locked_path(
                Path(pins["transcripts"]["path"]), pins["transcripts"]["sha256"]
            )
        ):
            for pid in needed.get(h.split()[0], ()):
                transcripts[pid] = s
    if queries.keys() != pep.keys():
        raise TwigError("Incomplete prepared peptide crosswalk")
    for name, seqs in [
        ("peptides.fa", pep),
        ("coding.fa", cds_seqs),
        ("transcripts.fa", transcripts),
    ]:
        _save_fasta(work / name, seqs)
    qc = prep.get("translation_qc")
    if not qc:
        raise TwigError("Reference review requires a prepare translation QC table")
    for row in _rows(_locked_path(prepared / qc["path"], qc["sha256"])):
        if row["protein_id"] in queries:
            item = queries[row["protein_id"]]
            item["source_pair"] = row["pair_consistency"]
            item["source_extraction"] = row["transcript_CDS_extraction"]
    if any("source_pair" not in r for r in queries.values()):
        raise TwigError("Missing source translation QC")
    return groups


def _search(work, files, args, *, index=None):
    tools = {}
    commands = []
    for key in ["diamond", "minimap2"]:
        binary = shutil.which(str(getattr(args, key, None) or key))
        if not binary:
            raise TwigError(f"Cannot locate {key}")
        tools[key] = str(Path(binary).resolve())

    def invoke(argv, outfile=None):
        commands.append(list(map(str, argv)))
        _atomic_json(work / "commands.json", commands)
        destination = work / (outfile or "tool.stdout")
        with (
            (work / "search.log").open("a") as log,
            destination.open("w" if outfile else "a") as out,
        ):
            subprocess.run(commands[-1], cwd=work, stdout=out, stderr=log, check=True)

    diamond, mini = tools["diamond"], tools["minimap2"]
    invoke([diamond, "version"], "diamond.version")
    invoke([mini, "--version"], "minimap2.version")
    if index is None:
        invoke(
            [
                diamond,
                "makedb",
                "--in",
                files["pep"],
                "-d",
                "reference",
                "--threads",
                args.threads,
            ]
        )
        invoke(
            [
                mini,
                "-x",
                "splice",
                "-t",
                args.threads,
                "-d",
                "reference.mmi",
                files["genome"],
            ]
        )
    database = index / "reference" if index else "reference"
    invoke(
        [
            diamond,
            "blastp",
            "-q",
            "peptides.fa",
            "-d",
            database,
            "-o",
            "hits.tsv",
            "--sensitive",
            "--evalue",
            "1e-8",
            "--max-target-seqs",
            "100",
            "--max-hsps",
            "1",
            *diamond_tmpdir(),
            "--threads",
            args.threads,
            "--outfmt",
            "6",
            *"qseqid sseqid pident qstart qend qlen sstart send slen bitscore evalue".split(),
            *(["cigar"] if index else []),
        ]
    )
    for kind in ["coding", "transcripts"]:
        if (work / (kind + ".fa")).stat().st_size:
            invoke(
                [
                    mini,
                    "-x",
                    "splice",
                    "--secondary=yes",
                    "-N",
                    "12",
                    "-c",
                    "-t",
                    args.threads,
                    index / "reference.mmi" if index else "reference.mmi",
                    kind + ".fa",
                ],
                kind + ".paf",
            )
        else:
            (work / (kind + ".paf")).touch()
    return {key: dict(path=p, sha256=_sha256(Path(p))) for key, p in tools.items()}


def _overlap(a, b):
    return max(0, min(a["aa_end"], b["aa_end"]) - max(a["aa_start"], b["aa_start"]))


def _propose(rows, transcript_taxa):
    """Test at most one hypothesis; peer vouchers remain independent for evaluation."""
    options = []
    for candidate in rows:
        if (
            candidate["disposition"] != "concordant_unique"
            or candidate["pre"] != "excluded"
            or candidate["parent_type"] != "assembler"
            or candidate["taxon"] not in transcript_taxa
        ):
            continue
        kept = [
            r
            for r in rows
            if r["taxon"] == candidate["taxon"]
            and r["pre"] == "retained"
            and r["disposition"] == "concordant_unique"
        ]
        parents = [r for r in kept if r["parent"] == candidate["parent"]]
        if len(parents) != 1:
            continue
        original = parents[0]
        if original["pid"] != candidate["isoform_winner"]:
            continue
        if candidate["gene"] != original["gene"]:
            peers = [
                r
                for r in kept
                if r["parent"] != candidate["parent"] and r["gene"] == candidate["gene"]
            ]
            overlap = [
                r
                for r in peers
                if r["protein"] == candidate["protein"]
                and _overlap(r, candidate)
                >= 0.5
                * min(
                    r["aa_end"] - r["aa_start"],
                    candidate["aa_end"] - candidate["aa_start"],
                )
            ]
            if (
                len(peers) == len(overlap) == 1
                and candidate["protein_scov"] - overlap[0]["protein_scov"] >= 0.1 - 1e-9
            ):
                options.append(
                    (
                        0,
                        candidate["pid"],
                        overlap[0]["pid"],
                        original["pid"],
                        "test_existing_parent",
                    )
                )
            elif not peers:
                options.append(
                    (1, candidate["pid"], "", original["pid"], "test_distinct_parent")
                )
        elif (
            original["protein"] == candidate["protein"]
            and candidate["protein_scov"] - original["protein_scov"] >= 0.1 - 1e-9
        ):
            options.append(
                (
                    2,
                    candidate["pid"],
                    original["pid"],
                    original["pid"],
                    "test_representative",
                )
            )
    return sorted(options)


def _fragment_pairs(rows):
    """Report complementary intervals as review observations without merging sequences."""
    for a, b in combinations(rows, 2):
        if (
            a["taxon"] != b["taxon"]
            or not a["parent"]
            or not b["parent"]
            or a["parent"] == b["parent"]
            or not a["source_contig"]
            or not b["source_contig"]
            or a["source_contig"] == b["source_contig"]
            or a["disposition"] != "concordant_unique"
            or b["disposition"] != "concordant_unique"
            or a["protein"] != b["protein"]
        ):
            continue
        x, y = a["aa_end"] - a["aa_start"], b["aa_end"] - b["aa_start"]
        overlap = _overlap(a, b)
        if (
            overlap <= 0.1 * min(x, y)
            and max(a["protein_scov"], b["protein_scov"]) < 0.8
            and (x + y - overlap) / a["aa_target_len"] >= 0.7
        ):
            yield dict(
                family=a["family"],
                taxon=a["taxon"],
                first=a["pid"],
                second=b["pid"],
                protein=a["protein"],
            )


def _trial(group, proposal, panel, policy, post_options, work, timeout, settings=None):
    _, pid, peer, original, kind = proposal
    root = work / "alternative"
    inputs = work / "trial-inputs" / group
    inputs.mkdir(parents=True)
    cds, parents = panel[group]
    rows = list(_rows(parents))
    by_id = {r["protein_id"]: r for r in rows}
    if kind == "test_representative":
        # Retain the full group in the primary handoff. Only this sensitivity
        # trial withdraws the original winner to test the alternative CDS.
        seqs = _fasta(cds)
        del seqs[original]
        rows = [r for r in rows if r["protein_id"] != original]
        cds = inputs / "input.cds.fa"
        _save_fasta(cds, seqs)
    elif kind == "test_existing_parent":
        by_id[pid]["gene_id"] = by_id[peer]["gene_id"]
    else:
        parent = by_id[pid]["gene_id"] + "__twig_review_" + pid
        if any(r["gene_id"] == parent for r in rows):
            raise TwigError("Review parent collides with an existing parent")
        by_id[pid]["gene_id"] = parent
    parent_path = inputs / "isoform-parents.tsv"
    _write_table(parent_path, rows, rows[0].keys())
    return _family(
        (group, (cds, parent_path)),
        root=root,
        policy=policy,
        post_options=post_options,
        timeout=timeout,
        settings=settings,
    )


def _review(args):
    if args.threads < 1 or args.timeout <= 0:
        raise TwigError("Threads and timeout must be positive")
    root = args.outdir.resolve()
    if root.exists():
        raise TwigError(f"Review output already exists: {root}")
    baseline = args.reference_baseline.resolve(strict=True)
    signature = json.loads((baseline / "run.json").read_text())["signature"]
    prepared = Path(signature["prepared"])
    prep = json.loads((prepared / "prepare.json").read_text())
    placement_only = getattr(args, "placements_only", False)
    reference_prep = getattr(args, "reference_prepared", None)
    ref = (
        json.loads((reference_prep / "prepare.json").read_text())
        if reference_prep
        else prep
    ).get("external_reference")
    if not ref:
        raise TwigError("Prepare with --external-reference before running the baseline")
    selected = getattr(args, "groups", None) or signature["groups"]
    if set(selected) - set(signature["groups"]):
        raise TwigError("Requested family is outside the alignment run")
    panel, policy, post_options, pin = _load_panel(
        Namespace(prepared=prepared, groups=selected), all_eligible=True
    )
    if pin != signature["selection_sha256"] or policy != signature["coverage"]:
        raise TwigError("Baseline family selection or coverage rule differs")
    # Placement-only uses checked baseline products without replaying its backends.
    for name, digest in () if placement_only else signature["code_and_tools"].items():
        path = (
            Path(sys.prefix) / "bin" / name.removeprefix("binary:")
            if name.startswith("binary:")
            else Path(__file__).resolve().parents[1] / name
        )
        _locked_path(path, digest)
    from twig.seqlab.frame_table import _baseline_frames, _export_baseline

    recs = _checked_baseline(baseline, panel)
    files = {
        k: _locked_path(Path(pin["path"]), pin["sha256"])
        for k, pin in ref["files"].items()
    }
    root.mkdir(parents=True)
    # Keep failed or interrupted trials and their tool logs inspectable. Only a
    # completed receipt identifies a review whose family decisions are final.
    receipt = dict(
        baseline_frames={
            g: pin
            for g, rec in recs.items()
            if (pin := _baseline_frames(baseline, g, rec))
        },
        rule_version="transcript-reference-1",
        status="running",
        reference=ref,
        prepared=str(prepared),
        prepared_sha256=_sha256(prepared / "prepare.json"),
        baseline=str(baseline),
        baseline_sha256=_sha256(baseline / "run.json"),
        automatic_promotion=False,
        placements_only=placement_only,
        family_receipts={
            g: _sha256(baseline / "twig-post" / g / "family.json") for g in recs
        },
    )
    _atomic_json(root / "review.json", receipt)
    try:
        catalog, bins, exons = _catalog(files)
        _write_table(
            root / "reference-models.tsv",
            catalog.values(),
            list(dict.fromkeys(key for row in catalog.values() for key in row)),
        )
        groups = _queries(prepared, prep, panel, recs, root)
        print(
            f"[locus-revise] Placing copies from {len(groups)} families on the "
            "external reference. Reusing the saved baseline alignments.",
            file=sys.stderr,
            flush=True,
        )
        receipt["tools"] = _search(root, files, args)
        hits = _proteins(root / "hits.tsv", catalog)
        coding = _genome(root / "coding.paf", bins)
        trans = _genome(root / "transcripts.paf", bins, coding=False)
        exceptions = {
            pid for pid, row in catalog.items() if row["status"] != "verified"
        }
        placements, proposals, fragments, results, copy_rows = [], [], [], [], []
        transcript_taxa = {
            t for t, k in prep["source_kind"].items() if k == "transcriptome"
        }
        for group, members in groups.items():
            for r in members:
                r.update(_evaluate(r["pid"], hits, coding, trans, exons, exceptions))
                if (
                    r["taxon"] in transcript_taxa
                    and r["disposition"] == "concordant_unique"
                    and (
                        r["source_pair"]
                        not in {"consistent", "consistent_under_convention"}
                        or r["source_extraction"]
                        not in {
                            "consistent",
                            "consistent_under_convention",
                            "unassessed",
                        }
                    )
                ):
                    r["disposition"] = "source_model_qc_issue"
            placements.extend(members)
            fragments.extend(_fragment_pairs(members))
            options = _propose(members, transcript_taxa)
            b = recs[group]["family"]
            for i, (_, p, peer, orig, kind) in enumerate(options):
                proposals.append(
                    dict(
                        family=group,
                        candidate=p,
                        comparison_peer=peer,
                        source_winner=orig,
                        hypothesis=kind,
                        attempted=not placement_only and i == 0 and b[1] == "completed",
                    )
                )
            before = {r["pid"] for r in members if r["post"] == "retained"}
            record = dict(
                family=group,
                baseline_status=b[1],
                baseline_coverage=b[2],
                baseline_tips=len(before),
                trial_status="no_proposal"
                if b[1] == "completed"
                else "baseline_incomplete",
                candidate="",
                comparison_peer="",
                candidate_retained="",
                alternative_coverage="",
                alternative_tips="",
                added="",
                lost="",
            )
            alternative_states = {}
            if placement_only:
                record["trial_status"] = "placements_only"
            elif options and b[1] == "completed":
                print(
                    f"[locus-revise] {group}: realigning to test {options[0][4]} "
                    f"for {options[0][1]}.",
                    file=sys.stderr,
                    flush=True,
                )
                alt, copies = _trial(
                    group,
                    options[0],
                    panel,
                    policy,
                    post_options,
                    root,
                    args.timeout,
                    signature.get("settings"),
                )
                alternative_states = {r[1]: r[4] for r in copies}
                _, pid, peer, _, _ = options[0]
                record.update(
                    trial_status=alt[1],
                    candidate=pid,
                    comparison_peer=peer,
                    alternative_coverage=alt[2],
                )
                if alt[1] == "completed":
                    after = {r[1] for r in copies if r[4] == "retained"}
                    record.update(
                        candidate_retained=pid in after,
                        alternative_tips=len(after),
                        added=",".join(sorted(after - before)),
                        lost=",".join(sorted(before - after)),
                    )
            for r in members:
                alt_state = (
                    alternative_states.get(r["pid"], "withdrawn_for_sensitivity")
                    if alternative_states
                    else "unassessed"
                )
                copy_rows.append(
                    dict(
                        family=group,
                        pid=r["pid"],
                        taxon=r["taxon"],
                        original_parent=r["parent"],
                        original_pre=r["pre"],
                        original_post=r["post"],
                        trial=record["trial_status"],
                        alternative_post=alt_state,
                        placement=r["disposition"],
                        reference_gene=r["gene"],
                    )
                )
            results.append(record)
        receipt["baseline_frames_sha256"] = _export_baseline(
            root, receipt["baseline_frames"]
        )
        _write_table(root / "placements.tsv", placements, placements[0].keys())
        _write_table(
            root / "proposals.tsv",
            proposals,
            [
                "family",
                "candidate",
                "comparison_peer",
                "source_winner",
                "hypothesis",
                "attempted",
            ],
        )
        _write_table(
            root / "fragments.tsv",
            fragments,
            ["family", "taxon", "first", "second", "protein"],
        )
        _write_table(root / "comparison.tsv", results, results[0].keys())
        _write_table(root / "copy-review.tsv", copy_rows, copy_rows[0].keys())
        receipt.update(
            status="completed",
            families=len(results),
            trials=sum(r["attempted"] for r in proposals),
            files={
                p.name: _sha256(p)
                for p in sorted(root.iterdir())
                if p.is_file() and p.name != "review.json"
            },
        )
    except Exception as exc:
        receipt.update(status="failed", error=str(exc))
        raise
    finally:
        _atomic_json(root / "review.json", receipt)
    print(f"Reviewed {len(results)} families in {root}")
    print(
        f"[locus-revise] Attempted {receipt['trials']} alternative alignments. "
        f"Compare candidate retention and coverage in {root / 'comparison.tsv'}. "
        "Gene-tree inference is a separate step.",
        file=sys.stderr,
    )
    return root
