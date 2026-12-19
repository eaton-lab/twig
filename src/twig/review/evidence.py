"""Bind the review to immutable alignment, tree and reference observations."""

import hashlib
import re
from argparse import Namespace
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.locus.annotation import _unique_fasta
from twig.review.junctions import _junction_index
from twig.review.pins import _digest as _digest
from twig.review.pins import _json, _pin, _stage_product
from twig.review.rescues import _attach_rescues
from twig.review.terminal import _terminal_evidence
from twig.review.trees import _screen, _tree, _view
from twig.seqlab.align_cds import _profile_records
from twig.seqlab.align_review import _checked, _index, _rows
from twig.seqlab.isoform_naming import _read_parent_map
from twig.seqlab.review_exceptions import _archived_parent_file, _run_exceptions
from twig.treelab.root_checks import _edges
from twig.treelab.tree_infer import _plan
from twig.utils import TwigError
from twig.utils.legacy import renamed
from twig.utils.legacy import DictReader


def _check(pins):
    for path, sha in pins.items():
        _checked(Path(path), sha)


def _placements(path, align_sha, pins):
    placed, hits, reference = defaultdict(dict), defaultdict(list), {}
    if not path:
        return placed, hits, reference
    if path.is_dir():
        path = path / "placements.tsv"
    receipt = path.with_name("review.json")
    expected = {}
    if receipt.is_file():
        info = _json(_pin(receipt, pins))
        if info.get("baseline_sha256") != align_sha:
            raise TwigError("Reference placements belong to a different alignment run")
        if info.get("status", "completed") != "completed":
            raise TwigError("Reference placement report is incomplete")
        expected = info["files"]
        reference = info.get("reference", {})
    for row in _rows(_pin(path, pins, expected.get(path.name)), "family pid assembly"):
        group, pid = row["family"], row["pid"]
        if pid in placed[group]:
            raise TwigError(f"Duplicate placement: {group}/{pid}")
        placed[group][pid] = row
    if "hits.tsv" in expected:
        fields = "query protein identity query_start query_end query_length subject_start subject_end subject_length bitscore evalue".split()
        with _pin(
            path.with_name("hits.tsv"), pins, expected["hits.tsv"]
        ).open() as stream:
            for hit in DictReader(stream, fieldnames=fields, delimiter="\t"):
                hits[hit.pop("query")].append(hit)
    return placed, hits, reference


def _source_parents(align, group, copies, pins):
    """Bind copy identity to the sample's archived parent map independently of external hits."""
    source_pins = {}
    path = _archived_parent_file(align, group, source_pins)
    for source, digest in source_pins.items():
        if pins.setdefault(str(source), digest) != digest:
            raise TwigError(
                f"{group}: parent evidence changed while loading the family"
            )
    if path is None:
        return {}
    result = {}
    for pid, (sample, contig, gene, kind) in _read_parent_map(path).items():
        if pid not in copies:
            continue
        if sample != copies[pid]["assembly"]:
            raise TwigError(
                f"{pid}: native parent map disagrees with the family roster"
            )
        result[pid] = dict(kind=kind, contig=contig, gene=gene)
    return result


def _markers(align, g, code, pins):
    receipt = align / "twig-post" / g / "family.json"
    data = defaultdict(dict)
    if not receipt.is_file():
        return data
    info = _json(_pin(receipt, pins))
    table = _stage_product(align, info["files"], g, "twig-post", "filtered.frames.tsv")
    if table:
        from twig.seqlab.frame_table import _frame_rows

        for pid, row in _frame_rows(_pin(table[0], pins, table[1])):
            data[pid]["Frame audit"] = row
    product = _stage_product(align, info["files"], g, "twig-align", "aligned.nt.fa")
    if product:
        source = _pin(product[0], pins, product[1])
        for pid, seq in _profile_records(source, aligned=True).items():
            data[pid]["CDS alignment"] = dict(
                path=str(source),
                frameshift_marker_columns=[
                    i + 1 for i, x in enumerate(seq) if x == "!"
                ],
            )
    for rel, sha in info["files"].items():
        file = Path(rel)
        if file.name == "aligned.nt.fa.engine.json" and ".provenance" not in rel:
            receipt = _json(_pin(align / file, pins, sha))
            if receipt.get("used") == "core-first":
                for header, placement in receipt["placements"].items():
                    data[header.split()[0]]["Core alignment"] = dict(
                        placement=placement,
                        settings=receipt["core_first"],
                        flags=receipt["flags"][header],
                    )
        if file.name.endswith(".trimmed.mask"):
            source = _pin(align / file, pins, sha)
            for header, seq in _unique_fasta(source):
                data[header.split()[0]]["MACSE pre-trim mask"] = dict(
                    path=str(source),
                    coordinate_system="1-based inclusive mask-record positions",
                    lowercase_spans=[
                        [m.start() + 1, m.end()] for m in re.finditer("[a-z]+", seq)
                    ],
                )
        if file.name == "inputs.json":
            spec = _json(_pin(align / file, pins, sha))
            source = _pin(spec["cds"], pins, info["inputs"]["cds_sha256"])
            for pid, seq in _profile_records(source, aligned=False).items():
                stops = [
                    i + 1
                    for i in range(0, len(seq) - 2, 3)
                    if seq[i : i + 3] in {"TAG", "TGA", "TAA"} and i + 3 < len(seq)
                ]
                data[pid]["Original CDS"] = dict(
                    path=str(source),
                    unambiguous_sha256=hashlib.sha256(seq.encode()).hexdigest()
                    if set(seq) <= set("ACGT")
                    else None,
                    length=len(seq),
                    trailing_bases=len(seq) % 3,
                    internal_stop_starts=stops if code == 1 else "unassessed",
                    translation_table=code,
                    frame="annotated CDS starting at base 1",
                    frameshifts="unassessed",
                )
        if file.name.endswith(".homolog-blocks.json") and ".provenance" not in rel:
            source = _pin(align / file, pins, sha)
            evidence = _json(source)
            for header, row in evidence["sequences"].items():
                data[header.split()[0]]["Homolog-block trimming"] = dict(
                    path=str(source),
                    coordinate_system=evidence["coordinates"],
                    masked=row["masked"],
                    flags=row["flags"],
                    genome_review_intervals=row.get("genome_review_intervals", []),
                    terminal_review_intervals=row.get("terminal_review_intervals"),
                    internal_review_intervals=row.get("internal_review_intervals"),
                    interval_decisions=row.get("fragment_review"),
                    supported_nt=row["supported_nt"],
                    external_reference_nt=row["reference_nt"],
                )
        if file.name.endswith(".trim_info") and ".provenance" not in rel:
            source = _pin(align / file, pins, sha)
            with source.open() as stream:
                for row in DictReader(stream, delimiter=";"):
                    data[row["seqName"]]["Pre-alignment trimming"] = dict(
                        path=str(source), **row
                    )
    return data


def _tree_evidence(args, row, roster, sha, pins, species, roots):
    folder = args.trees
    path = _pin(folder / row["tree"], pins, row["tree_sha256"])
    original = _tree(path)
    if (
        row["alignment_sha256"] != sha
        or set(original.get_tip_labels()) != roster.keys()
    ):
        raise TwigError(f"Tree and reviewed alignment differ: {path}")
    data = dict(
        original=_view(original),
        newick=path.read_text(),
        screen={"status": "unassessed"},
    )
    group = row["orthogroup"]
    if group in roots:
        rooted = _pin(
            args.roots / group / "rooted.nwk", pins, roots[group]["rooted_tree_sha256"]
        )
        root_tree = _tree(rooted)
        scores = _json(_pin(args.roots / roots[group]["root_evidence"], pins))
        if (
            _edges(root_tree) != _edges(original)
            or sorted(scores["tips"]) != sorted(roster)
            or scores["tied_optima"] != roots[group]["root_optima"]
        ):
            raise TwigError(f"{group}: reconciliation differs from original tree")
        data.update(rooted=_view(root_tree), root_scores=scores)
    boot, aliases = path.with_name("ml.ufboot"), path.with_name("tip-map.json")
    missing = [
        label
        for label, present in (
            ("species tree", species is not None),
            ("bootstrap replicates", boot.is_file()),
            ("bootstrap tip map", aliases.is_file()),
        )
        if not present
    ]
    if missing:
        data["screen"]["missing"] = missing
    else:
        command = _json(_pin(path.with_name("command.json"), pins))
        if command["alignment_sha256"] != sha:
            raise TwigError(f"{group}: bootstrap alignment checksum differs")
        data["screen"] = _screen(
            original,
            species,
            roster,
            _pin(boot, pins),
            _json(_pin(aliases, pins, command["tip_map_sha256"])),
            args.min_ufboot,
        )
    return data


def _root_partition(tree):
    """Compare rooted topologies even if equivalent Newicks rotate children."""
    return {frozenset(n.get_leaf_names()) for n in tree}


def _build(args):
    align, worksheet = args.align.resolve(), args.worksheet.resolve()
    pins = {}
    junctions = _junction_index(
        getattr(args, "splice_junctions", None), args.session, pins
    )
    issued = _json(_pin(worksheet.with_name("issued.json"), pins))
    for path, sha in issued["sources"].items():
        _pin(path, pins, sha)
    for name, sha in issued["project"].items():
        _pin(align / name, pins, sha)
    exceptions = defaultdict(list)
    for row in _rows(_pin(worksheet, pins), "orthogroup protein_id trigger"):
        exceptions[row["orthogroup"]].append(row)
    policy = renamed(_json(_pin(align / "run.json", pins))["signature"]["coverage"])
    if "min_samples" not in policy and not policy.get("coverage_groups"):
        raise TwigError("The study assembly-coverage policy is missing")
    placed, hits, ref = _placements(
        args.placements, pins[str(align / "run.json")], pins
    )
    species = _tree(_pin(args.species_tree, pins)) if args.species_tree else None
    if species is not None and args.outgroup:
        if args.outgroup not in species.get_tip_labels():
            raise TwigError("Outgroup must exactly match a species-tree tip")
        species = species.unroot().root(args.outgroup)
    trees = (
        _index(
            _rows(
                _pin(args.trees / "trees.tsv", pins),
                "orthogroup alignment_sha256 tree_sha256 tree status",
            ),
            "orthogroup",
        )
        if args.trees
        else {}
    )
    roots = {}
    if args.roots:
        meta = _json(_pin(args.roots / "run.json", pins))
        species_path = args.roots / "species.nwk"
        if (
            args.species_tree
            and species_path.is_file()
            and _root_partition(_tree(_pin(species_path, pins)))
            != _root_partition(species)
        ):
            raise TwigError("Reconciliation species topology or outgroup root differs")
        roots = meta["families"]
    families = {}
    with TemporaryDirectory(dir=args.session) as temp:
        base = Path(temp) / "baseline"
        _run_exceptions(
            Namespace(
                align=align,
                exceptions=worksheet,
                output=base,
                retained_copy_review=None,
                candidates=None,
                copy_evidence=None,
                flag_family=None,
                write_exceptions=False,
            )
        )
        table, copies, _ = _plan(base)
        for group, family in table.items():
            if not re.fullmatch(r"[A-Za-z0-9_.-]+", group) or group in {".", ".."}:
                raise TwigError(f"Invalid family identifier: {group}")
            source = family["selected_source"]
            seqs = {}
            if source:
                path = _pin(source, pins, family["sha256"])
                seqs = _profile_records(path, aligned=True)
            roster = {
                p: r["assembly"]
                for p, r in copies[group].items()
                if r["tree_included"] == "True"
            }
            if set(seqs) != roster.keys():
                raise TwigError(f"{group}: membership mismatch")
            placements = placed[group]
            if any(
                p not in copies[group] or v["assembly"] != copies[group][p]["assembly"]
                for p, v in placements.items()
            ):
                raise TwigError(f"{group}: unknown reference placement")
            tree = None
            if trees.get(group, {}).get("status") == "completed" and source:
                tree = _tree_evidence(
                    args, trees[group], roster, family["sha256"], pins, species, roots
                )
            receipt = align / "twig-post" / group / "family.json"
            terminal = (
                _terminal_evidence(
                    align,
                    _json(_pin(receipt, pins)),
                    copies[group],
                    pins,
                    detail=True,
                    junctions=junctions,
                )
                if receipt.is_file()
                else None
            )
            families[group] = dict(
                family=family,
                copies=copies[group],
                source_parents=_source_parents(align, group, copies[group], pins),
                seqs=seqs,
                tree=tree,
                exceptions=exceptions[group],
                markers=_markers(align, group, args.genetic_code, pins),
                terminal_intervals=terminal,
                placements=placements,
                hits={p: hits[p] for p in placements if p in hits},
            )
    # The manual queue and the headless report use the same advisory classifier.
    fits = {}
    if args.trees:
        selected = {
            g
            for g, item in families.items()
            if item["family"]["decision"] == "alternative" and item["tree"]
        }
        if selected:
            fits[args.trees.resolve()] = selected
    for source in getattr(args, "rescue_trees", None) or ():
        fits[source.resolve()] = set(families)
    diagnostics = {p.resolve() for p in (getattr(args, "rescue_trees", None) or ())}
    for source, groups in fits.items():
        _attach_rescues(
            families, source, pins, _pin, groups, diagnostic=source in diagnostics
        )
    bundle = dict(
        schema=1,
        policy=policy,
        outgroup=args.outgroup,
        species=_view(species) if species is not None else None,
        species_newick=species.write() if species is not None else None,
        reference=ref,
        threshold=args.min_ufboot,
        pins=pins,
        families=families,
    )
    return bundle
