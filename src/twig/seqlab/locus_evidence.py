"""Bind native and projected locus evidence to immutable prepared family rosters."""

import csv
import json
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from loguru import logger

from twig.locus.annotation import _unique_fasta
from twig.seqlab.copy_switch import _screen
from twig.seqlab.family_workflow import _locked_path
from twig.seqlab.isoform_naming import _read_parent_map
from twig.seqlab.orthogroup_cds import GROUP_LABEL
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file
from twig.utils.legacy import upgrade_receipt


def _discover(prepared, explicit=None):
    """Use only a declared map, refusing unfinished results instead of silently losing evidence."""
    if explicit or not prepared:
        return explicit
    receipt = Path(prepared) / "prepare.json"
    if not receipt.is_file():
        return None
    try:
        target = json.loads(receipt.read_text()).get("automatic_mapping")
    except (OSError, ValueError) as error:
        raise TwigError(f"Cannot read {receipt}: {error}") from error
    if not target:
        return None
    if target != "reference-map":
        raise TwigError(f"Invalid automatic mapping path in {receipt}")
    directory = receipt.parent / target
    if not (directory / "map.json").is_file():
        raise TwigError(
            f"Incomplete automatic reference map in {directory}. Finish mapping before proceeding."
        )
    logger.info("Using prepared reference placements from {}", directory)
    return directory


def _read_map(directory, prepared, groups):
    path = Path(directory).resolve() / "map.json"
    if not path.is_file():
        raise TwigError(f"Missing completed reference map at {path}")
    data = json.loads(path.read_text())
    if data.get("format") != "twig-reference-map-v1" or data[
        "prepared_sha256"
    ] != digest_file(prepared / "prepare.json"):
        raise TwigError("Reference map is incompatible with this prepared project")
    _locked_path(path.parent / "mapping-plan.json", data["plan_sha256"])
    index = _locked_path(path.parent / "index/index.json", data["index"])
    for name, sha in json.loads(index.read_text())["files"].items():
        if name in {"correspondence.tsv", "relationships.tsv"}:
            _locked_path(index.parent / name, sha)
    _locked_path(path.parent / "assignments.tsv", data["assignments"])
    if any(not GROUP_LABEL.fullmatch(g) for g in data["families"]):
        raise TwigError("Invalid family ID in reference map")
    if missing := set(groups) - data["families"].keys():
        raise TwigError(
            f"Missing reference placements for {len(missing)} families including {min(missing)}"
        )
    return dict(directory=str(path.parent), sha256=digest_file(path)), data["families"]


def _mapped(directory, pins, g):
    path = _locked_path(Path(directory) / "families" / f"{g}.json", pins[g])
    family = json.loads(path.read_text())
    if family["parent"] != g:
        raise TwigError(f"{g}: incorrect reference map family")
    return family["records"]


def _combine(records, native):
    """Attach native groups through unambiguous one-to-one correspondences only."""
    links = defaultdict(set)
    inverse = defaultdict(set)
    parents = defaultdict(set)
    for pid, r in records.items():
        locus = native.get(pid)
        r["native_group"] = locus or ""
        if r["parent_type"] == "gff" and r["parent"] and r["copy"]:
            parents[r["assembly"], r["contig"], r["parent"]].add(r["copy"])
    for r in records.values():
        # Two isoforms from a single verified native gene cannot establish
        # distinct links between conserved neighborhoods and projected copies.
        locus = r["native_group"]
        if (
            r["parent_type"] == "gff"
            and len(parents[r["assembly"], r["contig"], r["parent"]]) > 1
        ):
            r["flags"].append("native_parent_conflict")
            r.update(copy="", support="review", rank=0)
        elif locus and r["copy"]:
            links[locus].add(r["copy"])
            inverse[r["copy"]].add(locus)
    for r in records.values():
        locus = r["native_group"]
        if "native_parent_conflict" in r["flags"]:
            continue
        if locus:
            if {"source_model_qc_issue", "multi_gene_span"} & set(r["flags"]):
                r.update(copy="", support="review", rank=-1)
                continue
            if not links[locus]:
                r["copy"] = "native/" + locus
            elif len(links[locus]) == 1 and len(inverse[next(iter(links[locus]))]) == 1:
                r["copy"] = next(iter(links[locus]))
            else:
                # A shared projected target must not join two native paralogs.
                r["copy"] = "native/" + locus
                r["flags"].append("native_projection_conflict")
        elif len(inverse[r["copy"]]) > 1 or any(
            len(links[k]) > 1 for k in inverse[r["copy"]]
        ):
            r.update(copy="", support="review", rank=0)
            r["flags"].append("ambiguous_native_group")


def _native_rows(seqs, parents):
    entries = _read_parent_map(parents) if parents else {}
    records = {}
    for pid in seqs:
        assembly, contig, gene, kind = entries.get(
            pid, (pid.partition("__")[0], "", "", "")
        )
        records[pid] = dict(
            assembly=assembly,
            parent=gene,
            contig=contig,
            parent_type=kind,
            support="native" if gene and kind == "gff" else "unresolved",
            placements={},
            rank=0,
            flags=[],
            protect="",
            copy="",
        )
    return records


def _freeze(
    root, prepared, panel, policy, directory, split, *, retry=None, core_first=None
):
    """Freeze family-specific evidence and candidate subsets without changing PREP."""
    prepared = prepared.resolve()
    meta = upgrade_receipt(json.loads((prepared / "prepare.json").read_text()))
    mapping, pins = _read_map(directory, prepared, panel) if directory else (None, {})
    guides = {}
    if meta.get("neighborhoods", {}).get("format") == "twig-neighborhoods-v1":
        from twig.seqlab.neighborhood_guides import _native_guides

        _, guides = _native_guides(prepared, panel, policy, None)
    if not directory and not guides:
        raise TwigError(
            "--split-copies needs supported native neighborhoods or --reference-map"
        )
    data = dict(
        prepared_sha256=digest_file(prepared / "prepare.json"),
        reference_map=mapping,
        split=split,
        groups={},
    )
    if core_first:
        data["core_first"] = core_first
    dest = root / "locus-inputs"
    with TemporaryDirectory(dir=root) as work:
        folder = Path(work) / "inputs"
        folder.mkdir()
        holds = warnings = 0
        with (
            (folder / "copy-assignments.tsv").open("w") as stream,
            (folder / "copy-switches.tsv").open("w") as audit,
        ):
            switches = csv.writer(audit, delimiter="\t", lineterminator="\n")
            switches.writerow(
                "parent orthogroup protein_id assembly parent_id assigned_copy action left_copy left_start left_end right_copy right_start right_end shared_start blocks".split()
            )
            report = csv.writer(stream, delimiter="\t", lineterminator="\n")
            report.writerow(
                [
                    "parent",
                    "protein_id",
                    "candidate_copy",
                    "native_group",
                    "alignment",
                    "support",
                    "flags",
                ]
            )
            for g, (cds, parents) in panel.items():
                seqs = {h.split()[0]: s for h, s in _unique_fasta(cds)}
                rows = (
                    _mapped(directory, pins, g)
                    if directory
                    else _native_rows(seqs, parents)
                )
                if rows.keys() != seqs.keys():
                    raise TwigError(f"{g}: projected roster differs from prepared CDS")
                _combine(rows, guides.get(g, {}).get("child", {}))
                # Keep the competing copy available even when children will
                # subsequently be aligned in different Slurm tasks.
                findings = _screen(seqs, rows, meta, policy)
                labels = sorted({r["copy"] for r in rows.values() if r["copy"]})
                children = {key: f"{g}.{i}" for i, key in enumerate(labels, 1)}
                inputs = defaultdict(dict)
                for p, r in rows.items():
                    group = children.get(r["copy"], "") if split else g
                    if p in findings:
                        hit = findings[p]
                        r["copy_switch"] = hit
                        r["flags"].append("copy_switch_" + hit["action"])
                        if group and (not retry or group in retry):
                            holds += hit["action"] == "hold"
                            warnings += hit["action"] == "review"
                            switches.writerow(
                                [
                                    g,
                                    group,
                                    p,
                                    r["assembly"],
                                    r["parent"],
                                    r["copy"],
                                    hit["action"],
                                    *(
                                        hit[side][key]
                                        for side in ("left", "right")
                                        for key in ("copy", "start", "end")
                                    ),
                                    hit["shared_start"],
                                    hit["blocks"],
                                ]
                            )
                    report.writerow(
                        [
                            g,
                            p,
                            r["copy"],
                            r["native_group"],
                            group if not retry or group in retry else "",
                            r["support"],
                            ",".join(r["flags"]),
                        ]
                    )
                    if group and (not retry or group in retry):
                        inputs[group][p] = r
                for child, members in inputs.items():
                    if child in data["groups"] or (
                        split and (prepared / "orthogroups" / child).exists()
                    ):
                        raise TwigError(f"Candidate copy ID collision: {child}")
                    d = folder / child
                    d.mkdir()
                    path = d / "evidence.json"
                    body = dict(parent=g, records=members)
                    if core_first:
                        body["core_first"] = core_first
                    _atomic_json(path, body)
                    entry = dict(parent=g, sha256=digest_file(path))
                    if split:
                        with (d / "input.cds.fa").open("w") as f:
                            for pid in members:
                                f.write(f">{pid}\n{seqs[pid]}\n")
                        entry["cds_sha256"] = digest_file(d / "input.cds.fa")
                    data["groups"][child] = entry
        data["assignments_sha256"] = digest_file(folder / "copy-assignments.tsv")
        data["switches_sha256"] = digest_file(folder / "copy-switches.tsv")
        if retry and data["groups"] != retry:
            raise TwigError("Candidate evidence changed since the source alignment")
        if not dest.exists():
            folder.rename(dest)
        _locked_path(dest / "copy-assignments.tsv", data["assignments_sha256"])
        _locked_path(dest / "copy-switches.tsv", data["switches_sha256"])
    if holds or warnings:
        logger.info(
            "Copy switches among input isoforms | {:,} flagged for withholding | {:,} for review | {}",
            holds,
            warnings,
            dest / "copy-switches.tsv",
        )
    if not data["groups"]:
        raise TwigError(f"No supported copies. See {dest / 'copy-assignments.tsv'}")
    logger.info(
        "Verified locus evidence for {:,} alignment groups from {:,} parents",
        len(data["groups"]),
        len(panel),
    )
    return _frozen_panel(root, data, panel, data["groups"]), data


def _frozen_panel(root, data, panel, groups):
    result = {}
    for g in groups:
        entry = data["groups"][g]
        folder = root / "locus-inputs" / g
        _locked_path(folder / "evidence.json", entry["sha256"])
        cds, parents = panel[entry["parent"]]
        if data["split"]:
            cds = _locked_path(folder / "input.cds.fa", entry["cds_sha256"])
        result[g] = cds, parents
    return result


def _original_groups(data, groups):
    if not data:
        return groups
    return list(dict.fromkeys(data["groups"][g]["parent"] for g in groups))


def _compare_partitions(args, out, grid, ids, parents):
    """Measure projected copy mixing separately from native synteny scores."""
    import numpy as np

    directory = args.reference_map.resolve()
    pin, files = _read_map(directory, args.prepared, ())
    index = {p: i for i, (_, p) in enumerate(ids)}
    labels = {
        r["inflation"]: np.load(
            out / f"{r['inflation']}.npy", mmap_mode="r", allow_pickle=False
        )
        for r in grid
    }
    path = out / "projected-copies.tsv"
    with path.open("w") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "family",
                "inflation",
                "assigned_proteins",
                "unresolved_proteins",
                "candidate_copies",
                "mixed_clusters",
                "fragmented_copies",
            ]
        )
        for g in files:
            rows = _mapped(directory, files, g)
            if any(
                p not in index
                or parents[index[p]] != g
                or ids[index[p]][0] != r["assembly"]
                for p, r in rows.items()
            ):
                raise TwigError(f"{g}: inconsistent projected family in refinement")
            assigned = [(index[p], r["copy"]) for p, r in rows.items() if r["copy"]]
            for value, partition in labels.items():
                clusters, copies = defaultdict(set), defaultdict(set)
                for i, copy in assigned:
                    cluster = int(partition[i])
                    clusters[cluster].add(copy)
                    copies[copy].add(cluster)
                writer.writerow(
                    [
                        g,
                        value,
                        len(assigned),
                        len(rows) - len(assigned),
                        len(copies),
                        sum(len(c) > 1 for c in clusters.values()),
                        sum(len(c) > 1 for c in copies.values()),
                    ]
                )
    return dict(pin, report_sha256=digest_file(path))
