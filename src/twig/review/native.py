"""Build and bind advisory native neighborhood evidence for identical alignment rows."""

from collections import defaultdict
from itertools import combinations
from pathlib import Path
from shutil import which

from twig.review.evidence import _source_parents
from twig.review.native_flanks import _compare
from twig.review.native_windows import _collect
from twig.review.pins import _json, _pin
from twig.seqlab.orthogroup_cds import GROUP_LABEL
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json
from twig.utils.legacy import upgrade_receipt


def _build_neighborhoods(args):
    """Screen cross-contig ties in finished alignments and publish a read-only review report."""
    from twig.review.live import _family

    align = args.align.resolve()
    signature = _json(align / "run.json")["signature"]
    pins = {}
    prepared = _pin(
        Path(signature["prepared"]) / "prepare.json",
        pins,
        signature.get("code_and_tools", {}).get("reference_context"),
    )
    from twig.review.phased import _phase_candidates, _phase_evidence

    bundle = upgrade_receipt(_json(prepared))
    samples = bundle["assemblies"]
    phase_pairs = {}
    groups = sorted(set(args.groups or signature["groups"]))
    if set(groups) - set(signature["groups"]) or any(
        not GROUP_LABEL.fullmatch(g) for g in groups
    ):
        raise TwigError("Choose families from this alignment project")
    pairs = defaultdict(list)
    families = {}
    for g in groups:
        receipt = align / "twig-post" / g / "family.json"
        if not receipt.exists():
            if args.groups:
                raise TwigError(f"{g}: alignment receipt is pending")
            continue
        item, evidence = _family(align, g, signature["coverage"])
        if not item["seqs"]:
            continue
        parents = _source_parents(align, g, item["copies"], evidence)
        if bundle.get("assembly_identities"):
            partners = list(
                _phase_candidates(
                    bundle["assembly_identities"],
                    {p: v for p, v in parents.items() if p in item["seqs"]},
                )
            )
            if partners:
                phase_pairs[g] = partners
                families[g] = dict(
                    receipt=evidence[str(receipt)],
                    pairs=[],
                    phased=partners,
                    prepare_sha256=pins[str(prepared)],
                )
        bins = defaultdict(list)
        for p, seq in item["seqs"].items():
            parent = parents.get(p, {})
            if (
                parent.get("kind") == "gff"
                and parent.get("contig")
                and parent.get("gene")
            ):
                bins[item["copies"][p]["assembly"], seq].append(p)
        for (sample, _), copies in bins.items():
            for a, b in combinations(sorted(copies), 2):
                x, y = parents[a], parents[b]
                if x["contig"] == y["contig"]:
                    continue
                pairs[sample].append(
                    dict(
                        family=g,
                        copies=[a, b],
                        contig_a=x["contig"],
                        gene_a=x["gene"],
                        contig_b=y["contig"],
                        gene_b=y["gene"],
                    )
                )
                families.setdefault(g, dict(receipt=evidence[str(receipt)], pairs=[]))
    if any(not which(tool) for tool in ("blastn", "blastp")) and pairs:
        raise TwigError(
            "Native neighborhood comparisons require blastn and blastp on PATH"
        )
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    _phase_evidence(bundle, phase_pairs)
    number = 0
    for sample, rows in sorted(pairs.items()):
        sample_files = samples.get(sample, {})
        usable = all(
            isinstance(sample_files.get(k), dict) and sample_files[k].get("sha256")
            for k in ("genome", "gff")
        )
        windows = _collect(sample_files, rows) if usable else {}
        for row in rows:
            number += 1
            a, b = (windows.get((row["contig_" + s], row["gene_" + s])) for s in "ab")
            result = dict(
                result="Native genome or GFF evidence unavailable",
                loci=[],
                flanks={},
                neighbors=[],
            )
            if a and b:
                path = out / f"pair-{number:05d}"
                path.mkdir()
                result = _compare(path, a, b)
            families[row["family"]]["pairs"].append(
                dict(**result, copies=row["copies"], assembly=sample)
            )
    path = out / "neighborhoods.json"
    _atomic_json(
        path,
        dict(
            schema="twig.native-neighborhoods.v1",
            prepared_sha256=pins[str(prepared)],
            families=families,
        ),
    )
    return path


def _read_neighborhoods(path, pins):
    if not path:
        return {}
    path = Path(path)
    doc = _json(_pin(path / "neighborhoods.json" if path.is_dir() else path, pins))
    if doc.get("schema") != "twig.native-neighborhoods.v1" or not isinstance(
        doc.get("families"), dict
    ):
        raise TwigError(f"Invalid native neighborhood report: {path}")
    return doc["families"]


def _bound_neighborhoods(record, receipt, item):
    """Reject stale alignments and evidence attached to the wrong copies or loci."""
    if record["receipt"] != receipt:
        raise TwigError("Native neighborhoods belong to a different family receipt")
    for pair in record.get("phased", []):
        for sample, (contig, gene), members in zip(
            pair.get("assemblies", pair.get("samples")),
            pair["loci"],
            pair["copies"],
            strict=True,
        ):
            for p in members:
                parent = item["source_parents"].get(p, {})
                if (
                    p not in item["seqs"]
                    or item["copies"][p]["assembly"] != sample
                    or parent.get("kind") != "gff"
                    or parent.get("contig") != contig
                    or parent.get("gene") != gene
                ):
                    raise TwigError(
                        "Phased evidence differs from the native parent map"
                    )
    for pair in record["pairs"]:
        a, b = pair["copies"]
        if a == b or a not in item["seqs"] or item["seqs"].get(b) != item["seqs"][a]:
            raise TwigError("Native neighborhood copies are no longer tied")
        parents = [item["source_parents"].get(p, {}) for p in (a, b)]
        if (
            any(
                item["copies"][p]["assembly"]
                != pair.get("assembly", pair.get("sample"))
                for p in (a, b)
            )
            or any(
                x.get("kind") != "gff" or not x.get("gene") or not x.get("contig")
                for x in parents
            )
            or parents[0]["contig"] == parents[1]["contig"]
        ):
            raise TwigError(
                "Native neighborhood pair differs from its pinned parent map"
            )
        if pair["loci"] and (
            len(pair["loci"]) != 2
            or any(
                locus[k] != parent[k]
                for locus, parent in zip(pair["loci"], parents)
                for k in ("gene", "contig")
            )
        ):
            raise TwigError(
                "Native neighborhood coordinates differ from the parent map"
            )
    return record["pairs"]
