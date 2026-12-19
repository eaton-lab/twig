"""Compare DNA boundaries and gene trees using a completed neighborhood receipt."""

import hashlib
import json
import shutil
import subprocess
from pathlib import Path

from twig.hgt.block_dna import _dna
from twig.hgt.block_trees import _neighbor_trees
from twig.hgt.hgt_evidence import _table
from twig.hgt.neighborhood import _maps, _windows
from twig.hgt.progress import _phase
from twig.seqlab.prepare import _read_samples
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file
from twig.utils.legacy import DictReader


def _checked(path, receipt, key):
    p = path / key
    if (
        key not in receipt["checksums"]
        or not p.is_file()
        or digest_file(p) != receipt["checksums"][key]
    ):
        raise TwigError(f"Missing or changed neighborhood evidence: {p}")
    return p


def _rows(path):
    with path.open() as stream:
        return list(DictReader(stream, delimiter="\t"))


def _load(args, samples, root):
    """Verify the prior interval and recover both anchor genes in source orientation."""
    prior = args.compare_block.resolve()
    try:
        receipt = json.loads((prior / "run.json").read_text())
    except (OSError, ValueError) as exc:
        raise TwigError(
            f"Cannot read completed neighborhood receipt: {prior}/run.json"
        ) from exc
    if not isinstance(receipt, dict) or not isinstance(receipt.get("checksums"), dict):
        raise TwigError(f"Invalid neighborhood checksums in {prior}/run.json")

    def check(key):
        return _checked(prior, receipt, key)

    rows = [
        r
        for r in _rows(check("intervals.tsv"))
        if r["neighborhood"] == args.neighborhood
    ]
    if not rows or len({r["assembly"] for r in rows}) != len(rows):
        raise TwigError("Missing or ambiguous neighborhood label")
    genes = [
        r for r in _rows(check("genes.tsv")) if r["neighborhood"] == args.neighborhood
    ]
    windows = {}
    for r in rows:
        if r["anchor_status"] != "resolved":
            continue
        t = r["assembly"]
        if t not in samples or "genome" not in samples[t][0]:
            raise TwigError(f"{t}: missing resolved sample or genome")
        lo, hi = int(r["start1"]), int(r["end1"])
        h = _rows(check(f"{t}/protein-hits.tsv"))
        anchors = {
            v["gene"]: (int(v["start1"]), int(v["end1"]))
            for v in h
            if v["contig"] == r["contig"]
            and v["gene"] in {r["left_gene"], r["right_gene"]}
        }
        if set(anchors) != {r["left_gene"], r["right_gene"]}:
            raise TwigError(f"{t}: missing coordinates for bounding genes")
        start = min(a[0] for a in anchors.values())
        end = max(a[1] for a in anchors.values())
        seq = _windows(samples[t][0]["genome"], {"window": (r["contig"], start, end)})[
            "window"
        ]
        if (
            hashlib.sha256(seq[lo - start : hi - start + 1].encode()).hexdigest()
            != r["window_sha256"]
        ):
            raise TwigError(f"{t}: genome differs from the anchored DNA")
        if r["orientation"] == "-":
            seq = seq.translate(str.maketrans("ACGTRYMKBDHVWSN", "TGCAYRKMVHDBWSN"))[
                ::-1
            ]
        fasta = root / (t + ".fa")
        fasta.write_text(f">{t}\n{seq}\n")
        windows[t] = dict(
            assembly=t,
            contig=r["contig"],
            lo=start,
            hi=end,
            orientation=r["orientation"],
            inner_start1=lo,
            inner_end1=hi,
            fasta=fasta,
        )
        focal = set(r["annotated_focal_genes"].split(","))
        for g in genes:
            if g["assembly"] == t:
                g["role"] = "focal" if g["gene"] in focal else "neighbor"
        for flank in ("left", "right"):
            gene = r[flank + "_gene"]
            match = next(
                v for v in h if v["gene"] == gene and v["contig"] == r["contig"]
            )
            genes.append(
                dict(
                    neighborhood=args.neighborhood,
                    assembly=t,
                    gene=gene,
                    role=flank + "_anchor",
                    feature="gene",
                    name="",
                    overlaps_boundary=0,
                    **{k: match[k] for k in ("contig", "start1", "end1", "strand")},
                )
            )
    if len(windows) < 2:
        raise TwigError("At least two resolved neighborhood windows are required")
    _table(
        root / "windows.tsv",
        "assembly contig lo hi orientation inner_start1 inner_end1 fasta",
        windows.values(),
    )
    _table(
        root / "models.tsv",
        "neighborhood assembly contig start1 end1 strand gene feature name overlaps_boundary role",
        genes,
    )
    _table(
        root / "brackets.tsv",
        "assembly anchor_status focal_evidence",
        [
            {k: r[k] for k in ("assembly", "anchor_status", "focal_evidence")}
            for r in rows
        ],
    )
    return windows, genes


def _compare_block(args):
    """Run DNA and protein comparisons separately and checksum a completed review."""
    from twig.hgt.block_report import _report
    from twig.hgt.iq_validation import _binary, _validate

    if (
        not args.neighborhood
        or not args.affinity_assembly
        or args.copies_per_assembly < 1
    ):
        raise TwigError(
            "Block comparison needs --neighborhood, --affinity-assembly and a positive copy limit"
        )
    if getattr(args, "validate_iqtree", None):
        _binary(args)  # Fail before starting genomic searches.
    samples = _read_samples(args.samples)
    if args.affinity_assembly not in samples:
        raise TwigError("Affinity assembly is absent from the samples manifest")
    for t, (files, _) in samples.items():
        if "pep" not in files or not _maps(args.parent_maps, t):
            raise TwigError(
                f"{t}: supply a proteome and a parent map for the block comparison"
            )
    for tool in ("blastn", "diamond", "mafft", "FastTree"):
        if not shutil.which(tool):
            raise TwigError(f"Block comparison requires {tool} on PATH")
    root = args.output.resolve()
    if root.exists():
        raise TwigError(f"Choose a new output directory: {root}")
    root.mkdir(parents=True)
    with _phase(root, "verify anchor windows"):
        windows, genes = _load(args, samples, root)
    with _phase(root, "compare genomic DNA", windows=len(windows)):
        bounds, segments = _dna(root, windows, genes)
    trees = _neighbor_trees(args, root, samples, genes)
    validation = _validate(root, trees, args)
    with _phase(
        root,
        "render block report",
        queries=len(trees),
        trees=sum(bool(r["tree"]) for r in trees),
    ):
        _report(
            root, args, windows, genes, bounds, segments, trees, validation=validation
        )
    versions = {}
    for cmd in (
        ["diamond", "version"],
        ["blastn", "-version"],
        ["mafft", "--version"],
        ["FastTree", "-help"],
    ):
        result = subprocess.run(
            cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True
        )
        versions[cmd[0]] = result.stdout.strip().splitlines()[0]
    receipt = dict(
        schema=1,
        settings={
            k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()
        },
        versions=versions,
        prior_receipt_sha256=digest_file(args.compare_block / "run.json"),
        sample_manifest_sha256=digest_file(args.samples),
        checksums={
            str(p.relative_to(root)): digest_file(p)
            for p in sorted(root.rglob("*"))
            if p.is_file()
        },
    )
    (root / "run.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(root / "index.html")
