"""Export a portable, checksummed subset of a completed genomic block comparison."""

from loguru import logger
import csv
import hashlib
import io
import json
import os
import re
import tempfile
import zipfile
from argparse import Namespace
from pathlib import Path

from twig.hgt.block_report import _report
from twig.hgt.iq_validation import _validate
from twig.utils import TwigError
from twig.utils.legacy import DictReader

_TABLES = (
    "windows",
    "models",
    "boundaries",
    "dna-segments",
    "neighbor-trees",
    "search-inputs",
    "brackets",
    "chain-gaps",
)
_SETTINGS = (
    "neighborhood",
    "affinity_assembly",
    "min_identity",
    "min_coverage",
    "copies_per_assembly",
    "threads",
    "workers",
)


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _project(data, columns):
    """Remove local filesystem columns while preserving the public identities and digests."""
    reader = DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t")
    if not set(columns) <= set(reader.fieldnames or []):
        raise TwigError("Missing columns in a block evidence table")
    out = io.StringIO()
    writer = csv.DictWriter(
        out,
        fieldnames=columns,
        delimiter="\t",
        lineterminator="\n",
        extrasaction="ignore",
    )
    writer.writeheader()
    writer.writerows(reader)
    return out.getvalue().encode()


def _read_rows(data, integers=()):
    rows = list(DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t"))
    for row in rows:
        for field in integers:
            row[field] = int(row[field])
    return rows


def _zip(staging, output):
    """Commit a reproducible ZIP only after every member passes its integrity check."""
    files = sorted(p for p in staging.rglob("*") if p.is_file())
    sums = "".join(
        f"{_sha(p.read_bytes())}  {p.relative_to(staging).as_posix()}\n" for p in files
    )
    manifest = staging / "SHA256SUMS"
    manifest.write_text(sums, encoding="utf-8")
    # Publish via a same-filesystem hard link so concurrent exports cannot overwrite.
    with tempfile.NamedTemporaryFile(dir=output.parent, suffix=".zip") as tmp:
        with zipfile.ZipFile(tmp, "w") as archive:
            for p in [*files, manifest]:
                info = zipfile.ZipInfo(p.relative_to(staging).as_posix())
                info.create_system = 3
                info.external_attr = 0o100644 << 16
                archive.writestr(
                    info, p.read_bytes(), compress_type=zipfile.ZIP_DEFLATED
                )
        tmp.flush()
        with zipfile.ZipFile(tmp.name) as archive:
            if archive.testzip():
                raise TwigError("ZIP verification failed")
        try:
            os.link(tmp.name, output)
        except FileExistsError as exc:
            raise TwigError(f"Choose a new output ZIP: {output}") from exc


def _export_report(source, output, args):
    """Verify each shared artifact against the saved receipt and render an offline report."""
    source, output = source.resolve(), output.absolute()
    if (
        output.suffix.lower() != ".zip"
        or output.exists()
        or output.resolve().is_relative_to(source)
    ):
        raise TwigError("Choose a new .zip file outside the source evidence directory")
    try:
        receipt_bytes = (source / "run.json").read_bytes()
        receipt = json.loads(receipt_bytes)
        checks = receipt["checksums"]
        settings = receipt["settings"]
        if (
            not isinstance(checks, dict)
            or not settings.get("affinity_assembly")
            or not settings.get("neighborhood")
        ):
            raise ValueError("missing block settings")
    except (OSError, TypeError, ValueError, KeyError, AttributeError) as exc:
        raise TwigError(
            f"Expected a completed block comparison with run.json at {source}"
        ) from exc

    def checked(key):
        # Keys are selected by Twig; only validated qNN identifiers can contribute a directory.
        path = source / key
        if (
            key not in checks
            or not path.resolve().is_relative_to(source)
            or not path.is_file()
        ):
            raise TwigError(f"Missing or invalid evidence: {key}")
        data = path.read_bytes()
        if _sha(data) != checks[key]:
            raise TwigError(f"Evidence checksum mismatch: {key}")
        return data

    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as stage:
        root = Path(stage)
        tables = {}
        for name in _TABLES:
            data = checked(name + ".tsv")
            if name == "search-inputs":
                data = _project(data, ("assembly", "pep_sha256", "parent_sha256"))
            elif name == "windows":
                data = _project(
                    data,
                    (
                        "assembly",
                        "contig",
                        "lo",
                        "hi",
                        "orientation",
                        "inner_start1",
                        "inner_end1",
                    ),
                )
            (root / (name + ".tsv")).write_bytes(data)
            tables[name] = data

        trees = _read_rows(tables["neighbor-trees"])
        for row in trees:
            q = row["query"]
            if not re.fullmatch(r"q[0-9]+", q) or row["tree"] not in (
                "",
                f"trees/{q}/tree.nwk",
            ):
                raise TwigError(
                    f"Invalid query or tree path in neighbor-trees.tsv: {q}"
                )
            folder = root / "trees" / q
            folder.mkdir(parents=True)
            names = (
                ("tips.tsv", "aligned.fa", "tree.nwk") if row["tree"] else ("tips.tsv",)
            )
            for name in names:
                (folder / name).write_bytes(checked(f"trees/{q}/{name}"))
        windows = _read_rows(
            tables["windows"], ("lo", "hi", "inner_start1", "inner_end1")
        )
        bounds = _read_rows(tables["boundaries"], ("chain_span_bp", "span_bp"))
        segments = _read_rows(
            tables["dna-segments"],
            ("qstart1", "qend1", "tstart1", "tend1", "aligned", "identical"),
        )
        saved = None
        if (
            not getattr(args, "iqtree_results", None)
            and not getattr(args, "validate_iqtree", None)
            and "iqtree-validation/verification.json" in checks
        ):
            # Anchor the nested validation receipt to the completed block before replay.
            checked("iqtree-validation/verification.json")
            saved = source / "iqtree-validation"
        validation = _validate(root, trees, args, saved)
        _report(
            root,
            Namespace(**settings),
            {w["assembly"]: w for w in windows},
            _read_rows(tables["models"]),
            bounds,
            segments,
            trees,
            portable=True,
            validation=validation,
        )
        provenance = {
            k: receipt[k]
            for k in ("versions", "prior_receipt_sha256", "sample_manifest_sha256")
            if k in receipt
        }
        provenance.update(
            source_receipt_sha256=_sha(receipt_bytes),
            settings={k: settings[k] for k in _SETTINGS if k in settings},
            coordinates="One-based inclusive assembly coordinates",
            export_schema=2,
            iqtree_queries=[r["query"] for r in validation],
        )
        (root / "provenance.json").write_text(
            json.dumps(provenance, indent=2, sort_keys=True) + "\n"
        )
        (root / "README.txt").write_text(
            "Extract this entire ZIP, then open index.html in a browser.\n"
            "Use Print / Save PDF for a static reading copy. The HTML links open sibling files.\n"
            "trees/ contains sampled aligned protein sequences, original IDs, tip maps and unrooted Newick trees.\n"
            "Open each labeled tree from index.html. FastTree local SH-like support uses a 0–1 scale.\n"
            "Optional IQ-TREE tests report SH-aLRT and UFBoot percentages under iqtree-validation/.\n"
            "To verify the extracted files, run sha256sum -c SHA256SUMS from this directory.\n",
            encoding="utf-8",
        )
        _zip(root, output)
    logger.info(f"Verified and packaged {len(trees)} gene queries.")
    print(output)
