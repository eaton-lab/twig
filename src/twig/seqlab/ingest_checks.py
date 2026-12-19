"""Input checks that twig ingest runs on its completed sample sheet.

These are the checks ``diamond-pw --check-only`` and ``prepare`` without
``--groups`` used to run separately. Running them once here means later
commands can trust an ingested sheet and only confirm that it is unchanged.
"""

from __future__ import annotations

import shutil
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from functools import partial
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory

from loguru import logger

from twig.utils import set_log_level

from twig.utils.provenance_schema import digest_file
from twig.utils.legacy import DictReader

# Review tables copied from the identity check into OUT/review/.
REVIEW_TABLES = ("id-link-review.tsv", "translation-qc.tsv")


def check_inputs(root: Path, manifest: Path, workers: int = 1) -> dict:
    """Check protein IDs and protein-to-CDS links for every sample in a sheet.

    Parameters
    ----------
    root : pathlib.Path
        Directory that receives ``review/`` tables.
    manifest : pathlib.Path
        Completed sample sheet; relative paths resolve against its folder.
    workers : int, optional
        Concurrent samples for the CDS link check.

    Returns
    -------
    dict
        ``proteins`` (count per sample), ``unresolved_links`` (count per
        sample with any unmatched CDS link) and ``passed``.

    Raises
    ------
    TwigError
        If a listed file is missing or a protein FASTA has invalid or
        duplicate IDs. These cannot be reviewed, so they stop at once.
    """
    from twig.seqlab.diamond_pw import _inventory
    from twig.seqlab.prepare import _parallel_map, _read_samples
    from twig.seqlab.prepare_ids import _build_id_tables

    samples = _read_samples(manifest)
    proteins = {
        assembly: files["pep"]
        for assembly, (files, _) in samples.items()
        if "pep" in files
    }
    logger.info("Checking protein IDs for {} assemblies", len(proteins))
    counts = {row["assembly"]: row["count"] for row in _inventory(proteins)}

    review = root / "review"
    review.mkdir(exist_ok=True)
    unresolved = {}
    if any({"pep", "cds"} & files.keys() for files, _ in samples.values()):
        logger.info("Checking protein-to-CDS links and translations")
        executor = (
            ProcessPoolExecutor(
                max_workers=workers,
                mp_context=get_context("spawn"),
                # Spawned workers start with loguru's default format.
                initializer=set_log_level,
                initargs=("INFO",),
            )
            if workers > 1
            else nullcontext()
        )
        with (
            TemporaryDirectory(prefix=".twig-ingest-check-", dir=root) as work,
            executor as pool,
        ):
            execute = partial(_parallel_map, pool) if pool else map
            _, _, inferred, _ = _build_id_tables(
                Path(work), samples, include_cds_only=True, execute=execute
            )
            for name in REVIEW_TABLES:
                shutil.copyfile(Path(work) / name, review / name)
        # A link is resolved only when its status is "matched".
        unresolved = {
            assembly: sum(statuses.values()) - statuses.get("matched", 0)
            for assembly, statuses in inferred.items()
            if sum(statuses.values()) != statuses.get("matched", 0)
        }
    return dict(
        proteins=counts,
        unresolved_links=unresolved,
        passed=not unresolved,
    )


def sheet_files(manifest: Path, columns, known: dict | None = None) -> dict:
    """Hash every file a sample sheet names.

    Parameters
    ----------
    manifest : pathlib.Path
        Sample sheet; relative paths resolve against its folder.
    columns : iterable of str
        Columns that hold file paths.
    known : dict, optional
        Absolute path string to SHA-256 already computed, to avoid rehashing
        large genomes.

    Returns
    -------
    dict
        ``{sample: {column: {"path": as written, "sha256": digest}}}``.
    """
    known = dict(known or {})
    files = {}
    with manifest.open(newline="") as stream:
        for row in DictReader(stream, delimiter="\t"):
            name = row["assembly"]
            entry = files.setdefault(name, {})
            for column in columns:
                if not row.get(column):
                    continue
                path = (manifest.parent / row[column]).resolve()
                key = str(path)
                if key not in known:
                    known[key] = digest_file(path)
                entry[column] = dict(path=row[column], sha256=known[key])
    return files
