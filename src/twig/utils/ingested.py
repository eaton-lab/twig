"""Confirm that a sample sheet was written by twig ingest and is unchanged.

twig search and twig graft accept only sheets that ingest checked. Ingest
writes ``ingest.json`` beside the sheet with SHA-256 digests of the sheet and
of every file it names; this module compares them again before work starts.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

from twig.utils.exceptions import TwigError
from twig.utils.provenance_schema import digest_file

FORMAT = "twig-ingest-v2"
# Test suites build small sheets by hand; this lets them skip ingest. It is
# not documented for users.
_BYPASS = "TWIG_TESTING_ALLOW_UNINGESTED"


def require_ingested(sheet: Path, command: str) -> dict | None:
    """Refuse a sample sheet that twig ingest did not write or that has changed.

    Parameters
    ----------
    sheet : pathlib.Path
        The ``samples.tsv`` passed to the command.
    command : str
        Public command name, used in messages.

    Returns
    -------
    dict or None
        The parsed ``ingest.json``, or None when the test bypass is set.

    Raises
    ------
    TwigError
        If ``ingest.json`` is missing, failed its checks, or any recorded
        digest no longer matches.
    """
    if os.environ.get(_BYPASS) == "1":
        return None
    sheet = Path(sheet).resolve()
    receipt_path = sheet.parent / "ingest.json"
    rerun = f"Run twig ingest -i <your samples.tsv> -o <new dir> and pass its samples.tsv to twig {command}."
    if not receipt_path.is_file():
        raise TwigError(
            f"{sheet} was not written by twig ingest (no ingest.json beside it). {rerun}"
        )
    try:
        receipt = json.loads(receipt_path.read_text())
    except json.JSONDecodeError as exc:
        raise TwigError(f"{receipt_path} is not valid JSON: {exc}") from exc
    if receipt.get("format") != FORMAT:
        raise TwigError(
            f"{receipt_path} was written by an earlier version of twig ingest "
            f"(format {receipt.get('format')!r}). {rerun}"
        )
    recorded = receipt.get("sheet", {})
    if recorded.get("path") != sheet.name or recorded.get("sha256") != digest_file(
        sheet
    ):
        raise TwigError(
            f"{sheet} changed after twig ingest wrote it (or is not the sheet "
            f"ingest wrote). {rerun}"
        )
    checks = receipt.get("checks", {})
    if not checks.get("passed"):
        raise TwigError(
            f"twig ingest found unresolved protein-to-CDS links in {sheet}: "
            f"{checks.get('unresolved_links')}. Fix them using "
            f"{sheet.parent / 'review' / 'id-link-review.tsv'} and rerun ingest."
        )
    changed = []
    for sample, files in receipt.get("files", {}).items():
        for column, entry in files.items():
            path = (sheet.parent / entry["path"]).resolve()
            if not path.is_file():
                changed.append(f"{sample} {column} (missing: {path})")
            elif digest_file(path) != entry["sha256"]:
                changed.append(f"{sample} {column} ({path})")
    if changed:
        raise TwigError(
            "Input files changed after twig ingest: "
            + "; ".join(changed[:5])
            + (f"; and {len(changed) - 5} more" if len(changed) > 5 else "")
            + f". {rerun}"
        )
    return receipt
