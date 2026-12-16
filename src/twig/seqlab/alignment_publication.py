"""Publish the alignment tables and their selected attempts as a single snapshot."""

import hashlib
import os
import shutil
from pathlib import Path
from uuid import uuid4

from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

_TABLES = ("families.tsv", "copies.tsv", "gene-trees/input-manifest.tsv")


def _switch(path, target, scratch):
    """Swap one relative link atomically on the project filesystem."""
    link = scratch / (".link-" + uuid4().hex)
    link.symlink_to(target)
    os.replace(link, path)


def _publish(root, scratch, alignments, *, adaptive_post=False, core_first=False):
    """Publish all tables together after binding each selected file to its attempt."""
    tables = _TABLES
    if core_first:
        from twig.seqlab.core_report import _core_report

        _core_report(root, scratch)
        tables += ("core-audit.tsv",)
    if adaptive_post:
        from twig.seqlab.post_report import _post_report

        _post_report(root, scratch)
        tables += ("post-filter.tsv",)
    store = root / ".align-summaries"
    store.mkdir(exist_ok=True)
    current = store / "current"
    immutable = scratch / "snapshot"
    immutable.mkdir()
    links = immutable / "alignments"
    links.mkdir()
    fingerprint = hashlib.sha256()
    for rel in tables:
        file = scratch / Path(rel).name
        dest = immutable / rel
        dest.parent.mkdir(exist_ok=True)
        file.replace(dest)
        fingerprint.update(digest_file(dest).encode())
    for group, source in sorted(alignments.items()):
        resolved = (root / source).resolve(strict=True)
        if not resolved.is_relative_to(root):
            raise TwigError(f"{group}: selected alignment is outside the project")
        # Bind the containing directory so AA, provenance and the column map
        # remain available beside the nucleotide alignment in the selected attempt.
        (links / group).symlink_to(
            os.path.relpath(resolved.parent, store / "generation" / "alignments")
        )
        fingerprint.update(group.encode() + b"\0" + source.encode() + b"\0")
    generation = store / fingerprint.hexdigest()
    if generation.exists():
        # A summary may itself have been damaged. Rebuild it from the per-family
        # evidence without editing the previous generation a reader may have pinned.
        intact = all(
            (generation / rel).is_file()
            and digest_file(generation / rel) == digest_file(immutable / rel)
            for rel in tables
        )
        intact = intact and all(
            (generation / "alignments" / g).is_symlink()
            and (generation / "alignments" / g).readlink() == (links / g).readlink()
            for g in alignments
        )
        if not intact:
            generation = store / (fingerprint.hexdigest() + "-" + uuid4().hex)
    if not generation.exists():
        immutable.replace(generation)
    if not current.exists():
        # A legacy project may have regular tables. Keep their old contents
        # visible while each public name acquires its permanent snapshot link.
        previous = [rel for rel in tables if (root / rel).is_file()]
        if previous:
            old = store / ("legacy-" + uuid4().hex)
            old.mkdir()
            for rel in previous:
                (old / rel).parent.mkdir(exist_ok=True)
                shutil.copyfile(root / rel, old / rel)
            _switch(current, old.name, scratch)
    for rel in tables:
        path = root / rel
        target = os.path.relpath(current / rel, path.parent)
        if not path.is_symlink() or os.readlink(path) != target:
            _switch(path, target, scratch)
    _switch(current, generation.name, scratch)
