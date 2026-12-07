"""Shared digest and path checks for review evidence."""

import hashlib
import json
from pathlib import Path

from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _inside(root, rel):
    path = (root / rel).resolve()
    if not path.is_relative_to(root):
        raise TwigError(f"Evidence outside the project: {rel}")
    return path


def _json(path):
    return json.loads(path.read_text())


def _pin(path, pins, expected=None):
    path = Path(path).resolve()
    result = digest_file(path)
    if expected is not None and result != expected:
        raise TwigError(f"Stale evidence: {path}")
    if str(path) in pins and pins[str(path)] != result:
        raise TwigError(f"Evidence changed while preparing: {path}")
    pins[str(path)] = result
    return path


def _digest(value):
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
