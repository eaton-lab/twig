"""Resolve reviewed isoform groups from naming rules or annotation parents."""

import csv
import json
import re
from collections import defaultdict
from pathlib import Path

from twig.utils.exceptions import TwigError

PARENT_MAP_COLUMNS = ("protein_id", "assembly", "contig", "gene_id")

_ENCODED = re.compile(r"(?:[A-Za-z0-9.]|_[0-9a-f]{2})+")
_ESCAPE = re.compile(rb"_([0-9a-f]{2})")


def _read_rules(path: Path) -> dict[str, re.Pattern[str]]:
    rules = {}
    with path.open(newline="") as stream:
        records = csv.reader(stream, delimiter="\t")
        if next(records, None) != ["assembly", "pattern"]:
            raise TwigError(
                "Isoform naming rules require a assembly and pattern TSV header"
            )
        for index, row in enumerate(records, 2):
            if len(row) != 2 or not row[0] or row[0] in rules:
                raise TwigError(f"{path}:{index}: invalid or repeated assembly rule")
            try:
                pattern = re.compile(row[1])
            except re.error as error:
                raise TwigError(f"{path}:{index}: {error}") from error
            if "gene" not in pattern.groupindex:
                raise TwigError(f"{path}:{index}: pattern needs a named gene capture")
            rules[row[0]] = pattern
    return rules


def groups_from_naming_rules(
    headers: list[str], path: Path
) -> tuple[dict[str, list[str]], dict[str, str]]:
    """Group namespaced transcript IDs using explicitly reviewed naming rules.

    Args
    ----
    headers : list[str]
        Full FASTA headers. A namespaced first token has the form
        ``assembly__encoded_original_protein_ID``.
    path : pathlib.Path
        Two-column TSV with ``assembly`` and ``pattern`` headers. The regex
        must match the full original protein ID and name the locus capture ``gene``.

    Returns
    -------
    tuple of dict
        Members keyed by a assembly-scoped locus or a singleton identifier, and
        the evidence category for each full input header.

    Raises
    ------
    TwigError
        If the rules file is malformed or declares duplicate assembly rules.
    OSError
        If the rules file cannot be opened.
    """
    rules = _read_rules(path)
    groups = defaultdict(list)
    evidence = {}
    for header in headers:
        token = header.split(maxsplit=1)[0]
        assembly, separator, encoded = token.partition("__")
        pattern = rules.get(assembly)
        group = f"sequence:{header}"
        reason = "no_assembly_rule"
        if separator and pattern is not None:
            reason = "unmatched_naming_rule"
            if _ENCODED.fullmatch(encoded):
                # The OrthoFinder export encodes punctuation byte by byte.
                # Decode it so rules operate on the source convention.
                original = _ESCAPE.sub(
                    lambda match: bytes((int(match[1], 16),)), encoded.encode()
                ).decode("utf-8", errors="replace")
                match = pattern.fullmatch(original)
                if match and (gene := match.group("gene")):
                    group = f"gene:{assembly}:{gene}"
                    reason = "assembly_naming_rule"
        groups[group].append(header)
        evidence[header] = reason
    return dict(groups), evidence


def _read_parent_map(path):
    """Read the validated sample, contig, parent and evidence type for each protein."""
    parents = {}
    with path.open(newline="") as stream:
        records = csv.reader(stream, delimiter="\t")
        columns = tuple(next(records, ()))
        if columns not in (PARENT_MAP_COLUMNS, (*PARENT_MAP_COLUMNS, "parent_type")):
            raise TwigError(
                "Isoform parent map requires TSV columns "
                + ", ".join(PARENT_MAP_COLUMNS)
            )
        for index, row in enumerate(records, 2):
            if len(row) != len(columns):
                raise TwigError(f"{path}:{index}: invalid parent-map field count")
            token, assembly, contig, gene = row[:4]
            kind = row[4] if len(row) == 5 else "gff"
            if (
                not token
                or any(char.isspace() for char in token)
                or not assembly.strip()
                or kind not in {"gff", "transcript_gff", "assembler"}
                or (bool(contig) if kind == "assembler" else bool(contig) != bool(gene))
                or any(value != value.strip() for value in row)
                or token in parents
            ):
                raise TwigError(
                    f"{path}:{index}: invalid or repeated protein entry {token!r}"
                )
            namespace, separator, _ = token.partition("__")
            if separator and namespace != assembly:
                raise TwigError(
                    f"{path}:{index}: sample {assembly!r} disagrees with {token!r}"
                )
            parents[token] = (assembly, contig, gene, kind)
    return parents


def groups_from_parent_map(
    headers: list[str], path: Path
) -> tuple[dict[str, list[str]], dict[str, str]]:
    """Group records sharing an explicit gene parent on the same sample and contig.

    Args
    ----
    headers : list of str
        Full FASTA headers, with unique identifiers as the first token.
    path : pathlib.Path
        TSV with protein_id, assembly, contig and gene_id columns. Blank contig
        and gene_id together denote an unresolved parent.

    Returns
    -------
    tuple of dict
        Members by locus or singleton key, and the evidence category for
        each full header. Unmapped and unresolved records are singletons.

    Raises
    ------
    TwigError
        If a header or map entry is invalid, duplicated, or conflicts with
        the sample prefix of a namespaced ID.
    OSError
        If the map cannot be opened.
    """
    parents = _read_parent_map(path)
    groups = defaultdict(list)
    evidence = {}
    seen = set()
    for header in headers:
        tokens = header.split(maxsplit=1)
        if not tokens or tokens[0] in seen:
            raise TwigError(f"Missing or repeated FASTA identifier in {header!r}")
        token = tokens[0]
        seen.add(token)
        parent = parents.get(token)
        group = f"sequence:{header}"
        reason = "no_parent_map_entry"
        if parent is not None:
            reason = "unresolved_parent"
            if parent[2]:
                # Encode tuple boundaries unambiguously for the JSON provenance.
                group = "parent:" + json.dumps(
                    parent[:3] if parent[3] == "gff" else parent, separators=(",", ":")
                )
                reason = {
                    "gff": "explicit_gff_parent",
                    "transcript_gff": "explicit_transcript_parent",
                    "assembler": "explicit_assembler_parent",
                }[parent[3]]
        groups[group].append(header)
        evidence[header] = reason
    return dict(groups), evidence
