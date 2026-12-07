"""Shared sample names, FASTA identities and sequence inventory checks."""

import hashlib
import json
import re

from twig.locus.annotation import _fasta
from twig.seqlab.isoform_map import _SAMPLE, _open_text, _reader
from twig.utils.exceptions import TwigError

_SAFE = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789."
_ESCAPE = re.compile(rb"_([0-9a-f]{2})")


def _encode(identifier):
    # Escape underscores as well, so the byte encoding is reversible and
    # the only reserved double underscore is the sample separator.
    return "".join(
        chr(byte) if byte in _SAFE else f"_{byte:02x}" for byte in identifier.encode()
    )


def _source_id(taxon, identifier):
    """Recover a source token from a canonical sample-scoped export."""
    prefix = taxon + "__"
    if identifier.startswith(prefix):
        encoded = identifier.removeprefix(prefix)
        try:
            source = _ESCAPE.sub(
                lambda match: bytes([int(match[1], 16)]), encoded.encode()
            ).decode()
        except UnicodeDecodeError:
            return identifier
        if source and _encode(source) == encoded:
            return source
    return identifier


def _sample_rows(path, required):
    seen = set()
    with _open_text(path) as stream:
        rows = _reader(stream, path, {"taxon", *required})
        for row in rows:
            taxon = row["taxon"]
            if None in row or None in row.values():
                raise TwigError(f"{path}:{rows.line_num}: malformed sample row")
            _validate_sample(taxon, seen, f"{path}:{rows.line_num}")
            seen.add(taxon)
            yield row
    if not seen:
        raise TwigError(f"{path}: the sample manifest is empty")


def _validate_sample(taxon, seen, location):
    if not _SAMPLE.fullmatch(taxon) or "__" in taxon or taxon in seen:
        base = re.sub(r"[^A-Za-z0-9.-]+", "_", taxon).strip("_.-") or "Sample"
        suggestion = base
        index = 2
        while suggestion in seen:
            suggestion = f"{base}_{index}"
            index += 1
        raise TwigError(
            f"{location}: invalid or repeated sample {taxon!r}. "
            f"Use a unique taxon label such as {suggestion!r} in samples.tsv."
        )


def _protein_records(taxon, path):
    seen = {}
    for position, (header, sequence) in enumerate(_fasta(path, preserve_case=True), 1):
        token = header.split()[0]
        source = _source_id(taxon, token)
        exported = f"{taxon}__{_encode(source)}"
        if not sequence:
            raise TwigError(
                f"{taxon} {path}: empty sequence at record {position}: >{header}"
            )
        if exported in seen:
            old, first = seen[exported]
            raise TwigError(
                f"{taxon} {path}: duplicate protein identity {exported!r}: "
                f"record {old} >{first} and record {position} >{header}. "
                "Reconcile these records with the CDS and annotation. For intentional "
                "relabeling use twig format-fasta --map and retain the translation table."
            )
        seen[exported] = position, header
        yield exported, source, header, sequence
    if not seen:
        raise TwigError(f"{taxon} {path}: no sequence records")


def _namespace_check(taxa):
    """Check colliding prefixes while storing IDs only for overlapping samples."""
    # For example, A with source "_x" and A_ with source "5fx" both
    # encode to A___5fx. Most manifests have no overlapping namespaces.
    overlapping = {
        taxon
        for a in taxa
        for b in taxa
        if a != b and (a + "__").startswith(b + "__")
        for taxon in (a, b)
    }
    owners = {}

    def check(taxon, protein):
        if taxon in overlapping and owners.setdefault(protein, taxon) != taxon:
            raise TwigError(
                f"Samples {taxon} and {owners[protein]} produce the same ID {protein}; "
                "change one sample label in samples.tsv"
            )

    return check


def _digest_rows(rows):
    """Hash length-independent, unambiguously encoded records in stable ID order."""
    h = hashlib.sha256()
    for key, digest in sorted(rows):
        h.update((key + "\t" + digest + "\n").encode())
    return h.hexdigest()


def _seq_digest(sequence):
    return hashlib.sha256(sequence.upper().encode()).hexdigest()


def _verify_group_receipt(groups, samples):
    """Check memberships and actual PEP identities when consuming a native run."""
    receipt = groups.parent / "twig-families.json"
    if not groups.is_file() or not receipt.is_file():
        return None
    from twig.seqlab.orthogroup_cds import _sha256

    pin = _sha256(receipt)
    data = json.loads(receipt.read_text())
    if groups.name != "memberships.tsv" and data["memberships"] != groups.name:
        return None
    if (
        data["format"] != "twig-families-v1"
        or data["memberships"] != groups.name
        or _sha256(groups) != data["memberships_sha256"]
    ):
        raise TwigError(f"{groups}: family membership checksum mismatch")
    if set(data["proteins"]) != set(samples):
        raise TwigError("Family inventory and sample manifest have different taxa")
    for taxon, (files, _) in samples.items():
        if "pep" in files:
            observed = _digest_rows(
                (eid, _seq_digest(seq))
                for eid, _, _, seq in _protein_records(taxon, files["pep"])
            )
            if observed != data["proteins"][taxon]:
                raise TwigError(
                    f"{taxon}: protein inventory differs from the searched PEPs"
                )
    if _sha256(receipt) != pin:
        raise TwigError(f"{receipt}: family receipt changed during verification")
    return pin
