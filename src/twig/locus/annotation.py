"""Conservative FASTA and GFF3/GTF reconstruction for baseline validation."""

from __future__ import annotations

import gzip
import re
from collections import defaultdict
from itertools import product
from pathlib import Path
from urllib.parse import unquote

from twig.utils import TwigError

_TABLE = dict(
    zip(
        map("".join, product("TCAG", repeat=3)),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    )
)
_IUPAC = dict(
    zip(
        "ACGTRYSWKMBDHVN",
        (
            "A",
            "C",
            "G",
            "T",
            "AG",
            "CT",
            "CG",
            "AT",
            "GT",
            "AC",
            "CGT",
            "AGT",
            "ACT",
            "ACG",
            "ACGT",
        ),
    )
)
_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else path.open()


def _fasta(path, preserve_case=False):
    """Stream complete contigs/records while preserving headers and duplicates."""
    header, parts = None, []
    with _open(path) as stream:
        for line in stream:
            if line.startswith(">"):
                if header is not None:
                    yield (
                        header,
                        "".join(parts) if preserve_case else "".join(parts).upper(),
                    )
                header, parts = line[1:].strip(), []
                if not header:
                    raise TwigError(f"Empty FASTA header in {path}")
            elif line.strip():
                if header is None:
                    raise TwigError(f"Sequence before FASTA header in {path}")
                parts.append("".join(line.split()))
    if header is not None:
        yield header, "".join(parts) if preserve_case else "".join(parts).upper()


def _unique_fasta(path):
    """Stream full headers and case-preserved sequences with distinct first tokens."""
    seen = set()
    for header, sequence in _fasta(Path(path), preserve_case=True):
        token = header.split()[0]
        if token in seen:
            raise TwigError(f"{path}: repeated FASTA identifier {token!r}")
        seen.add(token)
        yield header, sequence


def _records(path):
    result = defaultdict(list)
    for header, sequence in _fasta(path):
        result[header.split()[0]].append({"header": header, "sequence": sequence})
    return dict(result)


def _attributes(text):
    # Split before URL decoding so escaped semicolons/commas stay inside IDs.
    if "=" in text and not re.search(r'\w+\s+"', text):
        return {
            k: v
            for field in text.split(";")
            if "=" in field
            for k, v in [field.split("=", 1)]
        }
    return dict(re.findall(r'(\S+)\s+"([^"]*)"', text))


def _annotation(path, *, unlinked_cds=None):
    """Group CDS segments by explicit transcript IDs and retain structural issues."""
    models = defaultdict(
        lambda: {"features": [], "stop_features": [], "issues": [], "attributes": {}}
    )
    metadata = {}
    duplicate_metadata = set()
    gene_ids = set()
    # INSDC exports can attach several distinct CDS isoforms directly to a gene.
    # Collect parent types first so file order cannot collapse those isoforms.
    with _open(path) as stream:
        for line in stream:
            if line.startswith("##FASTA"):
                break
            fields = line.rstrip("\n").split("\t")
            if len(fields) == 9 and fields[2] == "gene":
                ident = _attributes(fields[8]).get("ID")
                if ident:
                    gene_ids.add(unquote(ident))
    with _open(path) as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                raise TwigError(f"Malformed annotation line {number}")
            attrs = _attributes(f[8])
            if f[2] not in {"CDS", "stop_codon"}:
                mid = attrs.get("ID") or attrs.get("transcript_id")
                if mid and f[2] in {"mRNA", "transcript", "gene"}:
                    if unquote(mid) in metadata:
                        duplicate_metadata.add(unquote(mid))
                    metadata[unquote(mid)] = attrs
                continue
            parents = attrs.get("Parent") or attrs.get("transcript_id")
            if not parents and f[2] == "stop_codon":
                continue
            if not parents and unlinked_cds is None:
                raise TwigError(f"CDS lacks Parent/transcript_id at line {number}")
            try:
                start, end = int(f[3]) - 1, int(f[4])
            except ValueError as exc:
                raise TwigError(f"Invalid coordinates at line {number}") from exc
            if not parents:
                # Unlinked CDSs can veto a unique-locus claim in targeted rescue.
                # They cannot supply a released transcript for replay.
                if start < 0 or end <= start or f[6] not in {"+", "-"}:
                    raise TwigError(
                        f"Invalid unlinked CDS coordinates or strand at line {number}"
                    )
                unlinked_cds.append(
                    dict(
                        contig=unquote(f[0]),
                        strand=f[6],
                        start=start,
                        end=end,
                        native_gene=unquote(attrs["gene_id"])
                        if attrs.get("gene_id")
                        else None,
                    )
                )
                continue
            for parent in parents.split(","):
                parent = unquote(parent)
                direct_cds = (
                    f[2] == "CDS"
                    and parent in gene_ids
                    and attrs.get("ID")
                    and attrs.get("protein_id")
                )
                mid = unquote(attrs["ID"]) if direct_cds else parent
                model = models[mid]
                if direct_cds:
                    model["attributes"] = {"ID": mid, "Parent": parent}
                feature = {
                    "contig": unquote(f[0]),
                    "start": start,
                    "end": end,
                    "strand": f[6],
                    "phase": int(f[7]) if f[7] in {"0", "1", "2"} else None,
                    "line": number,
                    "attributes": attrs,
                }
                model["features" if f[2] == "CDS" else "stop_features"].append(feature)
                if start < 0 or end <= start or f[6] not in {"+", "-"}:
                    model["issues"].append("invalid_feature_coordinates_or_strand")
                if f[2] == "CDS" and feature["phase"] is None:
                    model["issues"].append("missing_or_invalid_phase")
    models = {mid: model for mid, model in models.items() if model["features"]}
    for mid, model in models.items():
        if mid in duplicate_metadata:
            model["issues"].append("duplicate_annotation_id")
        model["attributes"] = metadata.get(mid, model["attributes"])
        gene = unquote(
            model["attributes"].get(
                "Parent", model["features"][0]["attributes"].get("gene_id", "")
            )
        )
        # Resolve native loci only from explicit gene links. Transcript IDs alone
        # cannot distinguish two isoforms from genes at two separate loci.
        raw_parent = model["attributes"].get("Parent", "")
        parents = {unquote(p) for p in raw_parent.split(",") if p}
        if mid in gene_ids:
            parents = {mid}
        if not parents:
            parents = {
                unquote(attrs["gene_id"])
                for attrs in (
                    model["attributes"],
                    *(f["attributes"] for f in model["features"]),
                )
                if attrs.get("gene_id")
            }
        model["native_gene"] = (
            next(iter(parents))
            if len(parents) == 1 and mid not in duplicate_metadata
            else None
        )
        flags = [
            model["attributes"],
            metadata.get(gene, {}),
            *(f["attributes"] for f in model["features"]),
        ]
        if any(
            any(k in a for k in ("transl_except", "exception", "ribosomal_slippage"))
            for a in flags
        ):
            model["issues"].append("unsupported_convention")
        fs = model["features"]
        if len({(f["contig"], f["strand"]) for f in fs}) != 1:
            model["issues"].append("multi_contig_or_strand_model")
        fs.sort(key=lambda f: (f["contig"], f["start"]), reverse=fs[0]["strand"] == "-")
        ordered = sorted(fs, key=lambda f: (f["contig"], f["start"]))
        if any(
            a["contig"] == b["contig"] and a["end"] > b["start"]
            for a, b in zip(ordered, ordered[1:])
        ):
            model["issues"].append("overlapping_or_duplicate_CDS")
    return dict(models)


def _extract(path, models):
    """Keep only requested CDS slices, with memory bounded by the largest contig."""
    by_contig = defaultdict(list)
    for model in models.values():
        for feature in model["features"] + model["stop_features"]:
            by_contig[feature["contig"]].append((model, feature))
    seen = set()
    for header, sequence in _fasta(path):
        contig = header.split()[0]
        if contig in seen:
            raise TwigError(f"Duplicate genome contig ID: {contig}")
        seen.add(contig)
        for model, feature in by_contig.get(contig, []):
            if feature["start"] < 0 or feature["end"] > len(sequence):
                model["issues"].append("CDS_out_of_bounds")
                continue
            seq = sequence[feature["start"] : feature["end"]]
            feature["sequence"] = (
                seq if feature["strand"] == "+" else seq.translate(_COMPLEMENT)[::-1]
            )
    for contig in set(by_contig) - seen:
        for model, _ in by_contig[contig]:
            model["issues"].append("missing_genome_contig")


def _translate(sequence):
    """Resolve IUPAC codons only when all possible codons encode the same residue."""
    result = []
    for start in range(0, len(sequence) - 2, 3):
        codon = sequence[start : start + 3]
        if codon in _TABLE:
            result.append(_TABLE[codon])
            continue
        if any(base not in _IUPAC for base in codon):
            result.append("X")
            continue
        aa = {_TABLE["".join(x)] for x in product(*(_IUPAC[b] for b in codon))}
        result.append(next(iter(aa)) if len(aa) == 1 else "X")
    return "".join(result)


def _strip_stop(sequence):
    return sequence[:-1] if sequence.endswith("*") else sequence


def _pair_agreement(cds, peptide, translated):
    """Compare one frame, allowing only the terminal and initiation conventions."""
    observed, expected = _strip_stop(peptide), _strip_stop(translated)
    if expected == observed:
        return "consistent", ""
    if len(cds) % 3 and observed == translated + "X":
        return "consistent_under_convention", "terminal_partial_X_convention"
    if (
        cds[:3] in {"TTG", "CTG"}
        and translated
        and expected[1:] == observed[1:]
        and observed[:1] == "M"
    ):
        return "consistent_under_convention", "alternative_start_M_convention"
    return "mismatch", "CDS_protein_mismatch"


def _segments(features, offset, length=3):
    """Map a CDS slice to genomic segments, including split codons on either strand."""
    result, cursor = [], 0
    for f in features:
        size = f["end"] - f["start"]
        left, right = max(offset, cursor), min(offset + length, cursor + size)
        if left < right:
            a, b = left - cursor, right - cursor
            result.append(
                [f["start"] + a, f["start"] + b]
                if f["strand"] == "+"
                else [f["end"] - b, f["end"] - a]
            )
        cursor += size
    return result
