"""Miniprot output ingestion; every reported alignment remains a hypothesis."""

from urllib.parse import unquote

from twig.locus.annotation import _attributes
from twig.utils import TwigError


def _parse_miniprot(path, references):
    """Parse GFF3 plus PAF evidence without repairing frameshifts or merging copies."""
    models, pending, paf = {}, [], None
    saw_header = False
    with path.open() as stream:
        for line_no, line in enumerate(stream, 1):
            if line.startswith("##gff-version"):
                saw_header = True
            if line.startswith("##PAF\t"):
                fields = line.rstrip().split("\t")[1:]
                if len(fields) < 12:
                    raise TwigError("Truncated miniprot PAF record")
                paf = fields
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9 or f[2] not in {"mRNA", "CDS", "stop_codon"}:
                raise TwigError(f"Unexpected miniprot GFF line {line_no}")
            attrs = _attributes(f[8])
            try:
                start, end = int(f[3]) - 1, int(f[4])
            except ValueError as exc:
                raise TwigError("Invalid miniprot coordinates") from exc
            if start < 0 or end <= start or f[6] not in {"+", "-"}:
                raise TwigError("Invalid miniprot interval/strand")
            feature = {
                "contig": unquote(f[0]),
                "start": start,
                "end": end,
                "strand": f[6],
                "phase": int(f[7]) if f[7] in {"0", "1", "2"} else None,
                "attributes": attrs,
                "line": line_no,
                "raw_line": line.rstrip(),
            }
            if f[2] == "mRNA":
                ident = attrs.get("ID")
                target = attrs.get("Target", "").split()
                if (
                    not ident
                    or ident in models
                    or len(target) < 3
                    or target[0] not in references
                ):
                    raise TwigError("Unlinked or duplicate miniprot alignment")
                query = target[0]
                qstart, qend = int(target[1]) - 1, int(target[2])
                if not 0 <= qstart < qend <= len(references[query]["sequence"]):
                    raise TwigError("Miniprot query coordinates outside reference")
                if (
                    paf is None
                    or paf[0] != query
                    or paf[5] != feature["contig"]
                    or paf[4] != f[6]
                ):
                    raise TwigError(
                        "Missing or inconsistent PAF evidence for miniprot model"
                    )
                if int(paf[1]) != len(references[query]["sequence"]):
                    raise TwigError("Miniprot PAF reference length mismatch")
                if (int(paf[2]), int(paf[3])) != (qstart, qend):
                    raise TwigError("Miniprot GFF/PAF query coordinate mismatch")
                # mRNA can include a separate terminal stop; PAF is the aligned interval.
                if not start <= int(paf[7]) < int(paf[8]) <= end:
                    raise TwigError("Miniprot GFF/PAF genomic coordinate mismatch")
                tags = {x[:2]: x[5:] for x in paf[12:] if len(x) >= 5 and x[2] == ":"}
                models[ident] = {
                    "backend_model_id": ident,
                    "query_id": query,
                    "location": feature,
                    "query_interval": [qstart, qend],
                    "query_coverage": (qend - qstart)
                    / len(references[query]["sequence"]),
                    "features": [],
                    "stop_features": [],
                    "paf_fields": paf,
                    "backend_frameshifts": int(tags.get("fs", 0)),
                    "backend_internal_stops": int(tags.get("st", 0)),
                    "protein_cigar": tags.get("cg"),
                    "difference_string": tags.get("cs"),
                }
                paf = None
            else:
                pending.append((attrs.get("Parent"), f[2], feature))
    if not saw_header:
        raise TwigError(
            "Missing miniprot GFF header; empty/truncated output is not a no-hit result"
        )
    if paf is not None:
        raise TwigError("PAF evidence without a completed GFF alignment")
    for parent, kind, feature in pending:
        if parent not in models:
            raise TwigError("Miniprot feature lacks a reported parent alignment")
        loc = models[parent]["location"]
        if (
            feature["contig"] != loc["contig"]
            or feature["strand"] != loc["strand"]
            or not loc["start"] <= feature["start"] < feature["end"] <= loc["end"]
        ):
            raise TwigError("Miniprot child is outside its parent alignment")
        models[parent]["features" if kind == "CDS" else "stop_features"].append(feature)
    for model in models.values():
        if not model["features"]:
            raise TwigError("Miniprot alignment has no CDS evidence")
        model["features"].sort(
            key=lambda f: f["start"], reverse=model["location"]["strand"] == "-"
        )
    return list(models.values())
