"""Link disputed CDS intervals to a checksummed, same-sample locus validation."""

import json
import sqlite3
from contextlib import closing
from pathlib import Path

from twig.locus.annotation import _segments
from twig.locus.bundles import _completed_bundle
from twig.locus.locus_export import _sequence_digest
from twig.seqlab.protein_identity import _source_id
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _validated_coordinates(root, pinned):
    """Index names separately from models so competing annotations remain ambiguous."""
    samples = {k: f for k, f in pinned.items() if "validation_manifest" in f}
    if not samples:
        return None
    path = root / "validated-coordinates.sqlite"
    parents = {}
    with closing(sqlite3.connect(path)) as db, db:
        db.execute("CREATE TABLE names (assembly, alias, model)")
        db.execute("CREATE TABLE models (model INTEGER PRIMARY KEY, data TEXT)")
        for assembly, pins in samples.items():
            manifest = Path(pins["validation_manifest"]["path"])
            bundle, receipt = _completed_bundle(manifest.parent, "locus-validate")
            if (
                manifest != bundle / "manifest.json"
                or digest_file(manifest) != pins["validation_manifest"]["sha256"]
            ):
                raise TwigError(
                    f"{assembly}: expected the pinned validation manifest.json"
                )
            lock = json.loads((bundle / "inputs.lock.json").read_text())
            rows = [r for r in lock["samples"] if r["sample_id"] == assembly]
            if len(rows) != 1 or any(
                rows[0]["sources"][k]["sha256"] != pins[k]["sha256"]
                for k in ("gff", "genome")
            ):
                raise TwigError(
                    f"{assembly}: validation genome or GFF differs from the prepared sample"
                )
            parents[assembly] = receipt["run_id"]
            with (bundle / "loci.jsonl").open() as stream:
                for line in stream:
                    row = json.loads(line)
                    if row["entity"]["sample_id"] != assembly:
                        continue
                    model = _compact_model(row)
                    key = db.execute(
                        "INSERT INTO models (data) VALUES (?)", (json.dumps(model),)
                    ).lastrowid
                    aliases = {
                        row[k] for k in ("source_sequence_id", "cds_id", "protein_id")
                    } - {"", None}
                    db.executemany(
                        "INSERT INTO names VALUES (?, ?, ?)",
                        ((assembly, name, key) for name in sorted(aliases)),
                    )
            # The bundle can be shared by several samples or copied to another host.
            # Bind projections to the validation output as well as the input release.
            expected = next(
                a["sha256"]
                for a in receipt["artifacts"]
                if a["role"] == "output_loci.jsonl"
            )
            if digest_file(bundle / "loci.jsonl") != expected:
                raise TwigError(
                    f"{assembly}: validation evidence changed during preparation"
                )
        db.execute("CREATE INDEX names_lookup ON names (assembly, alias)")
    return {"path": path.name, "sha256": digest_file(path), "validation_runs": parents}


def _compact_model(row):
    """Record only CDS forms that can be projected onto the validated genomic bases."""
    raw = row.get("reconstructed_raw_CDS")
    coding = row.get("reconstructed_phase_adjusted_CDS")
    model = dict(
        model=row["source_sequence_id"],
        extraction=row["extraction_consistency"],
        integrity=row["model_integrity"],
        features=[],
        forms={},
    )
    feats = row["features"]
    if (
        not raw
        or not feats
        or not row["entity"].get("location")
        or row.get("phase_resolution", {}).get("status", "literal")
        not in {"literal", "resolved", "equivalent"}
    ):
        return model
    if len({(f["contig"], f["strand"]) for f in feats}) != 1 or sum(
        f["end"] - f["start"] for f in feats
    ) != len(raw):
        return model
    model["features"] = [
        {k: f[k] for k in ("contig", "start", "end", "strand")} for f in feats
    ]
    model["forms"][_sequence_digest(raw)] = 0
    if coding and 0 <= len(raw) - len(coding) <= 2 and raw.endswith(coding):
        model["forms"][_sequence_digest(coding)] = len(raw) - len(coding)
    return model


def _open_index(root, receipt):
    path = root / receipt["path"]
    if digest_file(path) != receipt["sha256"]:
        raise TwigError(f"Prepared validation coordinate index changed: {path}")
    return sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)


def _project_fragments(db, assembly, name, seq, decisions):
    """Use a unique source identity and exact strand-oriented CDS before projecting."""
    if not decisions:
        return
    token = name.split()[0]
    aliases = (_source_id(assembly, token), token)
    matches = db.execute(
        "SELECT DISTINCT m.model, m.data FROM names n JOIN models m ON n.model=m.model WHERE n.assembly=? AND n.alias IN (?,?) LIMIT 2",
        (assembly, *aliases),
    ).fetchall()
    info = {
        "status": "unassessed",
        "reason": "ambiguous_model" if matches else "no_model",
    }
    model = json.loads(matches[0][1]) if len(matches) == 1 else {}
    offset = model.get("forms", {}).get(_sequence_digest(seq))
    if model:
        info.update(
            model=model["model"],
            extraction=model["extraction"],
            model_integrity=model["integrity"],
            reason="CDS_does_not_match_projectable_model",
        )
    for result in decisions:
        if offset is None:
            result["own_genome"] = info.copy()
            continue
        a, b = result["interval"]
        feats = model["features"]
        spans = _segments(feats, offset + a, b - a)
        if sum(end - start for start, end in spans) != b - a:
            raise TwigError(
                f"{assembly}: incomplete genomic projection of {name} [{a},{b})"
            )
        result["own_genome"] = dict(
            status="verified_genomic_sequence",
            model=model["model"],
            extraction=model["extraction"],
            model_integrity=model["integrity"],
            coordinate_space="genome_0based_half_open",
            contig=feats[0]["contig"],
            strand=feats[0]["strand"],
            segments=spans,
            splice_read_support="unassessed",
        )
        if result.get("kind") in {"left", "right"}:
            # Features are in CDS order on both strands. The adjacent intron
            # can support the terminal exon even when the disputed span ends
            # inside that exon and therefore projects to only one segment.
            end = feats[:2] if result["kind"] == "left" else feats[-2:]
            ends = sorted(end, key=lambda feature: feature["start"])
            result["own_genome"]["terminal_intron"] = (
                [ends[0]["end"], ends[1]["start"]]
                if len(ends) == 2 and ends[0]["end"] < ends[1]["start"]
                else None
            )
