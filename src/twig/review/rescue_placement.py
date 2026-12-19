"""Join targeted rescue trials to independently mapped conserved gene neighborhoods."""

from collections import defaultdict
from pathlib import Path

from twig.review.pins import _inside, _json, _pin
from twig.seqlab.align_review import _rows
from twig.seqlab.protein_identity import _encode, _source_id
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file
from twig.utils.legacy import upgrade_receipt


class _ConservedIntervals:
    """Index cross-species brackets by target assembly and source family protein."""

    def __init__(self, directory, pins):
        self.directory = Path(directory)
        self.pins = pins
        report = _json(_pin(self.directory / "run.json", pins))
        self.checksums = report.get("checksums", {})
        self.assemblies = {}
        self.brackets = defaultdict(list)
        self.hits = defaultdict(list)
        anchors = {
            r["neighborhood"]: (r["assembly"], r["focal"])
            for r in _rows(
                self._file("tested-anchors.tsv"), "neighborhood assembly focal"
            )
        }
        for r in _rows(
            self._file("intervals.tsv"),
            "neighborhood assembly anchor_status contig start1 end1 ambiguous_bases",
        ):
            source, protein = anchors[r["neighborhood"]]
            if source != r["assembly"]:
                canonical = source + "__" + _encode(_source_id(source, protein))
                self.brackets[r["assembly"], canonical].append(r)
        settings = report["settings"]
        for r in _rows(
            self._file("genomic-hits.tsv"),
            "neighborhood assembly contig start1 end1 strand identity query_coverage",
        ):
            if (
                100 * float(r["identity"]) >= settings["min_identity"]
                and 100 * float(r["query_coverage"]) >= settings["min_coverage"]
            ):
                self.hits[r["neighborhood"], r["assembly"]].append(r)

    def _file(self, name):
        if not self.checksums.get(name):
            raise TwigError(f"Conserved-neighborhood receipt is missing {name}")
        return _pin(_inside(self.directory, name), self.pins, self.checksums[name])

    def _same_assembly(self, assembly, genome):
        if assembly not in self.assemblies:
            inputs = _json(self._file(f"{assembly}/inputs.json"))
            digest = inputs.get("genome_sha256")
            # Legacy traces record the input path. Verify its current bytes once per target.
            if not digest and inputs.get("genome") and Path(inputs["genome"]).is_file():
                digest = digest_file(Path(inputs["genome"]))
            self.assemblies[assembly] = digest
        return bool(genome and genome == self.assemblies[assembly])

    def _placement(self, assembly, model, source_ids, genome):
        brackets = [
            r for pid in source_ids for r in self.brackets.get((assembly, pid), ())
        ]
        if not brackets:
            return dict(status="unassessed", reason="no_cross_species_family_brackets")
        resolved = [r for r in brackets if r["anchor_status"] == "resolved"]
        if not resolved:
            return dict(
                status="insufficient_flank_evidence",
                reason="flanks_unresolved",
                tested=len(brackets),
                resolved=0,
                gapped=0,
            )
        if not self._same_assembly(assembly, genome):
            return dict(status="unassessed", reason="target_assembly_unverified")
        exons = model["exons"]
        # Rescue coordinates are zero-based, half-open. Trace windows and hits are one-based, inclusive.
        start = min(a for a, b in exons) + 1
        end = max(b for a, b in exons)
        coding_bases = sum(y - x for x, y in exons)
        inside = []
        supported = []
        competing = []
        for r in resolved:
            within = (
                r["contig"] == model["contig"]
                and int(r["start1"]) <= start
                and end <= int(r["end1"])
            )
            if within:
                inside.append(r["neighborhood"])
            for hit in self.hits[r["neighborhood"], assembly]:
                a, b = int(hit["start1"]) - 1, int(hit["end1"])
                # Guard against two family copies enclosed by the same wide bracket.
                overlap = sum(max(0, min(y, b) - max(x, a)) for x, y in exons)
                if (
                    within
                    and hit["contig"] == model["contig"]
                    and hit["strand"] == model["strand"]
                    and 2 * overlap >= coding_bases
                ):
                    supported.append(r["neighborhood"])
                else:
                    competing.append(r["neighborhood"])
        if supported and not competing:
            status, reason = (
                "supported",
                "conserved_bracket_and_overlapping_genomic_hit",
            )
        elif supported:
            status, reason = "unresolved", "competing_genomic_hits"
        elif inside:
            status, reason = "unresolved", "inside_bracket_without_matching_genomic_hit"
        else:
            status, reason = (
                "placement_conflict",
                "outside_resolved_brackets",
            )
        return dict(
            status=status,
            reason=reason,
            tested=len(brackets),
            resolved=len(resolved),
            gapped=sum(int(r["ambiguous_bases"]) > 0 for r in resolved),
            matching_brackets=sorted(set(supported)),
            competing_brackets=sorted(set(competing)),
        )


def _homology(trial):
    retained = trial["retained"].lower() == "true"
    shared = int(trial["shared_codons"]) if trial["shared_codons"] else None
    status = (
        "shared_codons_observed"
        if retained and shared
        else ("unassessed" if shared is None else "unresolved")
    )
    return dict(
        status=status,
        trial_status=trial["status"],
        retained=retained if trial["retained"] else None,
        shared_codons=shared,
        alignment_codons=int(trial["codon_columns"])
        if trial["codon_columns"]
        else None,
        in_source_frame=int(frame)
        if (frame := trial.get("shared_in_source_frame", "")).isdigit()
        else None,
    )


def _rescue_models(directory, report, roots, grouped, pins, trace):
    """Join by family, assembly, model kind and original rank; preserve separate trial arms."""
    comparison = directory / "comparison.tsv"
    if not comparison.is_file() and not report.get("comparison_sha256"):
        if report.get("targets"):
            raise TwigError(f"Completed targeted rescue is missing {comparison}")
        return
    trials = _rows(
        _pin(comparison, pins, report.get("comparison_sha256")),
        "family assembly kind model status retained shared_codons codon_columns",
    )
    by_target = defaultdict(dict)
    for row in trials:
        g, t = row["family"], row["assembly"]
        if g in roots and row["kind"] in {"released", "projected"}:
            key = row["kind"], row["model"]
            if key in by_target[g, t]:
                raise TwigError(f"Duplicate rescue trial: {g}/{t}/{key}")
            by_target[g, t][key] = row
    reports = {(e["family"], e["assembly"]): e for e in report.get("chain_reports", [])}
    for (g, t), rows in by_target.items():
        root = roots[g]
        if digest_file(root / "run.json") != report["baseline_sha256"]:
            raise TwigError(f"{g}: rescue baseline differs")
        entry = reports.get((g, t), {})
        frozen = _pin(
            root / "twig-post" / g / "family.json", pins, entry.get("family_sha256")
        )
        family = _json(frozen)
        source_ids = [p for _, p, _, _, post in family["copies"] if post == "retained"]
        path = _inside(directory, Path(g) / t / "candidates.json")
        candidates = _json(_pin(path, pins, entry.get("candidates_sha256")))
        genome = entry.get("genome_sha256")
        if trace and not genome and report.get("prepared_sha256"):
            prepared = (
                Path(_json(root / "run.json")["signature"]["prepared"]) / "prepare.json"
            )
            prep = upgrade_receipt(
                _json(_pin(prepared, pins, report["prepared_sha256"]))
            )
            genome = prep["assemblies"][t]["genome"]["sha256"]
        output = grouped.setdefault(
            g, dict(receipt=pins[str(frozen)], rows=[])
        ).setdefault("models", [])
        for model in candidates:
            key = model["kind"], str(model["model"])
            if key not in rows:
                raise TwigError(f"{g}/{t}: missing rescue trial for {key}")
            row = rows.pop(key)
            placement = (
                trace._placement(t, model, source_ids, genome)
                if trace
                else dict(status="unassessed", reason="no_neighborhood_report")
            )
            output.append(
                dict(
                    assembly=t,
                    kind=key[0],
                    model=key[1],
                    parent_gene=model.get("parent_gene"),
                    contig=model["contig"],
                    strand=model["strand"],
                    exons=model["exons"],
                    family_homology=_homology(row),
                    genomic_placement=placement,
                )
            )
        if rows:
            raise TwigError(f"{g}/{t}: rescue trial missing candidate coordinates")
    # Promote supported models within each assembly without selecting a winner or
    # dropping homology candidates when a contig ends before its flanking genes.
    for family in grouped.values():
        if models := family.get("models"):
            models.sort(
                key=lambda m: (
                    m["assembly"],
                    m["genomic_placement"]["status"] != "supported",
                )
            )
