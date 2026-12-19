"""Audit excluded gene parents and evaluate each missing locus independently."""

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from twig.seqlab.isoform_naming import groups_from_parent_map
from twig.seqlab.orthogroup_cds import _sha256
from twig.utils.provenance import capture_artifact
from twig.utils.legacy import DictReader


def _table(path, columns, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=columns.split(), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    capture_artifact(path, "locus_review_" + path.stem)


def _exclusions(pre_path, manifest_path, original_path):
    """Use detailed events only when the pre-run input and export both match."""
    logs = [manifest_path.with_name("events.jsonl")]
    pairs = {("input", _sha256(original_path)), ("sequence_filters", _sha256(pre_path))}
    for p in sorted(Path(f"{pre_path}.provenance").glob("*/manifest.json")):
        m = json.loads(p.read_text())
        if m.get("status") == "completed" and pairs <= {
            (a["role"], a["sha256"]) for a in m["artifacts"]
        }:
            logs.append(p.with_name("events.jsonl"))
    reasons = defaultdict(list)
    for p in logs:
        if p.is_file():
            for line in p.read_text().splitlines():
                event = json.loads(line)
                if event.get("action") == "exclude" and event.get("sequence_id"):
                    reasons[event["sequence_id"]].append(dict(event, source=str(p)))
    return reasons


def _overlap(sequence, other_samples):
    """Count called codons shared by at least two distinct other samples."""
    called = []
    shared = []
    for i in range(0, len(sequence), 3):
        if set(sequence[i : i + 3]) <= set("ACGT"):
            called.append(i // 3 + 1)
            if (
                sum(
                    any(set(s[i : i + 3]) <= set("ACGT") for s in seqs)
                    for seqs in other_samples.values()
                )
                >= 2
            ):
                shared.append(i // 3 + 1)
    return len(called), shared


def _review_loci(
    args,
    out,
    baseline,
    raw,
    pre,
    original,
    supplemental,
    evidence,
    manifest_path,
    trial,
):
    sources = original | supplemental
    groups, _ = groups_from_parent_map(list(sources), args.isoform_parent_map)
    with args.isoform_parent_map.open() as stream:
        samples = {
            r["protein_id"]: r["assembly"] for r in DictReader(stream, delimiter="\t")
        }
    for n in sources:
        samples.setdefault(n, n.partition("__")[0] if "__" in n else "")
    reasons = _exclusions(args.pre, manifest_path, args.input)
    counts = {
        assembly: Counter() for assembly in sorted(set(samples[n] for n in sources))
    }
    loci = []
    members_out = []
    for key, members in sorted(groups.items()):
        excluded = sorted(set(members) - baseline.keys())
        if not excluded:
            continue
        tax = samples[members[0]]
        kept = sorted(set(members) & baseline.keys())
        known = key.startswith("parent:")
        supported = [
            n
            for n in excluded
            if evidence.get(n, {}).get("homology_status") == "supported"
            and evidence[n]["model_status"] in {"intact", "partial", "disrupted"}
        ]
        for n in excluded:
            if reasons[n]:
                reason = ",".join(sorted({e["stage"] for e in reasons[n]}))
            elif n in supplemental:
                reason = "supplemental_locus_candidate"
            elif n not in pre:
                reason = "absent_after_align_pre"
            elif n not in raw:
                reason = "absent_after_align_cds"
            else:
                reason = "absent_after_align_post"
            members_out.append(
                dict(
                    protein_id=n,
                    assembly=tax,
                    locus=key,
                    exclusion=reason,
                    events=json.dumps(reasons[n]),
                    evidence=evidence.get(n, {}).get("evidence_reference", ""),
                )
            )
        row = dict(
            assembly=tax,
            locus=key,
            excluded=json.dumps(excluded),
            retained_same_parent=json.dumps(kept),
            trial="",
            placement="",
            called_codons="",
            overlap_two_samples="",
            overlap_columns_1based="",
            changed_retained_rows="",
            lost_retained_rows="",
        )
        if not known:
            status = "unresolved_parent"
        elif kept:
            status = "represented_by_isoform"
        elif not supported:
            status = "held_without_support"
        else:
            # One trial per absent parent prevents interactions between proposed rescues.
            work = out / "trials" / f"locus-{len(loci)+1:04d}"
            work.mkdir(parents=True)
            d, final = trial(work, supported)
            row["trial"] = str((work / "decision.json").relative_to(out))
            row["placement"] = json.dumps(d["placement"], sort_keys=True)
            added = sorted(set(supported) & final.keys())
            status = "held_" + d["status"]
            if len(added) == 1:
                n = added[0]
                others = defaultdict(list)
                for other in baseline.keys() & final.keys():
                    if samples[other] and samples[other] != tax:
                        others[samples[other]].append(final[other])
                calls, shared = _overlap(final[n], others)
                row.update(
                    called_codons=calls,
                    overlap_two_samples=len(shared),
                    overlap_columns_1based=json.dumps(shared),
                )
                if (
                    d["status"] == "alternative_ready_for_review"
                    and final.keys() - baseline.keys() == {n}
                    and shared
                ):
                    status = "rescued_for_review"
            if final:
                row.update(
                    changed_retained_rows=sum(
                        baseline[n] != final[n] for n in baseline.keys() & final.keys()
                    ),
                    lost_retained_rows=json.dumps(
                        sorted(baseline.keys() - final.keys())
                    ),
                )
        loci.append(dict(**row, disposition=status))
        c = counts[tax]
        if not known or kept:
            c[status] += 1
        else:
            c["reviewed"] += 1
            c["rescued" if status == "rescued_for_review" else "held"] += 1
    _table(
        out / "loci.tsv",
        "assembly locus excluded retained_same_parent disposition trial placement called_codons overlap_two_samples overlap_columns_1based changed_retained_rows lost_retained_rows",
        loci,
    )
    _table(
        out / "excluded.tsv",
        "protein_id assembly locus exclusion events evidence",
        members_out,
    )
    fields = "reviewed rescued held represented_by_isoform unresolved_parent"
    _table(
        out / "samples.tsv",
        "assembly " + fields,
        [
            dict(assembly=t, **{k: c[k] for k in fields.split()})
            for t, c in counts.items()
        ],
    )
