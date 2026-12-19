"""Use calibrated groups as alignment guides without changing family membership."""

import json
from collections import defaultdict
from itertools import zip_longest
from pathlib import Path

from loguru import logger

from twig.locus.annotation import _unique_fasta
from twig.seqlab.alignment_identity import _sample_assembly
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file
from twig.utils.legacy import DictReader, upgrade_receipt


def _load_guides(directory, prepared, panel, policy, expected=None, *, native=False):
    """Pin the two calibration tables and resolve only requested parent families."""
    try:
        if native or (expected or {}).get("method") == "native-v1":
            from twig.seqlab.neighborhood_guides import _native_guides

            return _native_guides(prepared, panel, policy, expected)
        root = Path(directory).resolve()
        source = root / "results.json"
        meta = json.loads(source.read_text())
        submitted = upgrade_receipt(json.loads((prepared / "prepare.json").read_text()))
        if (
            meta["format"]
            not in {"twig-families-calibrate-v1", "twig-families-refine-v1"}
            or meta["members"] != submitted["orthogroups"]["orthogroups_sha256"]
            or meta["inputs"]["baseline"] != submitted["family_inference_sha256"]
        ):
            raise TwigError("Calibration does not match the prepared family inventory")
        # A calibration using native neighborhoods also depends on the
        # annotation bundle. Size-only calibrations have no preparation pin.
        if "prepared" in meta["inputs"] and meta["inputs"]["prepared"] != digest_file(
            prepared / "prepare.json"
        ):
            raise TwigError("Calibration uses a different prepared annotation bundle")
        pin = dict(directory=str(root), sha256=digest_file(source))
        if expected is not None and pin != expected:
            raise TwigError("Family calibration changed since alignment initialization")

        def rows(filename):
            table = root / filename
            if digest_file(table) != meta["hashes"][filename]:
                raise TwigError(f"Calibration checksum mismatch for {table}")
            with table.open(newline="") as stream:
                yield from DictReader(stream, delimiter="\t")

        selected = {}
        for r in rows("alignment-groups.tsv"):
            group = r["family"]
            if group not in panel:
                continue
            if group in selected or r["status"] not in {
                "keep_parent",
                "candidate",
                "size_only",
            }:
                raise TwigError(
                    f"{group}: duplicate or invalid calibration recommendation"
                )
            selected[group] = r
        guides = {
            g: dict(
                inflation=float(r["inflation"]),
                status=r["status"],
                hgt_at_risk=int(r.get("hgt_at_risk") or 0)
                if r.get("hgt_tested")
                else None,
                child={},
            )
            for g, r in selected.items()
            if r["status"] != "keep_parent"
        }
        eligibility = {}
        for row in rows("alignment-members.tsv"):
            group = row["family"]
            if group not in panel:
                continue
            name = row["protein_id"]
            if (
                group not in guides
                or name in guides[group]["child"]
                or not row["child"]
                or row["assembly"] != name.partition("__")[0]
                or row["inflation"] != selected[group]["inflation"]
                or row["eligible"] not in {"0", "1"}
                or eligibility.setdefault((group, row["child"]), row["eligible"])
                != row["eligible"]
            ):
                raise TwigError(f"{group}: invalid or repeated calibrated copy {name}")
            guides[group]["child"][name] = row["child"]

        for group, guide in guides.items():
            names = {h.split()[0] for h, _ in _unique_fasta(panel[group][0])}
            advice = selected[group]
            if names != set(guide["child"]) or len(names) != int(advice["proteins"]):
                raise TwigError(f"{group}: calibrated members differ from prepared CDS")
            # Recount within the parent. Distant members of a merged global
            # cluster cannot contribute to a child's support.
            children = defaultdict(list)
            for name, child in guide["child"].items():
                children[child].append(name)
            eligible = {
                c
                for c, members in children.items()
                if len({_sample_assembly(n, policy) for n in members})
                >= meta["min_samples"]
            }
            if (
                len(eligible) < 2
                or len(eligible) != int(advice["children"])
                or any(
                    (c in eligible) != (eligibility[group, c] == "1") for c in children
                )
                or any(c not in members for c, members in children.items())
                or sum(len(children[c]) for c in eligible) != int(advice["eligible"])
                or max(map(len, children.values())) != int(advice["largest"])
            ):
                raise TwigError(f"{group}: inconsistent calibrated child counts")
            guide["eligible"] = sorted(eligible)
        logger.info(
            "Calibrated guides for {}/{} families. Keeping all parent boundaries.",
            len(guides),
            len(panel),
        )
        return pin, guides
    except (OSError, ValueError, TypeError, KeyError) as exc:
        raise TwigError(f"Cannot read family calibration {directory}: {exc}") from exc


def _guided_msa(proteins, work, guide, report):
    """Merge intact subalignments and verify that only gap columns were inserted."""
    from twig.seqlab.protein_alignment import _protein_msa

    groups = defaultdict(dict)
    for name, protein in proteins.items():
        groups[guide["child"][name]][name] = protein
    selected = [c for c in guide["eligible"] if len(groups[c]) >= 2]
    if guide.get("method") == "native-v1":
        # Multiple surviving transcripts of one locus cannot anchor a profile.
        selected = [
            c
            for c in selected
            if len({_sample_assembly(n, guide) for n in groups[c]}) >= 2
        ]
        report["method"] = guide["method"]
    report["profiles"] = {c: len(groups[c]) for c in selected}
    report["unconstrained"] = len(proteins) - sum(report["profiles"].values())
    if len(selected) < 2:
        report["status"] = "too_few_intact_profiles"
        return _protein_msa(proteins, work)

    # MAFFT's subalignment table counts input rows from one. Keep a
    # contiguous block for each profile, then add every remaining clean copy
    # exactly once, including those from low-coverage children.
    profiles = []
    combined = {}
    merge = work / "profiles.txt"
    with merge.open("w") as f:
        for i, c in enumerate(selected):
            path = work / f"child-{i}"
            path.mkdir()
            profile = _protein_msa(groups[c], path)
            first = len(combined) + 1
            combined.update(profile)
            print(*range(first, len(combined) + 1), file=f)
            profiles.append(profile)
    combined.update({n: p for n, p in proteins.items() if n not in combined})
    merged = _protein_msa(combined, work, merge=merge)
    for profile in profiles:
        # Removing only all-gap columns must recover the original profile.
        visible = (
            col
            for col in zip(*(merged[n] for n in profile), strict=True)
            if any(x != "-" for x in col)
        )
        original = zip(*profile.values(), strict=True)
        if any(a != b for a, b in zip_longest(visible, original)):
            raise TwigError(
                "MAFFT changed the internal alignment of a calibrated profile"
            )
    report["status"] = "merged"
    return {n: merged[n] for n in proteins}
