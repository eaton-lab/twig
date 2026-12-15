"""Compare paired ML fits without promoting an exploratory alignment."""

import csv
import hashlib
import json
from pathlib import Path

import toytree

from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file


def _bind_preview(root, g, family, receipt_sha):
    """Resolve a preview through the same family receipt as the primary fit."""
    if "edited_alignment" in family:
        return {"status": "review_edited"}
    base = Path(family["selected_alignment"]).parent
    receipt = (root / "twig-post" / g / "family.json").read_bytes()
    if hashlib.sha256(receipt).hexdigest() != receipt_sha:
        raise TwigError(f"{g}: changed block review receipt")
    files = json.loads(receipt)["files"]
    rel = base / "filtered.adaptive.json"
    if str(rel) not in files:
        return {"status": "no_advisory"}
    path = (root / rel).resolve()
    if not path.is_relative_to(root) or digest_file(path) != files[str(rel)]:
        raise TwigError(f"{g}: stale block advisory")
    report = json.loads(path.read_bytes())
    check = report.get("local_homology", {})
    if not check.get("advisory"):
        return {"status": "no_advisory"}
    if (
        check["initial"] != report["selected"]
        or report["candidates"][report["selected"]]["nt_sha256"] != family["sha256"]
    ):
        raise TwigError(f"{g}: mismatched block advisory")
    if not check.get("preview"):
        return {"status": check.get("reason", "no_preview")}
    rel = base / "filtered.candidates/local/filtered.nt.fa"
    path = (root / rel).resolve()
    trial = report["candidates"]["local"]
    sha = trial["nt_sha256"]
    if (
        check["preview"] != "local"
        or trial["coverage"] != "eligible"
        or trial["status"] != "completed"
        or not path.is_relative_to(root)
        or files.get(str(rel)) != sha
        or digest_file(path) != sha
    ):
        raise TwigError(f"{g}: invalid block preview")
    return dict(
        status="pending",
        scope=check.get("scope", "alignment"),
        insertions=check.get("insertions", []),
        masks={
            name: item["intervals"] for name, item in check.get("masks", {}).items()
        },
        selected_alignment=str(rel),
        sha256=sha,
        intervals=[
            [b["start"], b["end"]] for b in check["blocks"] if b["status"] == "weak"
        ],
    )


def _splits(path, tips):
    """Canonicalize each internal bipartition independently of the display root."""
    tree = toytree.tree(path, internal_labels="name")
    if tree.ntips != len(tips) or set(tree.get_tip_labels()) != tips:
        raise TwigError("Block sensitivity requires identical tree tips")
    return {
        min(tuple(sorted(a)), tuple(sorted(b)), key=lambda x: (len(x), x))
        for a, b in tree.enum.iter_bipartitions(type=frozenset)
        if min(len(a), len(b)) >= 2
    }


def _compare_blocks(fit, g, family, copies, root, work, binary, args, primary, tips):
    """Run the exact same inference policy on an eligible, matched-tip preview."""
    from twig.seqlab.align_cds import _profile_records

    preview = family["block_test"]
    row = dict(
        orthogroup=g,
        status=preview["status"],
        primary_sha256=family["sha256"],
        primary_tree_sha256=digest_file(primary),
    )
    if preview["status"] == "pending":
        source = root / preview["selected_alignment"]
        if digest_file(source) != preview["sha256"]:
            raise TwigError(f"{g}: block preview changed")
        row.update(
            intervals=preview["intervals"],
            alternative_sha256=preview["sha256"],
            scope=preview.get("scope", "alignment"),
            insertions=preview.get("insertions", []),
            masks=preview.get("masks", {}),
        )
        if set(_profile_records(source, aligned=True)) != tips:
            row.update(status="different_tips")
        elif preview["sha256"] == family["sha256"]:
            row.update(status="unchanged_input")
        else:
            dest = work / "sensitivity"
            result, _ = fit(g, preview, copies, root, dest, binary, args)
            tree = dest / result["tree"]
            a, b = _splits(primary, tips), _splits(tree, tips)
            row.update(
                status="changed" if a != b else "unchanged",
                alternative_tree=str(tree.relative_to(work.parent.parent)),
                alternative_tree_sha256=result["tree_sha256"],
                common=len(a & b),
                lost=len(a - b),
                gained=len(b - a),
                rf=len(a ^ b),
                lost_sides=sorted(a - b),
                gained_sides=sorted(b - a),
            )
    _atomic_json(work / "block-sensitivity.json", row)


def _publish_blocks(out, families):
    """Keep the diagnostic ledger separate from the primary analysis."""
    fields = "orthogroup status common lost gained rf primary_sha256 alternative_sha256 primary_tree_sha256 alternative_tree alternative_tree_sha256".split()
    with (out / "block-sensitivity.tsv").open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        for g, family in families.items():
            path = out / "families" / g / "block-sensitivity.json"
            row = dict(
                orthogroup=g,
                status="held" if family["decision"] == "hold" else "failed",
            )
            if path.is_file():
                row = json.loads(path.read_bytes())
                if row["orthogroup"] != g or row["primary_sha256"] != family["sha256"]:
                    raise TwigError(f"{g}: stale sensitivity result")
                if "alternative_tree" in row:
                    tree = (out / row["alternative_tree"]).resolve()
                    if (
                        not tree.is_relative_to(out.resolve())
                        or digest_file(tree) != row["alternative_tree_sha256"]
                    ):
                        raise TwigError(f"{g}: changed sensitivity tree")
            writer.writerow(row)
