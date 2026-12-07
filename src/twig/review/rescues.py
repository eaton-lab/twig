"""Attach read-only rescue observations to selected or nominated alignment fits."""

from twig.treelab.tree_rescue_check import _rescue_fits
from twig.utils import TwigError


def _attach_rescues(families, directory, pins, pin, groups, diagnostic=False):
    """Bind trial evidence even if the primary family is held or uses the baseline."""
    directory = directory.resolve()
    for name in ("run.json", "copies.tsv", "trees.tsv"):
        pin(directory / name, pins)
    roster = {g: families[g]["copies"] for g in groups}
    matched = False
    for tree, rows in _rescue_fits(directory, groups, roster):
        matched = True
        fit = rows[0]
        group = fit["orthogroup"]
        family = families[group]
        sha = fit["alignment_sha256"]
        selected = sha == family["family"]["sha256"]
        nominated = any(
            not r["protein_id"] and r["candidate_alignment_sha256"] == sha
            for r in family["exceptions"]
        )
        if not selected and not (diagnostic and nominated):
            raise TwigError(
                f"{group}: rescue fit does not match a selected or nominated alignment"
            )
        # Pin the files read by the scorer, including the fit for a rejected trial.
        pin(tree, pins, fit["tree_sha256"])
        pin(tree.with_name("reviewed.nt.fa"), pins, sha)
        if pins[str((directory / "copies.tsv").resolve())] != fit["copies_sha256"]:
            raise TwigError(f"{group}: copy roster changed during rescue screening")
        screens = family.setdefault("rescue_screen", [])
        seen = {
            (r["protein_id"], r["alignment_sha256"], r["tree_sha256"]) for r in screens
        }
        for row in rows:
            if (row["protein_id"], sha, row["tree_sha256"]) not in seen:
                screens.append(
                    dict(
                        row,
                        fit=str(tree),
                        alignment_role="selected" if selected else "candidate only",
                    )
                )
    if diagnostic and not matched:
        raise TwigError(f"No matching newly included rescue copies in {directory}")
