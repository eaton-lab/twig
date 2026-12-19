"""Translate CLI selection into the eligible IDs pinned by prepare."""

import json
import re
from argparse import Namespace

from twig.seqlab.family_workflow import _locked_path
from twig.utils import TwigError
from twig.utils.legacy import renamed, upgrade_receipt
from twig.utils.legacy import DictReader


def _select_align_groups(args):
    """Resolve a numeric range or prepared batch into exact existing group IDs."""
    group_range = getattr(args, "group_range", None)
    batch = getattr(args, "batch", None)
    if group_range is None and batch is None:
        return args
    if args.groups or (group_range is not None and batch is not None):
        raise TwigError("Choose one of --groups, --group-range, or --batch")

    if group_range is not None:
        if not (bounds := re.fullmatch(r"([0-9]+):([0-9]+)", group_range)):
            raise TwigError("Use --group-range START:END with inclusive numeric bounds")
        start, end = map(int, bounds.groups())
        if start > end:
            raise TwigError("--group-range start must not exceed its end")
    elif batch < 0:
        raise TwigError("--batch must be a nonnegative prepared batch ID")

    root = args.prepared.resolve()
    receipt = upgrade_receipt(json.loads((root / "prepare.json").read_text()))
    policy = renamed(receipt.get("orthogroups", {}).get("selection"))
    if not policy:
        raise TwigError("A prepared orthogroup work list is required")
    table = root / "orthogroups" / "selection" / "eligible.tsv"
    if pin := policy.get("eligible_sha256"):
        _locked_path(table, pin)

    with table.open(newline="") as stream:
        reader = DictReader(stream, delimiter="\t")
        columns = set(reader.fieldnames or ())
        if "orthogroup" not in columns:
            raise TwigError(f"Malformed prepared work list: {table}")
        if group_range is not None:
            groups = [
                group
                for row in reader
                if (group := row.get("orthogroup"))
                and (match := re.fullmatch(r"OG([0-9]+)", group))
                and start <= int(match[1]) <= end
            ]
        else:
            if "batch" not in columns:
                raise TwigError(f"Prepared work list has no batch IDs: {table}")
            groups = [
                row["orthogroup"] for row in reader if row.get("batch") == str(batch)
            ]

    if not groups:
        requested = (
            f"group range {group_range}"
            if group_range is not None
            else f"batch {batch}"
        )
        raise TwigError(f"No eligible groups match {requested}")
    return Namespace(**{**vars(args), "groups": groups})
