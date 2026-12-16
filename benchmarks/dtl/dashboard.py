"""Build a standalone event browser with all votes and branch-level truth."""

import csv
import json
import sys
from pathlib import Path


def _page(root):
    tables = {}
    for t in ["candidates", "summary", "heldout", "stability", "rates"]:
        with (root / f"{t}.tsv").open() as f:
            tables[t] = list(csv.DictReader(f, delimiter="\t"))
    template = Path(__file__).with_name("dashboard.html").read_text()
    (root / "index.html").write_text(
        template.replace(
            "/*PAYLOAD*/",
            json.dumps(tables, separators=(",", ":")).replace("<", "\\u003c"),
        )
    )


if __name__ == "__main__":
    _page(Path(sys.argv[1]))
