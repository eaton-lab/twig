"""Isolated execution of unchanged alignment stages for one revision trial."""

import json
import os
import sys
from pathlib import Path

from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _main(path):
    from twig.seqlab.family_workflow import _align_steps
    from twig.seqlab import align_cds, align_post, align_pre

    spec = json.loads(path.read_text())
    directory = path.parent
    os.chdir(directory)
    for module in (align_pre, align_cds, align_post):
        module.BIN_MACSE = spec["macse"]
    align_post.BIN_TRIMAL = spec["trimal"]
    overrides = {
        key: value
        for key, value in (
            ("min_homology_coverage", spec["coverage"]),
            ("mem_length", spec.get("mem_length")),
        )
        if value is not None
    }
    results = _align_steps(
        directory / "input.fa",
        None,
        directory / "pre.fa",
        directory / "aligned.fa",
        directory / "post",
        overrides,
        [],
        revision=True,
    )
    stages = []
    for name, result in results.items():
        if result["status"] not in {"completed", "rejected", "skipped"}:
            raise TwigError(f"{name} failed: {result['error'] or result['status']}")
        # Keep the existing attempt format so prior and new evidence share a reader.
        manifest = Path(result["manifest"])
        stages.append(
            dict(
                run=str(manifest.parent),
                manifest_sha256=digest_file(manifest),
                events_sha256=digest_file(manifest.with_name("events.jsonl")),
            )
        )
    (directory / "attempt.json").write_text(json.dumps({"stages": stages}, indent=2))


if __name__ == "__main__":
    _main(Path(sys.argv[1]).resolve())
