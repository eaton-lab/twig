"""Isolated execution of unchanged alignment stages for one revision trial."""

import json
import os
import sys
from pathlib import Path

from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _main(path):
    from twig.cli import subcommands
    from twig.seqlab import align_cds, align_post, align_pre

    spec = json.loads(path.read_text())
    directory = path.parent
    os.chdir(directory)
    for module in (align_pre, align_cds, align_post):
        module.BIN_MACSE = spec["macse"]
    align_post.BIN_TRIMAL = spec["trimal"]
    stages = []
    for module, source, output in (
        (align_pre, "input.fa", "pre.fa"),
        (align_cds, "pre.fa", "aligned.fa"),
        (align_post, "aligned.fa", "post"),
    ):
        name = module.__name__.rsplit(".", 1)[1]
        argv = ["-i", str(directory / source), "-o", str(directory / output)]
        if name != "align_cds":
            argv.append("--keep")
        if name == "align_pre":
            if spec["coverage"] is not None:
                argv += ["--min-homology-coverage", str(spec["coverage"])]
            if spec.get("mem_length") is not None:
                argv += ["--mem-length", str(spec["mem_length"])]
        args = getattr(subcommands, "get_parser_" + name)().parse_args(argv)
        rejection = None
        try:
            getattr(module, "run_" + name)(args)
        except TwigError as exc:
            # A documented filter rejection is a scientific trial outcome.
            # Other exceptions must remain execution failures, never exclusions.
            rejection = exc
        paths = list(directory.glob(output + ".provenance/*/manifest.json"))
        if len(paths) != 1:
            raise RuntimeError("Expected exactly one alignment provenance run")
        manifest = json.loads(paths[0].read_text())
        if rejection is not None and manifest["status"] != "rejected":
            raise rejection
        stages.append(
            dict(
                run=str(paths[0].parent),
                manifest_sha256=digest_file(paths[0]),
                events_sha256=digest_file(paths[0].parent / "events.jsonl"),
            )
        )
        if manifest["status"] != "completed":
            break
        if name != "align_post" and not (directory / output).read_text().strip():
            break
    (directory / "attempt.json").write_text(json.dumps({"stages": stages}, indent=2))


if __name__ == "__main__":
    _main(Path(sys.argv[1]).resolve())
