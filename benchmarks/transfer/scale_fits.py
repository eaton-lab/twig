"""Validate nested panels and run paired, resumable single-thread HyPhy fits."""

import argparse
import json
from pathlib import Path
import subprocess
import time

from .score import _read
from .selection_calls import _validate
from .simulate import _digest, _tsv
from .assembly_scale import SIZES, ARMS, _case, _layout, _prune, _tips


def _validate_panel(root, i, size):
    case = _case(i)
    folder = root / case["group"] / str(size)
    tree, labels = _prune(_layout(case["foreground"]), _tips(size))
    if tree != (folder / "tree.nwk").read_text().strip():
        raise ValueError("Wrong topology")
    rows = list(_read(folder / "accuracy.tsv"))
    if [r["arm"] for r in rows] != list(ARMS):
        raise ValueError("Missing arm")
    for r in rows:
        if (
            any(str(v) != r[k] for k, v in case.items())
            or int(r["samples"]) != size
            or int(r["tips"]) != size + 2
        ):
            raise ValueError("Wrong case")
        if _digest(folder / "tree.nwk") != r["tree_sha"]:
            raise ValueError("Changed tree")
        for key in ("arm", "fit"):
            if _digest(folder / (r[key] + ".nt.fa")) != r["sha"]:
                raise ValueError("Changed alignment")
    return folder, tree, labels, rows


def _fit(folder, row, tree, labels, method, hyphy, fallback):
    path = folder / "fits" / row["fit"] / method
    path.mkdir(parents=True, exist_ok=True)
    receipt = path / "receipt.json"
    params = (
        ["--test", "Test", "--reference", "Reference", "--models", "Minimal"]
        if method == "relax"
        else ["--branches", "Test", "--srv", "No"]
    )
    args = [
        "--alignment",
        str(folder / (row["fit"] + ".nt.fa")),
        "--tree",
        str(folder / "tree.nwk"),
        *params,
        # A zero GTR estimate must not erase a simulated branch or its
        # test/reference label before the codon models are fitted.
        "--kill-zero-lengths",
        "No",
        "--rates",
        "2",
        "--grid-size",
        "25",
        "--output",
        "result.json",
    ]
    exe = [
        str(hyphy),
        "CPU=1",
        "LIBPATH=" + str(hyphy.parent.parent / "share/hyphy") + "/",
    ]
    command = [*exe, method, *args]
    if receipt.exists():
        rec = json.loads(receipt.read_bytes())
        if rec["sha"] != row["sha"] or rec["tree_sha"] != row["tree_sha"]:
            raise ValueError("Stale fit")
    else:
        start = time.monotonic()
        attempt = path / str(time.time_ns())
        attempt.mkdir()
        with (attempt / "run.log").open("w") as out:
            code = subprocess.run(
                command, cwd=attempt, stdout=out, stderr=subprocess.STDOUT
            ).returncode
        if code:
            if (
                method != "relax"
                or "RecoverAncestralSequences" not in (attempt / "run.log").read_text()
            ):
                raise RuntimeError(attempt)
            # The stock build occasionally fails while reporting ancestral
            # sequences. Only the substitution-report loop is omitted on retry.
            attempt = attempt / "retry"
            attempt.mkdir()
            command = [*exe, str(fallback), *args]
            with (attempt / "run.log").open("w") as out:
                subprocess.run(
                    command,
                    cwd=attempt,
                    stdout=out,
                    stderr=subprocess.STDOUT,
                    check=True,
                )
        result = attempt / "result.json"
        rec = dict(
            sha=row["sha"],
            tree_sha=row["tree_sha"],
            command=command,
            path=str(result.relative_to(path)),
            digest=_digest(result),
            seconds=time.monotonic() - start,
        )
    result = path / rec["path"]
    if _digest(result) != rec["digest"]:
        raise ValueError("Damaged fit")
    data = json.loads(result.read_bytes())
    metrics = _validate(
        data,
        method,
        int(row["codons"]),
        tree.rstrip(";").replace("{Test}", "").replace("{Reference}", ""),
        labels=labels,
        tips=int(row["tips"]),
    )
    # The input k is the simulated value. Keep the estimate separate,
    # including its missing value for BUSTED, so truth survives the join.
    metrics["fitted_k"] = metrics.pop("k")
    # Estimate the observed evolutionary opportunity on each branch set.
    # This is a fitted total length, not the simulator's branch durations.
    attr = data["branch attributes"]["0"]
    for role in ("Test", "Reference"):
        metrics[role.lower() + "_length"] = sum(
            float(attr[n]["Nucleotide GTR"]) for n, v in labels.items() if v == role
        )
    if not receipt.exists():
        temp = path / "tmp.json"
        temp.write_text(json.dumps(rec))
        temp.replace(receipt)
    return dict(
        method=method,
        **metrics,
        seconds=rec["seconds"],
        retry=int("retry/" in rec["path"]),
        result_sha=rec["digest"],
    )


def _run(root, i, size, engine):
    folder, tree, labels, rows = _validate_panel(root.resolve(), i, size)
    fits = {}
    results = []
    for row in rows:
        for method in ("busted", "relax"):
            if method == "relax" and row["regime"] == "positive":
                continue
            key = (method, row["fit"])
            if key not in fits:
                fits[key] = _fit(
                    folder,
                    row,
                    tree,
                    labels,
                    method,
                    engine / "bin/hyphy",
                    root.parent / "relax-summary.bf",
                )
            results.append(dict(**row, **fits[key]))
            print(i, size, *key, fits[key]["p"], flush=True)
    _tsv(folder / "hyphy.tmp", results)
    (folder / "hyphy.tmp").replace(folder / "hyphy.tsv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("index", type=int)
    p.add_argument("engine", type=Path)
    args = p.parse_args()
    for size in SIZES[args.index % 2 :: 2]:
        _run(args.root.resolve(), args.index // 2, size, args.engine.resolve())
