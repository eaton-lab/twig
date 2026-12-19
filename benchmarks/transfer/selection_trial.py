"""Run paired, benchmark-only BUSTED refits. Never overwrite a primary alignment."""

import argparse
import json
import random
from pathlib import Path

from twig.seqlab.selection_guard import _stable_columns, _subset

from .placement import _fasta
from .scale_fits import _fit, _validate_panel
from .score import _read
from .selection_audit import _contributions, _source, _support
from .simulate import _digest, _tsv
from .assembly_scale import _metrics, _tips, _write


def _alternatives(primary, displaced, size, seed):
    """Freeze the proposed guard and a width-matched deletion control."""
    rng = random.Random(seed)
    all_cols = sorted(displaced)
    stable = [j for j in all_cols if not displaced[j]]
    if not stable or len(all_cols) != len(next(iter(primary.values()))) // 3:
        raise ValueError("No stable alignment or missing evidence")
    controls = {"stable": stable}
    if size == 16:
        controls["random"] = sorted(rng.sample(all_cols, len(stable)))
    return controls


def _ablation(primary, parts, seed):
    """Post hoc diagnostic only. Match one deleted site by callable tip count."""
    best = max(parts, key=lambda x: x["delta"])
    if not best["mixed"]:
        return {}
    rng = random.Random(seed)
    candidates = [p for p in parts if p["codon"] != best["codon"] and not p["mixed"]]
    if not candidates:
        return {}
    control = min(
        candidates, key=lambda p: (abs(p["depth"] - best["depth"]), rng.random())
    )
    return {
        a: [j for j in range(1, len(parts) + 1) if j != p["codon"]]
        for a, p in (("omit_top", best), ("omit_control", control))
    }


def _panel(root, dest, i, size, engine=None):
    folder, tree, labels, rows = _validate_panel(root, i, size)
    info = rows[1]
    truth = json.loads((folder.parent / "truth.json").read_bytes())
    raw, primary, original, ancestry, distance = _source(folder, truth)
    group = info["group"]
    out = dest / group / str(size)
    out.mkdir(parents=True, exist_ok=True)
    target = out / "tree.nwk"
    if not target.exists():
        target.symlink_to((folder / "tree.nwk").resolve())
    if _digest(target) != info["tree_sha"]:
        raise ValueError("Tree changed")
    seed = f"guard-v1-{group}-{size}"
    if engine:
        # A successful assessment must precede a fit. Verify the frozen
        # projections again before reusing them across compute nodes.
        saved = _read(out / "columns.tsv")
        if {int(r["primary"]): int(r["raw"]) for r in saved} != original:
            raise ValueError("Raw mapping has changed")
        displaced = {int(r["primary"]): int(r["displaced"]) for r in saved}
    else:
        displaced = _stable_columns(raw, original)
    choices = _alternatives(primary, displaced, size, seed)
    # The diagnostic interventions may use truth. The stable alignment above
    # cannot inspect ancestry, test foreground, likelihood or significance.
    if size == 16 and info["regime"] == "null" and (folder / "hyphy.tsv").exists():
        (call,) = [
            r
            for r in _read(folder / "hyphy.tsv")
            if r["method"] == "busted" and r["arm"] == "phylogeny"
        ]
        if call["call"] == "1":
            source = {
                (n, j): i0
                for j, i0 in original.items()
                for n in raw
                if (n, i0) in ancestry
            }
            lookup = {k: ancestry[k[0], v] for k, v in source.items()}
            parts = list(
                _contributions(primary, lookup, source, distance, _support(root, call))
            )
            choices.update(_ablation(primary, parts, seed))
    if not engine:
        _tsv(
            out / "columns.tsv",
            [
                dict(
                    primary=j,
                    raw=original[j],
                    displaced=displaced[j],
                    distance=distance[original[j]],
                )
                for j in sorted(original)
            ],
        )
    scores = []
    for arm, keep in choices.items():
        seq = _subset(primary, keep)
        if any(not row.strip("-") for row in seq.values()):
            raise ValueError("Empty sequence")
        path = out / (arm + ".nt.fa")
        if path.exists():
            if _fasta(path) != seq:
                raise ValueError("Candidate changed")
        else:
            _write(path, seq)
        lookup = {
            (n, k): ancestry[n, original[j]]
            for k, j in enumerate(keep, 1)
            for n in seq
            if (n, original[j]) in ancestry
        }
        m = _metrics(seq, lookup, truth, set(seq))
        fixed = _metrics(seq, lookup, truth, _tips(8))
        scores.append(
            dict(
                group=group,
                samples=size,
                regime=info["regime"],
                arm=arm,
                fit=arm,
                sha=_digest(path),
                tree_sha=info["tree_sha"],
                codons=len(keep),
                tips=len(seq),
                baseline=info["sha"],
                dropped=",".join(map(str, sorted(set(original) - set(keep)))),
                **m,
                **{"focal_" + k: v for k, v in fixed.items()},
            )
        )
    if engine is None:
        _tsv(out / "assessed.tsv", scores)
        return
    if [{k: str(v) for k, v in r.items()} for r in scores] != _read(
        out / "assessed.tsv"
    ):
        raise ValueError("Changed trial")
    results = []
    for r in scores:
        stats = _fit(
            out,
            r,
            tree,
            labels,
            "busted",
            engine / "bin/hyphy",
            root.parent / "relax-summary.bf",
        )
        results.append(dict(**r, **stats))
        _tsv(out / (r["arm"] + ".tsv"), [results[-1]])
        print(group, size, r["arm"], r["codons"], stats["p"], flush=True)
    _tsv(out / "refits.tmp", results)
    (out / "refits.tmp").replace(out / "refits.tsv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("dest", type=Path)
    p.add_argument("index", type=int)
    p.add_argument("--engine", type=Path)
    a = p.parse_args()
    # A coprime stride spreads lengths and regimes across the queue.
    i = (a.index * 137) % 400
    for size in (16, 8, 32, 64):
        _panel(
            a.root.resolve(),
            a.dest.resolve(),
            i,
            size,
            a.engine.resolve() if a.engine else None,
        )
